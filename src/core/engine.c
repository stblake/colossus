#include "engine.h"
#include "scoring.h"
#include <pthread.h>




// =====================================================================
//  Cipher-type-agnostic search engine
// =====================================================================
//
// run_solver() drives every cipher type through one skeleton; the per-type
// CipherModel (colossus.h) supplies the cipher specifics as hooks. See the header
// for the interface contract. The big SolverState buffers are file-static (the
// program is single-threaded -- rng_state is a global) so unifying them here does
// not grow the stack.

// Build the optimal-cycleword per-column ciphertext histogram for a given period
// into ctx->hist_by_col (laid out as hist_by_col[col*ALPHABET_SIZE + c]). Depends
// only on the fixed ciphertext and the period, so the engine builds it once per
// config rather than on every derive_optimal_cycleword call.
static void engine_build_hist(SolverCtx *ctx, int period) {
    if (ctx->hist_by_col == NULL || period <= 0) return;
    for (int i = 0; i < period * ALPHABET_SIZE; i++) ctx->hist_by_col[i] = 0;
    int col = 0;
    for (int i = 0; i < ctx->cipher_len; i++) {
        int c = ctx->cipher[i];
        if (c >= 0) ctx->hist_by_col[col * ALPHABET_SIZE + c]++;
        if (++col == period) col = 0;
    }
}

static double engine_score(const SolverCtx *ctx, int *decrypted, double adjust) {
    ColossusConfig *cfg = ctx->cfg;
    return state_score(decrypted, ctx->cipher_len,
        ctx->crib_indices, ctx->crib_positions, ctx->n_cribs,
        ctx->ngram_data, cfg->ngram_size,
        cfg->weight_ngram, cfg->weight_crib, cfg->weight_ioc, cfg->weight_entropy) + adjust;
}

// =====================================================================
//  Restart-loop parallelism (-nthreads)
// =====================================================================
//
// Each of the three drivers below (generic / incremental / PSO) splits its restart
// loop into per-thread "restart ranges", each run on a PRIVATE workspace and a
// THREAD-LOCAL RNG (rng_state, seeded per worker). The workers merge into one shared
// EngineGlobalBest under a mutex, which also serialises -verbose best-improvement
// logging so the lines never interleave and the screen shows monotonic GLOBAL bests.
//
// With -nthreads <= 1 no threads are spawned: the driver runs a single restart range
// on the calling (main) thread, over the file-static workspace, with the main-thread
// RNG and mtx == NULL -- i.e. the original sequential path, so every fixed-seed solve
// is bit-identical to before. The -nrestarts budget is SPLIT across the workers (same
// total search, ~T x faster), each worker taking a contiguous slice.

typedef struct {
    SolverState state;
    int decrypted[MAX_CIPHER_LENGTH];
    double score;
    bool have;
} EngineGlobalBest;

// Merge a candidate into the shared global best (serialised when mtx != NULL). Emits
// the -verbose report ONLY when the candidate improves the global best AND the caller
// permits it (allow_report is false for PSO's swarm-seed pass, which historically did
// not log), so the on-screen best sequence is unchanged from the sequential path.
static void engine_publish_best(const CipherModel *m, SolverCtx *ctx,
        const SolverConfig *cfg_c, const SolverState *cand, double score,
        int *decrypted, EngineStats *st, EngineGlobalBest *gb,
        pthread_mutex_t *mtx, bool verbose, bool allow_report) {
    if (mtx) pthread_mutex_lock(mtx);
    if (!gb->have || score > gb->score) {
        gb->have = true;
        gb->score = score;
        m->copy_state(cfg_c, cand, &gb->state);
        vec_copy(decrypted, gb->decrypted, ctx->cipher_len);
        if (verbose && allow_report && m->report_verbose)
            m->report_verbose(ctx, cfg_c, &gb->state, score, decrypted, st);
    }
    if (mtx) pthread_mutex_unlock(mtx);
}

// Worker-count for the restart split: clamp to [1, n_restarts]; deterministic shapes
// (which early-exit on the first best) stay single-threaded.
static int engine_plan_threads(int n_threads, int n_restarts, bool deterministic) {
    int T = n_threads;
    if (T < 1) T = 1;
    if (deterministic) T = 1;
    if (T > n_restarts) T = n_restarts;
    if (T < 1) T = 1;
    return T;
}

// =====================================================================
//  Warm start (successive halving, -halving)
// =====================================================================
//
// When run_solver's successive halving re-runs a SURVIVING config at a later rung, it
// hands the config's best state so far to run_one_config through this file-static
// slot (set on the main thread before the call, read-only during it, cleared after).
// The global best is pre-seeded with it, so a rung can never return a worse state
// than the config already had; and the generic / incremental restart ranges start
// with it as their "best", so backtracking (and -kick) resume from it instead of the
// search starting cold. PSO and PT only take the pre-seeded global best. With
// -halving off the slot is never set and every driver runs exactly as before.
typedef struct {
    bool have;
    SolverState state;
    int decrypted[MAX_CIPHER_LENGTH];
    double score;
} EngineWarm;
static EngineWarm g_warm;

// Reset a driver's shared global best, pre-seeding it with the warm state if any.
static void engine_gb_init(const CipherModel *m, const SolverConfig *cfg_c,
                           const SolverCtx *ctx, EngineGlobalBest *gb) {
    gb->have = false; gb->score = 0.0;
    if (!g_warm.have) return;
    gb->have = true;
    gb->score = g_warm.score;
    m->copy_state(cfg_c, &g_warm.state, &gb->state);
    vec_copy(g_warm.decrypted, gb->decrypted, ctx->cipher_len);
}

// =====================================================================
//  Annealing schedule + automatic temperature calibration (-autotemp)
// =====================================================================
//
// Every type's score lives on its own scale (reward-only log(1+count) sums, mean
// log10 probabilities, model score_adjust terms...), so a fixed init_temp is only
// right for the type it was tuned on -- hence the hand-tuned temperatures in the
// SearchDefaults registry. -autotemp measures the SCALE instead, per config, through
// nothing but the model hooks (seed / perturb / decrypt), so it is cipher-agnostic:
// draw random seed states, apply one perturb() to each, collect the WORSENING deltas,
// and set T0 so the median worsening move is accepted with probability
// auto_temp_accept:  T0 = median|d| / -ln(p0).
//
// The FLOOR keeps the configured cooling RANGE: Tmin = T0 * (min_temp / init_temp)
// (100x by default). Calibrating Tmin from move deltas near a greedy local optimum
// was tried first and failed badly (Playfair 97.5% -> 9.7%, homophonic 99.9% ->
// 64.9%): near a good state the typical worsening move is LARGE (there is more
// English to break), so a median-based floor came out 8-100x too warm and the search
// never froze. The configured ratio encodes "how many decades to cool"; the
// calibration supplies only the score scale.
//
// Calibration runs on the calling (main) thread BEFORE the restart split, so a run
// stays deterministic per (seed, -nthreads). Explicit -inittemp / -mintemp /
// -coolingrate win over the calibrated value. With -autotemp off nothing here draws
// from the RNG and the schedule is computed exactly as before (bit-identical).

#define AUTOTEMP_RAND_PAIRS 200   // random (seed, one-move) samples for T0

static int cmp_double_asc(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double median_of(double *v, int n) {
    qsort(v, (size_t)n, sizeof *v, cmp_double_asc);
    return (n & 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Measure the model's move-delta scale for this config and write a calibrated start
// temperature. Returns false (output untouched) if no worsening move was observed (a
// flat or degenerate landscape), in which case the caller keeps cfg's.
static bool engine_calibrate_t0(const CipherModel *m, SolverCtx *ctx,
                                const SolverConfig *cfg_c, double *t0_out, int *n_out) {
    ColossusConfig *cfg = ctx->cfg;
    static SolverState a, b;
    static int dec[MAX_CIPHER_LENGTH];
    static double d[AUTOTEMP_RAND_PAIRS];

    // Keep the probe to <= ~5% of this config's search budget (floor 30 pairs), so
    // -autotemp stays negligible even on short schedules / many-config sweeps.
    int n_rand = AUTOTEMP_RAND_PAIRS;
    double budget = (double)(cfg->n_restarts > 0 ? cfg->n_restarts : 1) *
                    (double)(cfg->n_hill_climbs > 0 ? cfg->n_hill_climbs : 1);
    if (2.0 * n_rand > 0.05 * budget) {
        n_rand = (int)(0.025 * budget);
        if (n_rand < 30) n_rand = 30;
    }

    double adjust, s_a, s_b;
    bool fp;
    int n = 0;
    for (int i = 0; i < n_rand; i++) {
        m->seed(ctx, cfg_c, &a);
        adjust = 0.0;
        m->decrypt(ctx, cfg_c, &a, dec, &adjust);
        s_a = engine_score(ctx, dec, adjust);
        m->copy_state(cfg_c, &a, &b);
        fp = true;
        m->perturb(ctx, cfg_c, &b, &fp);
        adjust = 0.0;
        m->decrypt(ctx, cfg_c, &b, dec, &adjust);
        s_b = engine_score(ctx, dec, adjust);
        if (s_b < s_a) d[n++] = s_a - s_b;
    }
    *n_out = n;
    if (n == 0) return false;

    double p0 = cfg->auto_temp_accept;
    if (!(p0 > 0.0 && p0 < 1.0)) p0 = 0.5;
    double t0 = median_of(d, n) / -log(p0);
    if (!(t0 > 0.0)) return false;
    *t0_out = t0;
    return true;
}

// The annealing schedule for one config: start temperature + per-step geometric
// cooling. Without -autotemp (or off the anneal shape) this is exactly the original
// inline computation. With it, the calibrated T0 replaces cfg's (unless -inittemp
// was given) and the floor keeps cfg's min/init ratio (unless -mintemp was given).
static void engine_temps(const CipherModel *m, SolverCtx *ctx, const SolverConfig *cfg_c,
                         SearchShape shape, double *t0_out, double *tmin_out) {
    ColossusConfig *cfg = ctx->cfg;
    double t0 = cfg->init_temp, tmin = cfg->min_temp;

    if (cfg->auto_temp && shape == SHAPE_ANNEAL) {
        double ct0 = 0.0;
        int n = 0;
        bool ok = engine_calibrate_t0(m, ctx, cfg_c, &ct0, &n);
        if (ok && !cfg->init_temp_cli) {
            if (!cfg->min_temp_cli && cfg->init_temp > 0.0)
                tmin = ct0 * (cfg->min_temp / cfg->init_temp);
            t0 = ct0;
        }
        if (cfg->verbose)
            printf("autotemp [period %d]: inittemp %.6g  mintemp %.6g  (%d worsening samples)\n",
                   cfg_c->period, t0, tmin, n);
    }
    *t0_out = t0; *tmin_out = tmin;
}

static void engine_schedule(const CipherModel *m, SolverCtx *ctx, const SolverConfig *cfg_c,
                            SearchShape shape, double *temp_start, double *cooling) {
    ColossusConfig *cfg = ctx->cfg;
    double t0, tmin;
    engine_temps(m, ctx, cfg_c, shape, &t0, &tmin);

    *temp_start = t0;
    if (cfg->cooling_rate > 0.0) {
        *cooling = cfg->cooling_rate;
    } else {
        *cooling = 1.0;
        if (cfg->n_hill_climbs > 1)
            *cooling = pow(tmin / t0, 1.0 / (double)(cfg->n_hill_climbs - 1));
    }
}

// =====================================================================
//  Iterated-local-search kick (-kick K)
// =====================================================================
//
// Backtracking resumes a restart from the worker's best state exactly; a fresh seed
// throws it away. A kick sits between the two: copy the best state and apply 1..K
// random perturb() moves (accepted unconditionally), so the restart begins NEAR the
// best basin but off its exact point -- the classic iterated-local-search
// perturbation, built only from the model's own move operator (cipher-agnostic).
// Kicks come from the worker's OWN best (not the shared global best) so a run stays
// deterministic per (seed, -nthreads) and threads keep exploring separate regions.
static void engine_kick(const CipherModel *m, const SolverCtx *ctx, const SolverConfig *cfg_c,
                        const SolverState *best, SolverState *out) {
    m->copy_state(cfg_c, best, out);
    int k = 1 + rand_int(0, ctx->cfg->kick_max);
    bool fp = true;
    for (int i = 0; i < k; i++) m->perturb(ctx, cfg_c, out, &fp);
}

// Incremental variant of run_one_config (same restart / annealing / backtrack /
// best-tracking skeleton) for models that supply the score_neighbor/commit/sync
// hooks. The current state's decryption (cur_dec) is kept live; each neighbour is
// scored as a delta and only committed into cur_dec + the model caches on accept,
// so the per-iteration cost is O(positions the move touched) rather than O(N).
typedef struct { SolverState cur, loc, best;
                 int cur_dec[MAX_CIPHER_LENGTH], best_dec[MAX_CIPHER_LENGTH]; } IncWorkspace;

// One incremental restart range [rs_begin, rs_end) on a private workspace, merging
// its bests into gb. Mirrors the original run_one_config_incremental restart body.
static void inc_restart_range(const CipherModel *m, SolverCtx *ctx,
        const SolverConfig *cfg_c, SearchShape shape, bool deterministic,
        double temp_start, double cooling, int rs_begin, int rs_end,
        IncWorkspace *ws, EngineGlobalBest *gb, pthread_mutex_t *mtx) {
    ColossusConfig *cfg = ctx->cfg;
    double best_score = 0.0, cur_score, loc_score, adjust;
    bool have_best = false, force_primary = true, done = false;
    if (g_warm.have) {   // successive-halving survivor: resume from its best so far
        m->copy_state(cfg_c, &g_warm.state, &ws->best);
        vec_copy(g_warm.decrypted, ws->best_dec, ctx->cipher_len);
        best_score = g_warm.score; have_best = true;
    }

    EngineStats st;
    memset(&st, 0, sizeof st);
    st.start_time = wall_time_sec();

    for (int rs = rs_begin; rs < rs_end && !done; rs++) {
        st.n_restarts = rs;

        if (have_best && cfg->kick_max > 0 && frand() < cfg->kick_prob) {
            engine_kick(m, ctx, cfg_c, &ws->best, &ws->cur);
            adjust = 0.0;
            m->decrypt(ctx, cfg_c, &ws->cur, ws->cur_dec, &adjust);
            cur_score = engine_score(ctx, ws->cur_dec, adjust);
            st.n_kicks++;
        } else if (have_best && frand() < cfg->backtracking_probability) {
            m->copy_state(cfg_c, &ws->best, &ws->cur);
            vec_copy(ws->best_dec, ws->cur_dec, ctx->cipher_len);
            cur_score = best_score;
            st.n_backtracks++;
        } else {
            m->seed(ctx, cfg_c, &ws->cur);
            adjust = 0.0;
            m->decrypt(ctx, cfg_c, &ws->cur, ws->cur_dec, &adjust);
            cur_score = engine_score(ctx, ws->cur_dec, adjust);
        }
        // (Re)build the model caches so they describe the current decryption.
        m->sync_caches(ctx, cfg_c, ws->cur_dec);

        force_primary = true;

        double temp = temp_start;
        for (int it = 0; it < cfg->n_hill_climbs && !done; it++) {
            st.n_iterations++;

            m->copy_state(cfg_c, &ws->cur, &ws->loc);
            m->perturb(ctx, cfg_c, &ws->loc, &force_primary);

            loc_score = m->score_neighbor(ctx, cfg_c, &ws->cur, &ws->loc, ws->cur_dec, cur_score);

            bool accept;
            if (loc_score > cur_score) {
                accept = true;
            } else if (shape == SHAPE_ANNEAL) {
                accept = frand() < exp((loc_score - cur_score) / temp);
            } else {
                accept = frand() < cfg->slip_probability;
            }
            if (accept) {
                if (loc_score <= cur_score) st.n_slips++;
                m->commit_neighbor(ctx, cfg_c, ws->cur_dec);   // advance cur_dec + caches
                m->copy_state(cfg_c, &ws->loc, &ws->cur);
                cur_score = loc_score;
            }
            temp *= cooling;

            if (!have_best || cur_score > best_score) {
                best_score = cur_score; have_best = true;
                m->copy_state(cfg_c, &ws->cur, &ws->best);
                vec_copy(ws->cur_dec, ws->best_dec, ctx->cipher_len);
                engine_publish_best(m, ctx, cfg_c, &ws->cur, cur_score,
                                    ws->cur_dec, &st, gb, mtx, cfg->verbose, true);
                if (deterministic) done = true;
            }
        }
    }
}

typedef struct {
    const CipherModel *m; const SolverConfig *cfg_c;
    SearchShape shape; bool deterministic; double temp_start, cooling;
    int rs_begin, rs_end; uint32_t seed;
    IncWorkspace *ws; EngineGlobalBest *gb; pthread_mutex_t *mtx;
    SolverCtx ctx_copy;   // shallow copy of ctx, repointed at this worker's scratch
} IncThreadArg;

static void *inc_thread_main(void *p) {
    IncThreadArg *a = (IncThreadArg *)p;
    rng_state = a->seed;
    inc_restart_range(a->m, &a->ctx_copy, a->cfg_c, a->shape, a->deterministic,
                      a->temp_start, a->cooling, a->rs_begin, a->rs_end,
                      a->ws, a->gb, a->mtx);
    return NULL;
}

// The incremental fast-path supports -nthreads only for models that ALSO supply the
// scratch_clone/scratch_free hooks: its live neighbour caches live in
// ctx->model_scratch (a single shared pointer), so each worker needs its own private
// scratch (a shallow ctx copy repointed at a per-thread clone), exactly like the
// generic/PSO drivers give each worker its own workspace. A model that leaves the
// clone hooks NULL (or -nthreads <= 1) takes the verbatim sequential path -- so every
// fixed-seed solve stays bit-identical there.
static double run_one_config_incremental(const CipherModel *m, SolverCtx *ctx,
                                         const SolverConfig *cfg_c,
                                         SolverState *out_best, int *out_decrypted) {
    ColossusConfig *cfg = ctx->cfg;

    SearchShape shape = m->shape;
    if (cfg->method == METHOD_SHOTGUN) shape = SHAPE_SHOTGUN;
    else if (cfg->method == METHOD_ANNEAL) shape = SHAPE_ANNEAL;
    bool deterministic = (shape == SHAPE_DETERMINISTIC);

    double temp_start, cooling;
    engine_schedule(m, ctx, cfg_c, shape, &temp_start, &cooling);

    static EngineGlobalBest gb;
    engine_gb_init(m, cfg_c, ctx, &gb);

    int T = engine_plan_threads(cfg->n_threads, cfg->n_restarts, deterministic);
    if (T <= 1 || !m->scratch_clone || !m->scratch_free) {
        // Sequential path: single restart range on the calling thread, over the
        // file-static workspace + the owner scratch, main-thread RNG, no mutex ->
        // bit-identical to before.
        static IncWorkspace ws;
        inc_restart_range(m, ctx, cfg_c, shape, deterministic, temp_start, cooling,
                          0, cfg->n_restarts, &ws, &gb, NULL);
    } else {
        uint32_t base_seed = fast_rand();
        pthread_mutex_t mtx; pthread_mutex_init(&mtx, NULL);
        pthread_t *tids = malloc((size_t)T * sizeof *tids);
        IncThreadArg *args = malloc((size_t)T * sizeof *args);
        IncWorkspace *wss = malloc((size_t)T * sizeof *wss);
        bool ok = tids && args && wss;
        if (ok)
            for (int t = 0; t < T; t++) args[t].ctx_copy.model_scratch = NULL;  // = "no clone yet"
        if (ok)
            for (int t = 0; t < T; t++) {
                void *sc = m->scratch_clone(ctx);
                if (!sc) { ok = false; break; }
                args[t].ctx_copy = *ctx;                 // shallow copy of the shared ctx
                args[t].ctx_copy.model_scratch = sc;     // ... repointed at this worker's scratch
            }
        if (ok) {
            int per = cfg->n_restarts / T, rem = cfg->n_restarts % T, start = 0;
            for (int t = 0; t < T; t++) {
                int cnt = per + (t < rem ? 1 : 0);   // contiguous split of [0, n_restarts)
                args[t].m = m; args[t].cfg_c = cfg_c; args[t].shape = shape;
                args[t].deterministic = deterministic;
                args[t].temp_start = temp_start; args[t].cooling = cooling;
                args[t].rs_begin = start; args[t].rs_end = start + cnt;
                args[t].seed = rng_seed_thread(base_seed, t);
                args[t].ws = &wss[t]; args[t].gb = &gb; args[t].mtx = &mtx;
                start += cnt;
                pthread_create(&tids[t], NULL, inc_thread_main, &args[t]);
            }
            for (int t = 0; t < T; t++) pthread_join(tids[t], NULL);
        } else {
            // Allocation/clone failed: fall back to one sequential range (owner scratch).
            static IncWorkspace fb_ws;
            inc_restart_range(m, ctx, cfg_c, shape, deterministic, temp_start, cooling,
                              0, cfg->n_restarts, &fb_ws, &gb, NULL);
        }
        if (args)
            for (int t = 0; t < T; t++)
                if (args[t].ctx_copy.model_scratch) m->scratch_free(args[t].ctx_copy.model_scratch);
        free(tids); free(args); free(wss);
        pthread_mutex_destroy(&mtx);
    }

    if (!gb.have) return 0.0;
    m->copy_state(cfg_c, &gb.state, out_best);
    vec_copy(gb.decrypted, out_decrypted, ctx->cipher_len);
    return gb.score;
}

// =====================================================================
//  Particle swarm optimisation (SHAPE_PSO / -method pso)
// =====================================================================
//
// A third optimisation method, sibling to the shotgun / anneal climbers above,
// and -- like them -- COMPLETELY CIPHER-AGNOSTIC: it drives every cipher type
// through nothing but the model's existing hooks (seed / perturb / copy_state /
// decrypt) plus a generic Hamming distance over the raw SolverState lanes. It
// never interprets the representation, so a permutation stays a permutation, a
// keyword stays a keyword, a homophone map stays a map.
//
// Discrete swarm: a particle's "position" IS a SolverState. The two PSO
// primitives are built from the model's own neighbour operator:
//   * "pull toward an attractor (pbest/gbest)" = apply perturb() moves and keep
//     only those that do not increase the Hamming distance to the attractor
//     (pull_toward). Every kept move is the model's own move, so validity is
//     automatic.
//   * "inertia / momentum" = a few plain random perturb() moves.
// Each particle then does a short greedy local refinement (memetic PSO) before
// its decrypt+score updates the personal best (pbest) and the global best
// (gbest). The swarm reuses the engine budget knobs: n_particles particles run
// for n_hill_climbs iterations, relaunched n_restarts times.

#define MAX_PSO_PARTICLES 128   // swarm-size cap (n_particles is clamped to this)
#define PSO_PULL_ATTEMPTS  12   // tries to find a distance-reducing move per pull step

// Generic Hamming distance between two states: count of differing entries over the
// active lanes the engine already tracks (the fixed 26-entry keyword lanes, the
// cycleword to its length, the key lane to key_len). For polyalphabetic types the
// cycleword length is the config's `period`; non-polyalpha types never touch the
// cycleword lane (it stays zero across all particles) so comparing it is a no-op.
// Dead lanes are seeded identically and never moved by perturb(), so they
// contribute nothing -- this only needs to be a monotone proxy, not an exact metric.
static int state_distance(const SolverConfig *cfg_c,
                          const SolverState *a, const SolverState *b) {
    int d = 0;
    for (int i = 0; i < ALPHABET_SIZE; i++) {
        if (a->pt_keyword[i] != b->pt_keyword[i]) d++;
        if (a->ct_keyword[i] != b->ct_keyword[i]) d++;
    }
    int cw = cfg_c->period;
    if (cw < 0) cw = 0;
    if (cw > MAX_CYCLEWORD_LEN) cw = MAX_CYCLEWORD_LEN;
    for (int i = 0; i < cw; i++)
        if (a->cycleword[i] != b->cycleword[i]) d++;
    int kl = a->key_len < b->key_len ? a->key_len : b->key_len;
    for (int i = 0; i < kl; i++)
        if (a->key[i] != b->key[i]) d++;
    return d;
}

// Move `st` up to n_moves of the model's own perturb() moves toward `target`,
// keeping only strictly-closer moves (a few attempts each); stops early once it
// can find no closer neighbour. `trial` is caller-provided scratch. Pulls never
// decrypt -- they only compare Hamming distances -- so they are cheap.
static void pull_toward(const CipherModel *m, const SolverCtx *ctx,
                        const SolverConfig *cfg_c, SolverState *st,
                        const SolverState *target, int n_moves, SolverState *trial) {
    bool force_primary = false;
    int dist = state_distance(cfg_c, st, target);
    for (int mv = 0; mv < n_moves && dist > 0; mv++) {
        bool accepted = false;
        for (int attempt = 0; attempt < PSO_PULL_ATTEMPTS; attempt++) {
            m->copy_state(cfg_c, st, trial);
            m->perturb(ctx, cfg_c, trial, &force_primary);
            int nd = state_distance(cfg_c, trial, target);
            if (nd < dist) {
                m->copy_state(cfg_c, trial, st);
                dist = nd;
                accepted = true;
                break;
            }
        }
        if (!accepted) break;   // stuck: no closer neighbour found, stop pulling
    }
}

// Run one outer config under particle-swarm optimisation. Same contract as
// run_one_config: writes the best state + its decryption to the out params and
// returns the best score. Always uses the full decrypt+score path (the optional
// incremental fast-path hooks are not used here).
typedef struct {
    SolverState *particle;    // [np]
    SolverState *pbest;       // [np]
    double      *pbest_score; // [np]
    SolverState gbest, trial, loc;
    int decrypted[MAX_CIPHER_LENGTH], gbest_dec[MAX_CIPHER_LENGTH];
} PsoWorkspace;

// One PSO swarm-relaunch range [rs_begin, rs_end) on a private workspace, merging its
// global bests into gb. Mirrors the original run_one_config_pso relaunch body. The
// swarm-seed pass publishes to gb but does NOT log (allow_report=false), matching the
// original which only reported on the social-update improvement.
static void pso_restart_range(const CipherModel *m, SolverCtx *ctx,
        const SolverConfig *cfg_c, int np, int refine, int rs_begin, int rs_end,
        PsoWorkspace *ws, EngineGlobalBest *gb, pthread_mutex_t *mtx) {
    ColossusConfig *cfg = ctx->cfg;
    double gbest_score = 0.0, adjust;
    bool have_gbest = false, force_primary = false;

    EngineStats st;
    memset(&st, 0, sizeof st);
    st.start_time = wall_time_sec();

    for (int rs = rs_begin; rs < rs_end; rs++) {
        st.n_restarts = rs;

        // (Re)seed the swarm and initialise personal / global bests.
        for (int p = 0; p < np; p++) {
            m->seed(ctx, cfg_c, &ws->particle[p]);
            adjust = 0.0;
            m->decrypt(ctx, cfg_c, &ws->particle[p], ws->decrypted, &adjust);
            double sc = engine_score(ctx, ws->decrypted, adjust);
            m->copy_state(cfg_c, &ws->particle[p], &ws->pbest[p]);
            ws->pbest_score[p] = sc;
            if (!have_gbest || sc > gbest_score) {
                gbest_score = sc; have_gbest = true;
                m->copy_state(cfg_c, &ws->particle[p], &ws->gbest);
                vec_copy(ws->decrypted, ws->gbest_dec, ctx->cipher_len);
                engine_publish_best(m, ctx, cfg_c, &ws->gbest, gbest_score,
                                    ws->gbest_dec, &st, gb, mtx, cfg->verbose, false);
            }
        }

        for (int it = 0; it < cfg->n_hill_climbs; it++) {
            st.n_iterations++;
            for (int p = 0; p < np; p++) {
                // 1. inertia: a little random momentum (exploration).
                int n_inertia = (int)(cfg->inertia * (1.0 + frand()) + 0.5);
                for (int k = 0; k < n_inertia; k++)
                    m->perturb(ctx, cfg_c, &ws->particle[p], &force_primary);

                // 2. cognitive pull toward this particle's personal best.
                int n_cog = (int)(cfg->cognitive * frand() *
                                  state_distance(cfg_c, &ws->particle[p], &ws->pbest[p]) + 0.5);
                if (n_cog > 0)
                    pull_toward(m, ctx, cfg_c, &ws->particle[p], &ws->pbest[p], n_cog, &ws->trial);

                // 3. social pull toward the global best.
                int n_soc = (int)(cfg->social * frand() *
                                  state_distance(cfg_c, &ws->particle[p], &ws->gbest) + 0.5);
                if (n_soc > 0)
                    pull_toward(m, ctx, cfg_c, &ws->particle[p], &ws->gbest, n_soc, &ws->trial);

                // 4. memetic local refinement: a short greedy hill-climb.
                adjust = 0.0;
                m->decrypt(ctx, cfg_c, &ws->particle[p], ws->decrypted, &adjust);
                double sc = engine_score(ctx, ws->decrypted, adjust);
                for (int k = 0; k < refine; k++) {
                    m->copy_state(cfg_c, &ws->particle[p], &ws->loc);
                    m->perturb(ctx, cfg_c, &ws->loc, &force_primary);
                    double adj2 = 0.0;
                    m->decrypt(ctx, cfg_c, &ws->loc, ws->decrypted, &adj2);
                    double ls = engine_score(ctx, ws->decrypted, adj2);
                    if (ls > sc) { m->copy_state(cfg_c, &ws->loc, &ws->particle[p]); sc = ls; }
                }

                // 5. update personal and global bests.
                if (sc > ws->pbest_score[p]) {
                    m->copy_state(cfg_c, &ws->particle[p], &ws->pbest[p]);
                    ws->pbest_score[p] = sc;
                    if (sc > gbest_score) {
                        gbest_score = sc;
                        m->copy_state(cfg_c, &ws->particle[p], &ws->gbest);
                        adjust = 0.0;
                        m->decrypt(ctx, cfg_c, &ws->gbest, ws->gbest_dec, &adjust);
                        engine_publish_best(m, ctx, cfg_c, &ws->gbest, gbest_score,
                                            ws->gbest_dec, &st, gb, mtx, cfg->verbose, true);
                    }
                }
            }
        }
    }
}

typedef struct {
    const CipherModel *m; SolverCtx *ctx; const SolverConfig *cfg_c;
    int np, refine, rs_begin, rs_end; uint32_t seed;
    PsoWorkspace *ws; EngineGlobalBest *gb; pthread_mutex_t *mtx;
} PsoThreadArg;

static void *pso_thread_main(void *p) {
    PsoThreadArg *a = (PsoThreadArg *)p;
    rng_state = a->seed;
    pso_restart_range(a->m, a->ctx, a->cfg_c, a->np, a->refine,
                      a->rs_begin, a->rs_end, a->ws, a->gb, a->mtx);
    return NULL;
}

static double run_one_config_pso(const CipherModel *m, SolverCtx *ctx,
                                 const SolverConfig *cfg_c,
                                 SolverState *out_best, int *out_decrypted) {
    ColossusConfig *cfg = ctx->cfg;

    int np = cfg->n_particles;
    if (np < 1) np = 1;
    if (np > MAX_PSO_PARTICLES) np = MAX_PSO_PARTICLES;
    int refine = cfg->refine_steps < 0 ? 0 : cfg->refine_steps;

    static EngineGlobalBest gb;
    engine_gb_init(m, cfg_c, ctx, &gb);

    // PSO is never a model default (reached only via -method pso), so shape is PSO,
    // never deterministic -> the restart split is purely over swarm relaunches.
    int T = engine_plan_threads(cfg->n_threads, cfg->n_restarts, false);
    if (T <= 1) {
        static SolverState s_particle[MAX_PSO_PARTICLES], s_pbest[MAX_PSO_PARTICLES];
        static double s_pbest_score[MAX_PSO_PARTICLES];
        static PsoWorkspace ws;
        ws.particle = s_particle; ws.pbest = s_pbest; ws.pbest_score = s_pbest_score;
        pso_restart_range(m, ctx, cfg_c, np, refine, 0, cfg->n_restarts, &ws, &gb, NULL);
    } else {
        uint32_t base_seed = fast_rand();
        pthread_mutex_t mtx; pthread_mutex_init(&mtx, NULL);
        pthread_t *tids = malloc((size_t)T * sizeof *tids);
        PsoThreadArg *args = malloc((size_t)T * sizeof *args);
        PsoWorkspace *wss = malloc((size_t)T * sizeof *wss);
        for (int t = 0; t < T; t++) {   // per-thread swarm arrays
            wss[t].particle = malloc((size_t)np * sizeof(SolverState));
            wss[t].pbest = malloc((size_t)np * sizeof(SolverState));
            wss[t].pbest_score = malloc((size_t)np * sizeof(double));
        }
        int per = cfg->n_restarts / T, rem = cfg->n_restarts % T, start = 0;
        for (int t = 0; t < T; t++) {
            int cnt = per + (t < rem ? 1 : 0);
            args[t] = (PsoThreadArg){ .m = m, .ctx = ctx, .cfg_c = cfg_c, .np = np,
                .refine = refine, .rs_begin = start, .rs_end = start + cnt,
                .seed = rng_seed_thread(base_seed, t), .ws = &wss[t], .gb = &gb, .mtx = &mtx };
            start += cnt;
            pthread_create(&tids[t], NULL, pso_thread_main, &args[t]);
        }
        for (int t = 0; t < T; t++) pthread_join(tids[t], NULL);
        for (int t = 0; t < T; t++) { free(wss[t].particle); free(wss[t].pbest); free(wss[t].pbest_score); }
        free(tids); free(args); free(wss);
        pthread_mutex_destroy(&mtx);
    }

    if (!gb.have) return 0.0;
    m->copy_state(cfg_c, &gb.state, out_best);
    double adjust = 0.0;
    m->decrypt(ctx, cfg_c, &gb.state, out_decrypted, &adjust);
    return gb.score;
}

// Hill-climb one outer config: shotgun restarts + per-iteration neighbour move,
// with SHOTGUN slip / ANNEAL Metropolis acceptance and best-state tracking. Writes
// the config's best state to *out_best and its decryption to out_decrypted, and
// returns the best score.
typedef struct { SolverState cur, loc, best; int decrypted[MAX_CIPHER_LENGTH]; } GenWorkspace;

// One generic (non-incremental) restart range [rs_begin, rs_end) on a private
// workspace, merging its bests into gb. Mirrors the original run_one_config restart
// body; the "restart-0 backtrack draws no RNG" invariant holds because have_best
// starts false (best is only recorded inside the inner loop).
static void gen_restart_range(const CipherModel *m, SolverCtx *ctx,
        const SolverConfig *cfg_c, SearchShape shape, bool deterministic,
        double temp_start, double cooling, int rs_begin, int rs_end,
        GenWorkspace *ws, EngineGlobalBest *gb, pthread_mutex_t *mtx) {
    ColossusConfig *cfg = ctx->cfg;
    double best_score = 0.0, cur_score, loc_score, adjust;
    bool have_best = false, force_primary = true, done = false;
    if (g_warm.have) {   // successive-halving survivor: resume from its best so far
        m->copy_state(cfg_c, &g_warm.state, &ws->best);
        best_score = g_warm.score; have_best = true;
    }

    EngineStats st;
    memset(&st, 0, sizeof st);
    st.start_time = wall_time_sec();

    for (int rs = rs_begin; rs < rs_end && !done; rs++) {
        st.n_restarts = rs;

        if (have_best && cfg->kick_max > 0 && frand() < cfg->kick_prob) {
            engine_kick(m, ctx, cfg_c, &ws->best, &ws->cur);
            adjust = 0.0;
            m->decrypt(ctx, cfg_c, &ws->cur, ws->decrypted, &adjust);
            cur_score = engine_score(ctx, ws->decrypted, adjust);
            st.n_kicks++;
        } else if (have_best && frand() < cfg->backtracking_probability) {
            m->copy_state(cfg_c, &ws->best, &ws->cur);
            cur_score = best_score;
            st.n_backtracks++;
        } else {
            m->seed(ctx, cfg_c, &ws->cur);
            adjust = 0.0;
            m->decrypt(ctx, cfg_c, &ws->cur, ws->decrypted, &adjust);
            cur_score = engine_score(ctx, ws->decrypted, adjust);
        }

        // force_primary is the per-restart "must perturb the primary lane" flag
        // (polyalpha's perturbate_keyword_p); the model reads and updates it.
        force_primary = true;

        double temp = temp_start;
        for (int it = 0; it < cfg->n_hill_climbs && !done; it++) {
            st.n_iterations++;

            m->copy_state(cfg_c, &ws->cur, &ws->loc);

            m->perturb(ctx, cfg_c, &ws->loc, &force_primary);

            adjust = 0.0;
            m->decrypt(ctx, cfg_c, &ws->loc, ws->decrypted, &adjust);
            loc_score = engine_score(ctx, ws->decrypted, adjust);

            bool accept;
            if (loc_score > cur_score) {
                accept = true;
            } else if (shape == SHAPE_ANNEAL) {
                accept = frand() < exp((loc_score - cur_score) / temp);
            } else {
                accept = frand() < cfg->slip_probability;
            }
            if (accept) {
                if (loc_score <= cur_score) st.n_slips++;
                m->copy_state(cfg_c, &ws->loc, &ws->cur);
                cur_score = loc_score;
            }
            temp *= cooling;

            if (!have_best || cur_score > best_score) {
                best_score = cur_score; have_best = true;
                m->copy_state(cfg_c, &ws->cur, &ws->best);
                engine_publish_best(m, ctx, cfg_c, &ws->cur, cur_score,
                                    ws->decrypted, &st, gb, mtx, cfg->verbose, true);
                if (deterministic) done = true;
            }
        }
    }
}

typedef struct {
    const CipherModel *m; SolverCtx *ctx; const SolverConfig *cfg_c;
    SearchShape shape; bool deterministic; double temp_start, cooling;
    int rs_begin, rs_end; uint32_t seed;
    GenWorkspace *ws; EngineGlobalBest *gb; pthread_mutex_t *mtx;
} GenThreadArg;

static void *gen_thread_main(void *p) {
    GenThreadArg *a = (GenThreadArg *)p;
    rng_state = a->seed;
    gen_restart_range(a->m, a->ctx, a->cfg_c, a->shape, a->deterministic,
                      a->temp_start, a->cooling, a->rs_begin, a->rs_end,
                      a->ws, a->gb, a->mtx);
    return NULL;
}

// =====================================================================
//  Parallel tempering / replica exchange (-method pt | tempering)
// =====================================================================
//
// A fourth cipher-agnostic method, driven by nothing but the model hooks (seed /
// perturb / copy_state / decrypt). R replicas each run a FIXED-temperature Metropolis
// walk; the temperatures form a geometric ladder from the anneal schedule's init_temp
// (hottest: explores) down to min_temp (coldest: exploits), or the -autotemp
// calibration of them. Every pt_exchange moves the replicas pause and neighbouring
// temperatures attempt a swap, accepted with probability
//     min(1, exp((s_hot - s_cold) * (1/T_cold - 1/T_hot)))
// so a good state found by a hot replica migrates down to the cold end, while a cold
// replica stuck in a local optimum can climb back up and escape. Unlike one geometric
// cooling schedule, which commits early and can only escape by restarting, the hot
// end keeps exploring for the whole run. Swaps exchange temperature LABELS (slot
// indices), never the ~40 KB states. Swap pairs alternate even/odd per exchange.
//
// Budget: n_hill_climbs moves PER REPLICA, n_restarts independent PT runs (each re-
// seeds every replica). A run therefore costs R x one anneal restart's moves --
// compare methods at matched total moves.
//
// Threads: -nthreads splits the REPLICAS (not the restarts) across a persistent
// worker pool that meets at a barrier at each exchange; replica r always runs on
// worker r % T. Each replica owns its RNG stream (seeded per replica from the main
// RNG), and only the main thread draws for the swaps and the per-restart seeds, so a
// PT run is BIT-IDENTICAL AT ANY -nthreads -- stronger than the restart-split
// drivers, which are deterministic only per (seed, N).
//
// Incremental-hook models (homophonic, aristocrat, ...) run here through their plain
// decrypt() hook (always present); their decrypt may touch ctx->model_scratch, so
// they get one cloned scratch per worker via scratch_clone, or a single worker when
// the model has no clone hook.

#define MAX_PT_REPLICAS 64

typedef struct {
    SolverState cur, loc, best;
    int dec[MAX_CIPHER_LENGTH];        // scratch decrypt of the candidate
    int best_dec[MAX_CIPHER_LENGTH];
    double score, best_score;
    uint32_t rng;                      // this replica's private RNG stream
    bool fp;                           // perturb's force_primary carry
    bool need_seed;                    // (re)seed at the start of the next block
    bool best_new;                     // best improved since the main thread last merged it
    long iters;
} PtReplica;

// A reusable counting barrier (macOS has no pthread_barrier_t).
typedef struct {
    pthread_mutex_t mtx; pthread_cond_t cv;
    int n, count, gen;
} EngBarrier;

static void eng_barrier_init(EngBarrier *b, int n) {
    pthread_mutex_init(&b->mtx, NULL); pthread_cond_init(&b->cv, NULL);
    b->n = n; b->count = 0; b->gen = 0;
}
static void eng_barrier_destroy(EngBarrier *b) {
    pthread_mutex_destroy(&b->mtx); pthread_cond_destroy(&b->cv);
}
static void eng_barrier_wait(EngBarrier *b) {
    pthread_mutex_lock(&b->mtx);
    int g = b->gen;
    if (++b->count == b->n) { b->count = 0; b->gen++; pthread_cond_broadcast(&b->cv); }
    else while (g == b->gen) pthread_cond_wait(&b->cv, &b->mtx);
    pthread_mutex_unlock(&b->mtx);
}

// Run one replica for `steps` Metropolis moves at temperature `temp` (seeding it
// first if flagged), on its own RNG stream. Touches only the replica.
static void pt_run_replica(const CipherModel *m, SolverCtx *ctx, const SolverConfig *cfg_c,
                           PtReplica *r, double temp, int steps) {
    uint32_t saved = rng_state;
    rng_state = r->rng;
    double adjust;

    if (r->need_seed) {
        m->seed(ctx, cfg_c, &r->cur);
        adjust = 0.0;
        m->decrypt(ctx, cfg_c, &r->cur, r->dec, &adjust);
        r->score = engine_score(ctx, r->dec, adjust);
        r->fp = true;
        m->copy_state(cfg_c, &r->cur, &r->best);
        vec_copy(r->dec, r->best_dec, ctx->cipher_len);
        r->best_score = r->score;
        r->best_new = true;
        r->need_seed = false;
    }

    for (int it = 0; it < steps; it++) {
        m->copy_state(cfg_c, &r->cur, &r->loc);
        m->perturb(ctx, cfg_c, &r->loc, &r->fp);
        adjust = 0.0;
        m->decrypt(ctx, cfg_c, &r->loc, r->dec, &adjust);
        double s = engine_score(ctx, r->dec, adjust);
        if (s > r->score || frand() < exp((s - r->score) / temp)) {
            m->copy_state(cfg_c, &r->loc, &r->cur);
            r->score = s;
            if (s > r->best_score) {
                r->best_score = s;
                m->copy_state(cfg_c, &r->cur, &r->best);
                vec_copy(r->dec, r->best_dec, ctx->cipher_len);
                r->best_new = true;
            }
        }
    }
    r->iters += steps;

    r->rng = rng_state;
    rng_state = saved;
}

// Fill the temperature ladder (slot 0 = coldest). Fixed: geometric t_lo..t_hi. Annealed:
// the hottest rung sits on the anneal schedule at run fraction `frac` (t_hi -> t_lo),
// each colder rung a factor `spread` below its neighbour.
static void pt_set_ladder(double *temps, int R, bool fixed, double t_hi, double t_lo,
                          double spread, double frac) {
    if (fixed) {
        for (int k = 0; k < R; k++)
            temps[k] = t_lo * pow(t_hi / t_lo, (double)k / (double)(R - 1));
    } else {
        double top = t_hi * pow(t_lo / t_hi, frac);
        for (int k = 0; k < R; k++)
            temps[k] = top * pow(spread, (double)(k - (R - 1)));
    }
}

typedef struct {
    const CipherModel *m; const SolverConfig *cfg_c;
    PtReplica *reps; int R;
    const double *temps; const int *slot_of;   // temperature of replica r = temps[slot_of[r]]
    int T;                                     // worker count
    int steps;                                 // moves in the current block
    bool quit;
    EngBarrier start, end;
} PtShared;

typedef struct { PtShared *sh; int tid; SolverCtx ctx; } PtWorker;

static void pt_run_block(PtShared *sh, SolverCtx *ctx, int tid) {
    for (int r = tid; r < sh->R; r += sh->T)
        pt_run_replica(sh->m, ctx, sh->cfg_c, &sh->reps[r], sh->temps[sh->slot_of[r]], sh->steps);
}

static void *pt_worker_main(void *p) {
    PtWorker *w = (PtWorker *)p;
    for (;;) {
        eng_barrier_wait(&w->sh->start);
        if (w->sh->quit) break;
        pt_run_block(w->sh, &w->ctx, w->tid);
        eng_barrier_wait(&w->sh->end);
    }
    return NULL;
}

static double run_one_config_pt(const CipherModel *m, SolverCtx *ctx,
                                const SolverConfig *cfg_c,
                                SolverState *out_best, int *out_decrypted) {
    ColossusConfig *cfg = ctx->cfg;

    int R = cfg->pt_replicas;
    if (R < 2) R = 2;
    if (R > MAX_PT_REPLICAS) R = MAX_PT_REPLICAS;
    int X = cfg->pt_exchange > 0 ? cfg->pt_exchange : 100;

    // Ladder: slot 0 = coldest ... slot R-1 = hottest.
    //   fixed:  geometric t_lo .. t_hi, constant for the whole run (classic PT).
    //   anneal: the hottest rung follows the anneal schedule t_hi -> t_lo over the
    //           n_hill_climbs moves, each colder rung a constant factor pt_spread below
    //           its neighbour; the whole ladder is re-cooled before every block.
    double t_hi, t_lo;
    engine_temps(m, ctx, cfg_c, SHAPE_ANNEAL, &t_hi, &t_lo);
    if (!(t_lo > 0.0) || t_lo >= t_hi) t_lo = 0.01 * t_hi;
    double spread = cfg->pt_spread > 1.0 ? cfg->pt_spread : 1.5;
    double temps[MAX_PT_REPLICAS];
    pt_set_ladder(temps, R, cfg->pt_fixed, t_hi, t_lo, spread, 0.0);

    PtReplica *reps = malloc((size_t)R * sizeof *reps);
    if (!reps) { fprintf(stderr, "pt: out of memory\n"); return 0.0; }
    int slot_of[MAX_PT_REPLICAS], rep_at[MAX_PT_REPLICAS];
    long sw_try[MAX_PT_REPLICAS] = {0}, sw_acc[MAX_PT_REPLICAS] = {0};

    // Workers: incremental-hook models need a cloned scratch per worker (or one worker).
    bool incremental = m->score_neighbor && m->commit_neighbor && m->sync_caches;
    int T = cfg->n_threads < 1 ? 1 : cfg->n_threads;
    if (T > R) T = R;
    if (incremental && (!m->scratch_clone || !m->scratch_free)) T = 1;

    PtShared sh = { .m = m, .cfg_c = cfg_c, .reps = reps, .R = R,
                    .temps = temps, .slot_of = slot_of, .T = T, .steps = 0, .quit = false };
    PtWorker *workers = NULL;
    pthread_t *tids = NULL;
    if (T > 1) {
        workers = calloc((size_t)T, sizeof *workers);
        tids = malloc((size_t)T * sizeof *tids);
        bool ok = workers && tids;
        for (int t = 1; ok && t < T; t++) {
            workers[t].sh = &sh; workers[t].tid = t; workers[t].ctx = *ctx;
            if (incremental) {
                workers[t].ctx.model_scratch = m->scratch_clone(ctx);
                if (!workers[t].ctx.model_scratch) ok = false;
            }
        }
        if (!ok) {   // allocation / clone failed: fall back to the calling thread alone
            if (workers && incremental)
                for (int t = 1; t < T; t++)
                    if (workers[t].ctx.model_scratch) m->scratch_free(workers[t].ctx.model_scratch);
            free(workers); free(tids); workers = NULL; tids = NULL;
            T = 1; sh.T = 1;
        } else {
            eng_barrier_init(&sh.start, T);
            eng_barrier_init(&sh.end, T);
            for (int t = 1; t < T; t++) pthread_create(&tids[t], NULL, pt_worker_main, &workers[t]);
        }
    }

    static EngineGlobalBest gb;
    engine_gb_init(m, cfg_c, ctx, &gb);
    EngineStats st;
    memset(&st, 0, sizeof st);
    st.start_time = wall_time_sec();

    if (cfg->verbose) {
        printf("pt [period %d]: %d replicas, exchange every %d, %d worker(s), %s ladder%s",
               cfg_c->period, R, X, T, cfg->pt_fixed ? "fixed" : "annealed",
               cfg->pt_fixed ? "" : " (start)");
        for (int k = 0; k < R; k++) printf(" %.4g", temps[k]);
        printf("\n");
    }

    for (int rs = 0; rs < cfg->n_restarts; rs++) {
        st.n_restarts = rs;
        uint32_t base = fast_rand();
        for (int r = 0; r < R; r++) {
            reps[r].rng = rng_seed_thread(base, r);
            reps[r].need_seed = true;
            reps[r].iters = 0;
            slot_of[r] = r; rep_at[r] = r;   // replica r starts at slot r
        }

        int done_moves = 0, parity = 0;
        while (done_moves < cfg->n_hill_climbs || reps[0].need_seed) {
            int steps = cfg->n_hill_climbs - done_moves;
            if (steps > X) steps = X;
            if (steps < 0) steps = 0;
            sh.steps = steps;
            if (!cfg->pt_fixed)
                pt_set_ladder(temps, R, false, t_hi, t_lo, spread,
                              cfg->n_hill_climbs > 1 ?
                              (double)done_moves / (double)(cfg->n_hill_climbs - 1) : 0.0);

            if (T > 1) {
                eng_barrier_wait(&sh.start);
                pt_run_block(&sh, ctx, 0);
                eng_barrier_wait(&sh.end);
            } else {
                pt_run_block(&sh, ctx, 0);
            }
            done_moves += steps;
            st.n_iterations += steps * R;

            // Merge replica bests into the global best (main thread only, so no mutex).
            for (int r = 0; r < R; r++)
                if (reps[r].best_new) {
                    reps[r].best_new = false;
                    engine_publish_best(m, ctx, cfg_c, &reps[r].best, reps[r].best_score,
                                        reps[r].best_dec, &st, &gb, NULL, cfg->verbose, true);
                }

            // Neighbour-temperature swaps (main-thread RNG; even/odd pairs alternate).
            for (int k = parity; k + 1 < R; k += 2) {
                PtReplica *cold = &reps[rep_at[k]], *hot = &reps[rep_at[k + 1]];
                double d = (hot->score - cold->score) * (1.0 / temps[k] - 1.0 / temps[k + 1]);
                sw_try[k]++;
                if (d >= 0.0 || frand() < exp(d)) {
                    int a = rep_at[k], b = rep_at[k + 1];
                    rep_at[k] = b; rep_at[k + 1] = a;
                    slot_of[a] = k + 1; slot_of[b] = k;
                    sw_acc[k]++;
                    st.n_slips++;
                }
            }
            parity ^= 1;
            if (steps == 0) break;
        }
    }

    if (T > 1) {
        sh.quit = true;
        eng_barrier_wait(&sh.start);
        for (int t = 1; t < T; t++) pthread_join(tids[t], NULL);
        eng_barrier_destroy(&sh.start); eng_barrier_destroy(&sh.end);
        if (incremental)
            for (int t = 1; t < T; t++) m->scratch_free(workers[t].ctx.model_scratch);
        free(workers); free(tids);
    }

    if (cfg->verbose) {
        printf("pt [period %d]: swap acceptance (cold->hot pairs):", cfg_c->period);
        for (int k = 0; k + 1 < R; k++)
            printf(" %.2f", sw_try[k] ? (double)sw_acc[k] / (double)sw_try[k] : 0.0);
        printf("\n");
    }
    free(reps);

    if (!gb.have) return 0.0;
    m->copy_state(cfg_c, &gb.state, out_best);
    double adjust = 0.0;
    m->decrypt(ctx, cfg_c, &gb.state, out_decrypted, &adjust);
    return gb.score;
}

static double run_one_config(const CipherModel *m, SolverCtx *ctx,
                             const SolverConfig *cfg_c,
                             SolverState *out_best, int *out_decrypted) {

    // Particle swarm (-method pso) is a fully separate, cipher-agnostic driver.
    if (ctx->cfg->method == METHOD_PSO)
        return run_one_config_pso(m, ctx, cfg_c, out_best, out_decrypted);

    // Parallel tempering (-method pt) is likewise its own cipher-agnostic driver.
    if (ctx->cfg->method == METHOD_PT)
        return run_one_config_pt(m, ctx, cfg_c, out_best, out_decrypted);

    // Models exposing the incremental hooks take the fast path; all others fall
    // through to the unchanged generic climber below.
    if (m->score_neighbor && m->commit_neighbor && m->sync_caches)
        return run_one_config_incremental(m, ctx, cfg_c, out_best, out_decrypted);

    ColossusConfig *cfg = ctx->cfg;

    // -method overrides the model's built-in shape on EVERY cipher type (the engine
    // is acceptance-strategy agnostic); METHOD_DEFAULT keeps the model's own shape.
    SearchShape shape = m->shape;
    if (cfg->method == METHOD_SHOTGUN) shape = SHAPE_SHOTGUN;
    else if (cfg->method == METHOD_ANNEAL) shape = SHAPE_ANNEAL;
    bool deterministic = (shape == SHAPE_DETERMINISTIC);

    // Geometric Metropolis annealing schedule (used only by SHAPE_ANNEAL). The
    // start temperature and cooling come from cfg (-inittemp / -coolingrate); when
    // no cooling rate is given it is derived to cool init_temp -> min_temp over the
    // hill-climb. Defaults reproduce the previously hardcoded 0.10 -> 0.001 schedule.
    double temp_start, cooling;
    engine_schedule(m, ctx, cfg_c, shape, &temp_start, &cooling);

    static EngineGlobalBest gb;
    engine_gb_init(m, cfg_c, ctx, &gb);

    int T = engine_plan_threads(cfg->n_threads, cfg->n_restarts, deterministic);
    if (T <= 1) {
        // Sequential path: single restart range on the calling thread, over the
        // file-static workspace, main-thread RNG, no mutex -> bit-identical to before.
        static GenWorkspace ws;
        gen_restart_range(m, ctx, cfg_c, shape, deterministic, temp_start, cooling,
                          0, cfg->n_restarts, &ws, &gb, NULL);
    } else {
        uint32_t base_seed = fast_rand();
        pthread_mutex_t mtx; pthread_mutex_init(&mtx, NULL);
        pthread_t *tids = malloc((size_t)T * sizeof *tids);
        GenThreadArg *args = malloc((size_t)T * sizeof *args);
        GenWorkspace *wss = malloc((size_t)T * sizeof *wss);
        int per = cfg->n_restarts / T, rem = cfg->n_restarts % T, start = 0;
        for (int t = 0; t < T; t++) {
            int cnt = per + (t < rem ? 1 : 0);   // contiguous split of [0, n_restarts)
            args[t] = (GenThreadArg){ .m = m, .ctx = ctx, .cfg_c = cfg_c, .shape = shape,
                .deterministic = deterministic, .temp_start = temp_start, .cooling = cooling,
                .rs_begin = start, .rs_end = start + cnt, .seed = rng_seed_thread(base_seed, t),
                .ws = &wss[t], .gb = &gb, .mtx = &mtx };
            start += cnt;
            pthread_create(&tids[t], NULL, gen_thread_main, &args[t]);
        }
        for (int t = 0; t < T; t++) pthread_join(tids[t], NULL);
        free(tids); free(args); free(wss);
        pthread_mutex_destroy(&mtx);
    }

    if (!gb.have) return 0.0;
    m->copy_state(cfg_c, &gb.state, out_best);
    double adjust = 0.0;
    m->decrypt(ctx, cfg_c, &gb.state, out_decrypted, &adjust);
    return gb.score;
}

// =====================================================================
//  Successive halving across configs (-halving)
// =====================================================================
//
// The flat sweep below gives every climbed config the same -nrestarts budget, so a
// solve over many configs (periods x keyword lengths, (P, H) grids, column counts,
// tokenizations, period pairs) spends almost all of its time on configs that are
// obviously wrong after a few restarts. -halving instead runs RUNGS: rung 0 gives
// every climbed config a small restart budget; each later rung keeps the top 1/eta
// (-halvingeta, default 3) by best score so far and continues them -- warm-started
// from their best state (g_warm), so no work is thrown away -- until one config is
// left. The rungs share the flat sweep's total budget (n_climbed x n_restarts
// restarts) equally -- never exceeding it -- so the survivors receive far more
// restarts each than the flat sweep would give them, at the same total cost.
//
// SWEEP cells (key_len == 0) are exact one-shot evaluations: they are scored as
// before and take no part in halving. Halving is skipped (flat sweep) when fewer
// than 2*eta configs climb. Best states are stored only for up to HALVING_STORE_CAP
// configs (a SolverState is ~40 KB); a survivor that lost its slot keeps its score
// and restarts cold. Ranking is by n-gram score: types whose score is gamed ACROSS
// configs (e.g. Monome-Dinome picks by dictionary coverage) are not helped by it.

#define HALVING_STORE_CAP 256

typedef struct {
    int    cfg_idx;      // index into configs[]
    double score;        // best score so far
    bool   ran;          // has been evaluated at least once
    int    slot;         // store slot holding its best state, or -1
} HalvingEntry;

static int cmp_halving_desc(const void *a, const void *b) {
    const HalvingEntry *x = (const HalvingEntry *)a, *y = (const HalvingEntry *)b;
    if (x->ran != y->ran) return x->ran ? -1 : 1;
    if (x->score != y->score) return x->score > y->score ? -1 : 1;
    return x->cfg_idx - y->cfg_idx;   // stable, deterministic tie-break
}

double run_solver(const CipherModel *m, SolverCtx *ctx) {

    static SolverConfig configs[MAX_SOLVER_CONFIGS];
    static SolverState best_state, cand_state;
    static int best_decrypted[MAX_CIPHER_LENGTH], cand_decrypted[MAX_CIPHER_LENGTH];
    static int sweep_best_decrypted[MAX_CIPHER_LENGTH];
    // Optimal-cycleword histogram scratch, owned by the engine (single-threaded).
    static int hist_by_col[MAX_CYCLEWORD_LEN * ALPHABET_SIZE];
    ctx->hist_by_col = hist_by_col;
    ColossusConfig *cfg = ctx->cfg;

    int nconf = m->enumerate_configs(ctx, configs, MAX_SOLVER_CONFIGS);
    if (nconf <= 0) return 0.0;

    double best_score = 0.0;
    bool have_best = false;
    SolverConfig best_cfg;

    // Successive halving applies only when enough configs CLIMB.
    int eta = cfg->halving_eta >= 2 ? cfg->halving_eta : 3;
    int n_climb = 0;
    if (cfg->halving)
        for (int c = 0; c < nconf; c++)
            if (!(m->key_len && m->key_len(ctx, &configs[c]) == 0)) n_climb++;
    bool halving = cfg->halving && n_climb >= 2 * eta;

    for (int c = 0; c < nconf; c++) {
        SolverConfig *cc = &configs[c];
        bool sweep_cell = m->key_len && m->key_len(ctx, cc) == 0;
        if (halving && !sweep_cell) continue;   // climbed configs run in the rungs below

        if (m->needs_hist) engine_build_hist(ctx, cc->period);

        double sc;
        if (sweep_cell) {
            // SWEEP cell: the config carries no searched key, so a single
            // decrypt+score fully evaluates it. But colossus is a stochastic
            // hill climber WITH RESTARTS, and -nrestarts must never be inert
            // for any model, so the requested restart budget drives this branch
            // too: each restart re-seeds and re-evaluates, and the best sample
            // is kept. (route/railfence seed deterministically, so their
            // complete sweep is re-confirmed per restart; a model with a
            // stochastic seed would draw an independent sample each time.)
            int nrs = ctx->cfg->n_restarts;
            if (nrs < 1) nrs = 1;
            sc = 0.0;
            for (int rs = 0; rs < nrs; rs++) {
                double adjust = 0.0;
                m->seed(ctx, cc, &cand_state);
                m->decrypt(ctx, cc, &cand_state, cand_decrypted, &adjust);
                double s = engine_score(ctx, cand_decrypted, adjust);
                if (rs == 0 || s > sc) {
                    sc = s;
                    vec_copy(cand_decrypted, sweep_best_decrypted, ctx->cipher_len);
                }
            }
            vec_copy(sweep_best_decrypted, cand_decrypted, ctx->cipher_len);
        } else {
            sc = run_one_config(m, ctx, cc, &cand_state, cand_decrypted);
        }

        if (!have_best || sc > best_score) {
            best_score = sc; have_best = true;
            best_cfg = *cc;
            m->copy_state(cc, &cand_state, &best_state);
            vec_copy(cand_decrypted, best_decrypted, ctx->cipher_len);
        }
    }

    if (halving) {
        HalvingEntry *ent = malloc((size_t)n_climb * sizeof *ent);
        int cap = n_climb < HALVING_STORE_CAP ? n_climb : HALVING_STORE_CAP;
        SolverState *store = malloc((size_t)cap * sizeof *store);
        int *slot_owner = malloc((size_t)cap * sizeof *slot_owner);   // entry index or -1
        if (!ent || !store || !slot_owner) {
            fprintf(stderr, "halving: out of memory\n");
            exit(1);
        }
        int ne = 0;
        for (int c = 0; c < nconf; c++)
            if (!(m->key_len && m->key_len(ctx, &configs[c]) == 0))
                ent[ne++] = (HalvingEntry){ .cfg_idx = c, .score = 0.0, .ran = false, .slot = -1 };
        for (int k = 0; k < cap; k++) slot_owner[k] = -1;

        // Rung sizes: n_0 = n_climb, n_{k+1} = ceil(n_k / eta), down to 1.
        int n_rungs = 0;
        for (int n = n_climb; ; n = (n + eta - 1) / eta) { n_rungs++; if (n == 1) break; }
        long total = (long)n_climb * (cfg->n_restarts > 0 ? cfg->n_restarts : 1);
        int saved_restarts = cfg->n_restarts;

        // Budget: each rung takes an equal share of what is LEFT (so a rung that had to
        // round up to 1 restart per config is paid for by the later rungs), at least one
        // restart per alive config; stop when the budget cannot cover the survivors. So
        // halving never spends more restarts than the flat sweep (at -nrestarts 1 it IS
        // the flat sweep: rung 0 consumes everything).
        int alive = n_climb;
        long used = 0;
        for (int rung = 0; rung < n_rungs; rung++) {
            long left = total - used;
            if (left < alive) break;
            int r = (int)((left / (n_rungs - rung)) / alive);
            if (r < 1) r = 1;
            cfg->n_restarts = r;
            used += (long)r * alive;
            if (cfg->verbose)
                printf("\nhalving rung %d/%d: %d config(s) x %d restart(s)\n",
                       rung + 1, n_rungs, alive, r);

            // ent[0..alive-1] are this rung's configs (sorted best-first after rung 0).
            for (int e = 0; e < alive; e++) {
                HalvingEntry *he = &ent[e];
                SolverConfig *cc = &configs[he->cfg_idx];
                if (m->needs_hist) engine_build_hist(ctx, cc->period);

                g_warm.have = false;
                if (he->slot >= 0) {
                    g_warm.have = true;
                    g_warm.score = he->score;
                    m->copy_state(cc, &store[he->slot], &g_warm.state);
                    double adjust = 0.0;
                    m->decrypt(ctx, cc, &g_warm.state, g_warm.decrypted, &adjust);
                }
                double sc = run_one_config(m, ctx, cc, &cand_state, cand_decrypted);
                g_warm.have = false;

                if (!he->ran || sc > he->score) {
                    he->score = sc; he->ran = true;
                    // Keep its best state: own slot, a free slot, or evict the worst-
                    // scoring slot owner if this config now beats it.
                    int slot = he->slot;
                    if (slot < 0) {
                        for (int k = 0; k < cap; k++) if (slot_owner[k] < 0) { slot = k; break; }
                    }
                    if (slot < 0) {
                        int worst = -1;
                        for (int k = 0; k < cap; k++)
                            if (worst < 0 || ent[slot_owner[k]].score < ent[slot_owner[worst]].score)
                                worst = k;
                        if (ent[slot_owner[worst]].score < sc) {
                            ent[slot_owner[worst]].slot = -1;
                            slot = worst;
                        }
                    }
                    if (slot >= 0) {
                        he->slot = slot;
                        slot_owner[slot] = e;
                        m->copy_state(cc, &cand_state, &store[slot]);
                    }
                }
                he->ran = true;

                if (!have_best || sc > best_score) {
                    best_score = sc; have_best = true;
                    best_cfg = *cc;
                    m->copy_state(cc, &cand_state, &best_state);
                    vec_copy(cand_decrypted, best_decrypted, ctx->cipher_len);
                }
            }

            // Rank this rung's configs best-first; the slot owners move with them.
            qsort(ent, (size_t)alive, sizeof *ent, cmp_halving_desc);
            for (int k = 0; k < cap; k++) slot_owner[k] = -1;
            for (int e = 0; e < ne; e++) if (ent[e].slot >= 0) slot_owner[ent[e].slot] = e;

            if (cfg->verbose) {
                int show = alive < 5 ? alive : 5;
                printf("halving rung %d leaders:", rung + 1);
                for (int e = 0; e < show; e++) {
                    SolverConfig *cc = &configs[ent[e].cfg_idx];
                    printf("  [P=%d j=%d k=%d aux=%d,%d] %.4f", cc->period, cc->j, cc->k,
                           cc->aux[0], cc->aux[1], ent[e].score);
                }
                printf("\n");
            }
            alive = (alive + eta - 1) / eta;
        }

        if (cfg->verbose)
            printf("halving: %ld restarts (flat sweep: %ld), up to %d rungs\n", used, total, n_rungs);
        cfg->n_restarts = saved_restarts;
        free(ent); free(store); free(slot_owner);
    }

    if (!have_best) return 0.0;

    m->report(ctx, &best_cfg, &best_state, best_score, best_decrypted);
    return best_score;
}

// Assemble the invariant SolverCtx the engine and every model hook read from.
// hist_by_col is left NULL here; run_solver() points it at its own scratch buffer.
SolverCtx make_solver_ctx(ColossusConfig *cfg, SharedData *shared, char *cribtext,
    int cipher[], int cipher_len, int crib_indices[], int crib_positions[], int n_cribs) {

    SolverCtx ctx;
    ctx.cfg = cfg;
    ctx.shared = shared;
    ctx.cipher = cipher;
    ctx.cipher_len = cipher_len;
    ctx.crib_indices = crib_indices;
    ctx.crib_positions = crib_positions;
    ctx.n_cribs = n_cribs;
    ctx.cribtext = cribtext;
    ctx.ngram_data = shared->ngram_data;
    ctx.hist_by_col = NULL;
    ctx.model_scratch = NULL;
    ctx.result = NULL;
    return ctx;
}


// Tuned per-cipher-type search schedules. See SearchDefaults (colossus.h). Only types
// whose ideal schedule differs materially from the init_config globals appear here;
// every other type is absent and so keeps the global defaults bit-for-bit.
//
//   Playfair: the score is a MEAN log-probability (so the natural temperature lives on
//   a much smaller scale than the polyalphabetic/transposition reward score), and the
//   digraph landscape is riddled with local optima. The profile below (single-letter-
//   swap-dominated anneal at inittemp 0.08, several backtracking restarts) reliably
//   recovers ~600+ character ciphers; below that Playfair is genuinely near the limit
//   of a quadgram attack (see tests/test_playfair_solver.c).
//   Bifid: the same square-anneal landscape as Playfair, but several candidate periods
//   are each annealed (run_solver keeps the global best by n-gram score), so the per-
//   period budget is smaller than Playfair's single-config budget to keep the whole
//   solve in the same ballpark. Same small-scale temperature (mean log-probability).
//   Trifid: the same fractionation-anneal as Bifid but over a 27-cell 3x3x3 cube (a
//   larger permutation space than Bifid's 25-cell square), so it gets a larger per-
//   period budget; otherwise identical small-scale temperature and per-period scheme.
//   Hill: the state is a k x k decryption matrix (every entry 0..25) hill-climbed /
//   annealed with the same mean-log-probability fitness, so it shares the small-scale
//   temperature. The matrices are small (k=2 is only 26^4 keys) and greedy climbs
//   converge fast on a rugged landscape, so -- unlike the fractionation types -- the
//   lever is RESTARTS, not iterations: the profile is many short restarts (250x8000),
//   run once per swept block size (k = 2..5).
static const SearchDefaults g_search_defaults[] = {
    { .cipher_type = PLAYFAIR, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 400000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 30, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = BIFID, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = TRIFID, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 300000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 24, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Digrafid: two KEYED 27-symbol alphabets (keyword + ascending tail) annealed per swept
    // period -- a structured search over short keywords, not the free 54-cell permutation (see
    // digrafid_solver.c). The keyed-alphabet prior collapses the keyspace by orders of
    // magnitude, so RESTARTS are the lever (each samples / refines a keyword length, and short
    // ciphers need many basins tried), and the keyword moves are coarser than a cell swap so
    // they want a HIGHER temperature -- hence MANY restarts at a warm 0.30 (48x150000) rather
    // than a few cold long climbs. This recovers reliably from ~300 letters (vs the old free-
    // permutation square break's ~700-800 cliff -- the keyed-alphabet prior is the whole win),
    // tuned against test_digrafid_solver. The budget is per period, so a blind sweep multiplies it.
    { .cipher_type = DIGRAFID, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 48, .a_n_hill_climbs = 150000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 200, .s_n_hill_climbs = 150000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // CM Bifid: Bifid fractionation over TWO keyed 5x5 squares (50 cells, double Bifid's 25),
    // searched as a JOINT two-square anneal (no square-independent decoupling reward exists --
    // both squares are entangled in the n-gram fitness; see cm_bifid_solver.c), so it inherits
    // Two-Square's larger/rougher two-square landscape but, like Bifid, has the period SWEPT --
    // the budget is PER period, so a blind sweep multiplies it. The long per-restart climb is the
    // critical lever (more restarts with shorter climbs does WORSE near the cliff), hence
    // 8x400000 not many-short-restarts. Recovers reliably from ~480 letters at an ODD period
    // (~400 cliff); EVEN periods are a documented ciphertext-only DEGENERACY -- the rows-then-cols
    // re-pairing splits into pure-row / pure-col output pairs, leaving a transpose-like square
    // ambiguity no budget escapes (~noise floor), so the schedule is tuned/asserted on odd P.
    // Tuned against test_cm_bifid_solver.
    { .cipher_type = CM_BIFID, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 400000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Twin Bifid: a SINGLE keyed 5x5 square (Bifid's 25-cell state and move set) but scored
    // against BOTH decrypts at once -- the shared square doubles the n-gram signal per move, so
    // it needs a SMALLER per-config budget than a lone Bifid despite the short ACA lengths. The
    // budget is PER (p1,p2) period pair, and a fully-blind solve anneals the cross product of the
    // two messages' IoC top-K, so the per-pair budget is kept modest (4x120000). Same small-scale
    // mean-log-probability temperature as Bifid. A PSO profile is provided so -method pso is a
    // tuned scheme too. Tuned/asserted against test_twin_bifid_solver (recovery vs per-message
    // length; the twin advantage: recovers below the lone-Bifid length floor).
    { .cipher_type = TWIN_BIFID, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 120000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 16, .s_n_hill_climbs = 150000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Twin Trifid: the cube analogue -- a SINGLE keyed 3x3x3 cube (Trifid's 27-cell state and
    // move set) scored against both decrypts. Larger permutation space than Twin Bifid, so a
    // slightly larger per-pair budget (6x150000); otherwise identical scheme. Tuned/asserted
    // against test_twin_trifid_solver.
    // Twin Trifid: the 27-cell cube is a much rougher landscape than Twin Bifid's 25-cell
    // square (single-message Trifid needs ~500+ letters), so even with the shared cube's ~2x
    // joint signal the ACA lengths (100-150 each) sit near the search floor: it effectively
    // needs QUINTGRAMS (quadgrams do not carry enough signal at 270 combined letters -- see
    // test_twin_trifid_solver) and a much larger per-config budget (10x300000). The budget is
    // PER (p1,p2) pair, so a fully-blind sweep is expensive (documented) -- pin the periods
    // (-period/-period2) for a fast, reliable solve.
    { .cipher_type = TWIN_TRIFID, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 300000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = HILL, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 250, .a_n_hill_climbs = 8000,
      .a_init_temp = 0.10, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.25,
      .s_n_restarts = 250, .s_n_hill_climbs = 8000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Phillips (and its column / row-column variants): the same 5x5-square anneal as
    // Playfair (one config, the base grid is the only unknown), so it shares Playfair's
    // small-scale temperature and backtracking. But Phillips is MONOGRAPHIC (every letter
    // is independently substituted, period 40), so it carries more signal per character
    // than digraphic Playfair and recovers reliably from ~200 characters at a leaner
    // budget -- 4x250000 lands a 760-char solve at ~100% in ~16s (see
    // tests/test_phillips_solver.c). Same profile for all three variants.
    { .cipher_type = PHILLIPS, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 250000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 250000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = PHILLIPS_C, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 250000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 250000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = PHILLIPS_RC, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 250000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 250000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Two-Square / Four-Square: the same digraphic square-anneal as Playfair, but the state
    // is a PAIR of 5x5 squares (50 cells, double Playfair's 25), so the landscape is larger
    // and rougher and the budget is bigger (more restarts and longer climbs). One config
    // (no period to estimate). Same small-scale temperature (mean log-probability) and
    // backtracking. Both two-square arrangements share the profile; Four-Square's two
    // independent keyed squares make it the hardest of the three, so it gets the most.
    { .cipher_type = TWO_SQUARE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 600000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 30, .s_n_hill_climbs = 500000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = TWO_SQUARE_V, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 600000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 30, .s_n_hill_climbs = 500000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = FOUR_SQUARE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 700000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 40, .s_n_hill_climbs = 600000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Tri-Square: the same digraphic square-anneal, but the state is THREE independent 5x5
    // squares (75 cells, the largest square state of the family) with no square-independent
    // decoupling reward -- jointly annealed, one config (no period to estimate). Despite the
    // bigger state it recovers MORE easily than Four-Square: the polyphonic c0/c2 cipher
    // letters spread the full alphabet across every position, giving the n-gram gradient sharp
    // signal, so it is reliable from ~500 plaintext letters (~750 cipher) at a modest budget
    // (a 300-400 cliff). This carries headroom over the proven-sufficient 8x400000. Same
    // small-scale temperature (mean log-probability) and backtracking as the square family.
    { .cipher_type = TRI_SQUARE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 500000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 40, .s_n_hill_climbs = 400000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // ADFGX / ADFGVX: a COUPLED search -- a keyed Polybius square AND a keyed columnar
    // column order, jointly annealed (per swept column count K). The square anneal is
    // Bifid's; the column-order moves ride a structural IoC reward (independent of the
    // square) folded into score_adjust, which decouples the two halves. The landscape is
    // the hardest of the polygraphic family, so the budget is the largest. ADFGVX's
    // 36-cell square (vs ADFGX's 25) gets more. Same small-scale temperature (mean
    // log-probability) and backtracking as the other square types.
    { .cipher_type = ADFGX, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 600000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 40, .s_n_hill_climbs = 500000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = ADFGVX, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 800000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 50, .s_n_hill_climbs = 700000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Nihilist Substitution (and its no-carry / mod-100 variants): a COUPLED search -- a keyed
    // 5x5 square AND a periodic additive key, jointly annealed (one config per candidate
    // period). The square anneal is Bifid's; the additive-key moves ride a square-independent
    // "validity" reward (folded into score_adjust) that decouples the two halves, exactly like
    // ADFGVX's IoC term. Same small-scale temperature (mean log-probability) and backtracking
    // as the other square types; an 8x300000 budget per period (between Bifid and ADFGX -- the
    // additive adds a coupled lane but the square is only 25 cells). All three conventions
    // share the profile.
    { .cipher_type = NIHILIST_SUB, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 300000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 30, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = NIHILIST_SUB_NC, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 300000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 30, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = NIHILIST_SUB_M100, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 300000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 30, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Gromark / Periodic Gromark: a primer PRE-PASS (gromark_rank_primers) ranks the finite
    // primer space and emits one config per top-K primer; each config then anneals the keyed
    // 26-letter alphabet (a simple-substitution anneal -- easier than a Polybius square, so a
    // lean per-config budget suffices, and the pre-pass warm-starts the right primer's sigma).
    // Periodic also anneals the P group offsets jointly, so it gets a little more. Same
    // small-scale temperature (mean log-probability) as the other substitution types.
    { .cipher_type = GROMARK, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 3, .a_n_hill_climbs = 120000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 12, .s_n_hill_climbs = 120000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = GROMARK_PERIODIC, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 160000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 16, .s_n_hill_climbs = 160000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Nicodemus (+ Variant / Beaufort): a per-(P,H) COLUMN-ORDER anneal (the P shifts are
    // derived deterministically per order, so the climbed state is just a short permutation of
    // length P). One config per (period P, block height H), so a lean per-config budget of MANY
    // short restarts is repeated across the sweep -- the small permutation climbs converge fast
    // and the landscape is rugged, so restarts (independent draws) are the robustness lever, not
    // climbs (tuned in tests/test_nicodemus_solver.c). Same small-scale temperature (mean
    // log-probability) as the other -logprob substitution types.
    { .cipher_type = NICODEMUS, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 20000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 16, .s_n_hill_climbs = 20000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = NICODEMUS_VARIANT, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 20000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 16, .s_n_hill_climbs = 20000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = NICODEMUS_BEAUFORT, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 20000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 16, .s_n_hill_climbs = 20000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },

    // Bazeries: the climbed state is the key NUMBER's decimal digits (one config per digit
    // count D in 1..6), a tiny rugged < 10^6 keyspace, so RESTARTS are the robustness lever
    // (each restart reseeds a fresh random number; the square-quality monogram reward then
    // pulls the climb toward the right square). Many restarts x modest climbs, per D config.
    // Tuned in tests/test_bazeries_solver.c.
    { .cipher_type = BAZERIES, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 40, .a_n_hill_climbs = 20000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 40, .s_n_hill_climbs = 20000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },

    // Portax: the climbed state is the P per-column Porta shifts (0..12), a tiny per-period key
    // that the monogram-fit warm start gets mostly right on seed; the anneal/n-gram pass only
    // needs to correct a few columns. One config per swept period P, so MANY short restarts (the
    // robustness lever) x modest climbs. Same small-scale (mean log-probability) temperature as
    // the other Porta-family / -logprob types. Tuned in tests/test_portax_solver.c.
    { .cipher_type = PORTAX, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 20000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 12, .s_n_hill_climbs = 20000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },

    // Progressive Key (Vigenere / Variant / Beaufort base). The climbed state is the P per-column
    // base shifts (0..25); the per-column monogram-fit warm start gets most of them right on seed,
    // so the anneal only needs to correct a few columns. Many (P, prog) configs are enumerated
    // (period brute-forced x progression 0..25, since IoC fails through the drift), so each config
    // gets a LEAN budget: a few restarts x modest climbs. The reward-only quadgram table suffices
    // (Vigenere family), so the same small-scale temperature as the other -optimalcycle types.
    // Tuned in tests/test_progkey_solver.c.
    { .cipher_type = PROGKEY, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 3, .a_n_hill_climbs = 2500,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 3, .s_n_hill_climbs = 2500,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = PROGKEY_VAR, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 3, .a_n_hill_climbs = 2500,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 3, .s_n_hill_climbs = 2500,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = PROGKEY_BEAU, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 3, .a_n_hill_climbs = 2500,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 3, .s_n_hill_climbs = 2500,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },

    // Slidefair (periodic digraphic Vigenere / Variant / Beaufort). Like Portax, the climbed state
    // is the P per-column key letters (0..25) that the monogram-fit warm start gets mostly right on
    // seed; the anneal/n-gram pass only corrects a few columns -- recovery is so strong (100% from
    // ~50 letters in tests/test_slidefair_solver.c) that a LEAN budget suffices: a few short restarts
    // (the robustness lever) x modest climbs, one config per swept period P. Reward-only quadgram
    // table (Vigenere family, no -logprob), same small-scale temperature. Tuned in that test.
    { .cipher_type = SLIDEFAIR, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 10000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 8, .s_n_hill_climbs = 10000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = SLIDEFAIR_VAR, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 10000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 8, .s_n_hill_climbs = 10000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = SLIDEFAIR_BEAU, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 8, .a_n_hill_climbs = 10000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 8, .s_n_hill_climbs = 10000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },

    // Seriated Playfair: a single 5x5 keyed square (no per-column decoupling), so the
    // climbed state is the whole grid and each config is a FULL Playfair-scale grid anneal
    // -- but enumerated once per swept seriation period P, so the budget is per-P and the
    // blind sweep multiplies the cost (document it). Playfair's small-scale (mean log-
    // probability) temperature; effectively needs -logprob. Uses Playfair's proven
    // 6x400000 -- the 400000-climb cooling schedule is what reliably reaches the optimum
    // (300000 leaves it seed-sensitive). Tuned in tests/test_seriated_playfair_solver.c.
    { .cipher_type = SERIATED_PLAYFAIR, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 400000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },

    // Interrupted Key (periodic Vigenere / Variant / Beaufort keyword reset at break points). The
    // climbed state is just the P per-column key letters (0..25); a Gromark-style pre-pass derives
    // the monogram-best keyword per (period, interruptor) and keeps the top-K, so the seed is close
    // and only a few short restarts x modest climbs are needed to correct a column or two -- the
    // same lean profile as Progressive Key / Slidefair. One config per kept pre-pass candidate (CT
    // recovers on seed like a Vigenere; PT and the JOINT/breaks random modes need the anneal).
    // Reward-only quadgram table (Vigenere family, no -logprob), same small-scale temperature.
    // Tuned in tests/test_intkey_solver.c.
    { .cipher_type = INTERRUPTED_KEY, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 8000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 6, .s_n_hill_climbs = 8000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = INTERRUPTED_KEY_VAR, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 8000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 6, .s_n_hill_climbs = 8000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = INTERRUPTED_KEY_BEAU, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 8000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 6, .s_n_hill_climbs = 8000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Condi: a free-permutation sigma anneal per swept starter (26 configs). NOTE the plaintext-
    // feedback cascade makes the true sigma an ISOLATED NEEDLE (no basin: even the best single-swap
    // neighbour scores ~0.9 below the true key, the mean neighbour is near the random floor), so no
    // local-search budget cracks it blind -- this is a documented structural limitation, not a
    // tuning target (see tests/test_condi_solver.c). The budget is therefore kept MODEST (a bounded
    // honest attempt that terminates), not large.
    { .cipher_type = CONDI, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 60000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 6, .s_n_hill_climbs = 60000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Fractionated Morse: a single KEYED 26-letter alphabet (keyword + ascending tail) annealed
    // as a keyed-alphabet SEQUENCE (fracmorse_move_seq), not a free 26! permutation -- the same
    // structured search as Digrafid, so the coarse keyword moves want a WARM temperature and short
    // ACA ciphers want many basins tried: MANY warm restarts (24x200000, inittemp 0.30). There is
    // NO period (one config), so unlike Digrafid the budget is not multiplied by a sweep. The tiled
    // decode + Morse-validity reward make it effectively need -logprob. Tuned against
    // test_fracmorse_solver.
    { .cipher_type = FRAC_MORSE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 120000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 120, .s_n_hill_climbs = 120000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Compressocrat: the fractionation twin of Fractionated Morse -- the SAME keyed-alphabet
    // anneal over a 26-letter sigma (keyword prefix + ascending tail), no period (one config),
    // tiled length-changing decode + validity reward (so it effectively needs -logprob). Uses
    // the fracmorse profile: MANY warm restarts, inittemp 0.30. Tuned against
    // test_compressocrat_solver.
    { .cipher_type = COMPRESSOCRAT, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 120000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 120, .s_n_hill_climbs = 120000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Enigma: phase 1-2 (IoC rotor/ring pre-pass) and the greedy plugboard warm start do the
    // heavy lifting in the solver; the engine anneal is a short POLISH of the 26-entry
    // plugboard involution per candidate, escaping the odd greedy local optimum. Small
    // plugboard-swap deltas on the mean log-prob scale => a Playfair-like low temperature.
    // Tuned against test_enigma_solver.
    { .cipher_type = ENIGMA, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 2, .a_n_hill_climbs = 3000,
      .a_init_temp = 0.06, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.25,
      .s_n_restarts = 10, .s_n_hill_climbs = 3000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Chaocipher: the reliable attack is the DETERMINISTIC known-plaintext reconstruction in
    // the solver (not the engine). This profile drives ONLY the blind ciphertext-only anneal
    // over the two 26-letter starting alphabets -- a DOCUMENTED-LIMITATION needle (a single
    // starting-alphabet swap cascades the whole decrypt), so no schedule reliably solves it.
    // A moderate warm-restart swap climb on the mean log-prob scale, kept modest so a blind
    // attempt does not burn CPU on a needle. Tuned against test_chaocipher_solver.
    // Position-offset polyalphabetics (cipher-generator family). Many (scheme, P, offset) configs;
    // a straight scheme is mostly solved by the offset-aware per-column derivation at seed and a
    // keyed scheme anneals only its alphabets (shifts re-derived per move), so each config gets a
    // lean budget at the -optimalcycle temperature scale. Tuned in tests/test_posoffset_solver.c.
    // Running key + columnar transposition (known key): a column-order permutation anneal per
    // (family, K, order) config -- small K, sharp n-gram (a wrong order garbles every letter).
    // Tuned in tests/test_rktrans_solver.c.
    // Keyless transpositions: deterministic exhaustive SWEEP (key_len 0), one evaluation per config.
    // Move-to-front/back: solved as a Patristocrat on the straight-alphabet decode, so it carries
    // the Patristocrat profile (see the PATRISTOCRAT entry).
    // Dynamic substitution: blind anneal over (keyed table, confusion letters) per period. Smooth
    // landscape (errors stay local): long chains beat restarts (10x60000 ~97% @200 vs 30x20000
    // ~94-97%). Tuned in tests/test_dynsub_solver.c.
    // Stepkey: SWEEP cells for the tiny-key variants (key_len 0) + lean anneals for beat (coordinate
    // ascent), progressive step (~700 block x step configs) and parity. Tuned in tests/test_stepkey_solver.c.
    // Chaocipher variants: blind anneal over the starting alphabets (a needle, like type 96) -- the
    // Chaocipher profile; the reliable mode is the constructive KPA (no engine budget).
    // Wheel (single rotor / Kryha): a free-permutation anneal -- the Aristocrat profile.
    // Rotor machines: the M-209 pins + lugs anneal (known-plaintext kick matching). Typex search and
    // known-key decrypts use no engine budget.
    { .cipher_type = HANDCODE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 10, .a_n_hill_climbs = 60000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 10, .s_n_hill_climbs = 60000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = K4LIKE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 20000,
      .a_init_temp = 0.10, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 6, .s_n_hill_climbs = 20000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = ROTORMACHINE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 20, .a_n_hill_climbs = 100000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 20, .s_n_hill_climbs = 100000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = WHEEL, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 60, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = CHAOVARIANT, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 20, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 120, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = STEPKEY, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 6, .a_n_hill_climbs = 8000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 6, .s_n_hill_climbs = 8000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = DYNSUB, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 10, .a_n_hill_climbs = 60000,
      .a_init_temp = 0.10, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 10, .s_n_hill_climbs = 20000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = MTF, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 60, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = TRANSKEYLESS, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 1, .a_n_hill_climbs = 1,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.0,
      .s_n_restarts = 1, .s_n_hill_climbs = 1,
      .s_slip_probability = 0.0, .s_backtracking_probability = 0.0 },
    { .cipher_type = RKTRANS, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 3000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 4, .s_n_hill_climbs = 3000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = POSOFFSET, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 10, .a_n_hill_climbs = 1000,
      .a_init_temp = 0.08, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 10, .s_n_hill_climbs = 1000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = CHAOCIPHER, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 20, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 120, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Baconian: the searched key is the 26-letter a/b CLASSIFIER (a small binary labelling on
    // short cover text). Canonical rules are single SWEEP cells (no climb); the ONE free-climb
    // config per grouping mode flips one label per move over a needle-ish landscape (a flip re-
    // parses every group holding that letter), guided by the biliteral-validity reward -- so
    // MANY warm restarts with moderate climbs (the decodes are tiny, <=125 letters). The tiled
    // decode + validity reward make it effectively need -logprob. Tuned against
    // test_baconian_solver.
    { .cipher_type = BACONIAN, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 24, .a_n_hill_climbs = 60000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 120, .s_n_hill_climbs = 60000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Straddling Checkerboard: the per-config SA MINI-SOLVE pre-pass (in the solver) does the
    // heavy lifting and warm-starts each kept indicator-pair config near the solution, so the
    // engine anneal is a short warm polish (a few restarts). inittemp 0.30 like the other
    // keyed digit/alphabet types; global-best tracking preserves the warm map through it.
    { .cipher_type = STRADDLING_CHECKERBOARD, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 4, .a_n_hill_climbs = 20000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 30, .s_n_hill_climbs = 40000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Ragbaby: a single keyed-alphabet anneal (24-letter KA; keyword prefix + ordered tail, the
    // ragbaby_move_seq twin of fracmorse). The per-letter shift is KNOWN, so the KA is heavily
    // constrained -- the coarse keyword moves want a warm temperature and RESTARTS are the lever
    // (no period, a single config). Same profile as Fractionated Morse; tuned vs the solver test.
    { .cipher_type = RAGBABY, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 120000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 120, .s_n_hill_climbs = 120000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Monome-Dinome: the Straddling Checkerboard's letter-only cousin. The solver PRE-FILTERS
    // the 45 indicator pairs by structural token validity and keeps only the fully-valid set
    // (1-6 configs, always incl. the true pair), so the engine anneals very few configs -- and
    // can therefore afford a bigger per-config budget. Near the ~120-letter floor a single
    // long climb occasionally lands in a near-miss basin, so RESTARTS are the lever (20x30000):
    // more basins tried removes the seed-dependent dips to ~80-85%, landing a stable ~98%. The
    // free code->letter substitution over a mis-segmented stream games a quadgram score, so
    // Monome-Dinome effectively NEEDS -logprob with QUINTGRAMS; recovery is reliable from ~120
    // letters (the ACA 60-100 low end is below the blind floor). Tuned against
    // test_monome_dinome_solver.
    { .cipher_type = MONOME_DINOME, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 20, .a_n_hill_climbs = 30000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 60, .s_n_hill_climbs = 40000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Tridigital: anneal a 26-letter -> 9-group partition, scored by an inner beam-Viterbi decode
    // (each eval decodes the whole stream, so climbs are pricier than the other digit types -> a
    // smaller climb budget, but restart-heavy). Each of the kept separator configs is mini-solve
    // warm-started, so the engine only polishes. Best with -logprob + quintgrams + a -dictionary
    // (the dense polyphonic decode games raw n-gram; coverage selection needs the dictionary).
    { .cipher_type = TRIDIGITAL, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 8000,
      .a_init_temp = 0.30, .a_min_temp = 0.001, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 40, .s_n_hill_climbs = 12000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Aristocrat / Patristocrat: a simple 26-letter monoalphabetic substitution, climbed as a free
    // 26-permutation by n-gram score with the homophonic-style INCREMENTAL fast path (each swap is
    // scored as a delta over the touched windows), so iterations are very cheap and the budget can
    // be large. A frequency rank-match warm start puts most cells right; the anneal corrects the
    // rest. Aristocrats are short (~80-150 letters) so RESTARTS + a warm temperature are the levers.
    // Best with -logprob (a free 26-sub is weaker signal than Ragbaby's known-shift alphabet). Both
    // variants share the schedule (identical search; only the report differs). Tuned vs the solver test.
    { .cipher_type = ARISTOCRAT, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 60, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    { .cipher_type = PATRISTOCRAT, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 60, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Checkerboard: once the per-axis label grouping is fixed, the search is a free 25-code -> 25-
    // letter bijection over the merged codes -- an ARISTOCRAT over 25 symbols -- so it shares the
    // aristocrat profile (warm freq-rank seed + the homophonic incremental fast path; every move is
    // a two-code swap, aristocrat granularity, NOT digrafid's coarse keyword move -> temp 0.15, not
    // 0.30). Restarts are the lever: the simple case is short (60-90 ACA letters) and the complex
    // case is strongly bimodal (finds the pairing basin or lands in garbage). Best with -logprob.
    { .cipher_type = CHECKERBOARD, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 12, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 60, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Grandpre: decoding is code -> letter, so the search is a HOMOPHONIC map over <= N^2
    // numeric codes -> 26 letters (single-symbol reassignment moves on the incremental fast
    // path). Shares the homophonic/aristocrat annealed-square profile; restarts are the lever
    // (undersampled ~64-code map over the ACA range is bimodal). Best with -logprob.
    { .cipher_type = GRANDPRE, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 16, .a_n_hill_climbs = 200000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 60, .s_n_hill_climbs = 200000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
    // Syllabary: a 100-token composite-map substitution with a length-changing (tiled) decode.
    // Two-code swap moves on the generic path; more restarts (the 100-token bijection over ~150
    // codes is severely undersampled and strongly bimodal). Same aristocrat temp scale. -logprob.
    { .cipher_type = SYLLABARY, .default_shape = SHAPE_ANNEAL,
      .a_n_restarts = 24, .a_n_hill_climbs = 300000,
      .a_init_temp = 0.15, .a_min_temp = 0.0005, .a_cooling_rate = 0.0,
      .a_backtracking_probability = 0.30,
      .s_n_restarts = 80, .s_n_hill_climbs = 300000,
      .s_slip_probability = 0.0005, .s_backtracking_probability = 0.20 },
};

bool apply_cipher_defaults(ColossusConfig *cfg, bool announce) {
    const SearchDefaults *d = NULL;
    for (size_t i = 0; i < sizeof(g_search_defaults) / sizeof(g_search_defaults[0]); i++)
        if (g_search_defaults[i].cipher_type == cfg->cipher_type) { d = &g_search_defaults[i]; break; }
    if (d == NULL) return false;

    // Effective shape: an explicit -method wins, else the type's own default shape.
    SearchShape shape = d->default_shape;
    if (cfg->method == METHOD_SHOTGUN) shape = SHAPE_SHOTGUN;
    else if (cfg->method == METHOD_ANNEAL) shape = SHAPE_ANNEAL;
    else if (cfg->method == METHOD_PT) shape = SHAPE_ANNEAL;   // PT ladder = anneal temps
    else if (cfg->method == METHOD_PSO) shape = SHAPE_PSO;

    if (shape == SHAPE_PSO) {
        // PSO reuses n_restarts (swarm relaunches) / n_hill_climbs (iterations) plus
        // its own swarm knobs. p_n_particles == 0 => this type has no tuned PSO
        // profile, so keep the init_config globals (mirrors a type with no entry).
        if (d->p_n_particles > 0) {
            cfg->n_restarts = d->p_n_restarts;
            cfg->n_hill_climbs = d->p_n_hill_climbs;
            cfg->n_particles = d->p_n_particles;
            cfg->inertia = d->p_inertia;
            cfg->cognitive = d->p_cognitive;
            cfg->social = d->p_social;
            cfg->refine_steps = d->p_refine_steps;
            if (announce)
                printf("-type defaults: pso schedule %dx%d swarm %d (inertia %.2f, cog %.2f, soc %.2f, refine %d)\n",
                    d->p_n_restarts, d->p_n_hill_climbs, d->p_n_particles,
                    d->p_inertia, d->p_cognitive, d->p_social, d->p_refine_steps);
        } else if (announce) {
            printf("-type defaults: pso (global schedule %dx%d swarm %d)\n",
                cfg->n_restarts, cfg->n_hill_climbs, cfg->n_particles);
        }
    } else if (shape == SHAPE_SHOTGUN) {
        cfg->n_restarts = d->s_n_restarts;
        cfg->n_hill_climbs = d->s_n_hill_climbs;
        cfg->slip_probability = d->s_slip_probability;
        cfg->backtracking_probability = d->s_backtracking_probability;
        if (announce)
            printf("-type defaults: shotgun schedule %dx%d (slipprob %.4f, backtrack %.2f)\n",
                d->s_n_restarts, d->s_n_hill_climbs, d->s_slip_probability,
                d->s_backtracking_probability);
    } else {
        cfg->n_restarts = d->a_n_restarts;
        cfg->n_hill_climbs = d->a_n_hill_climbs;
        cfg->init_temp = d->a_init_temp;
        cfg->min_temp = d->a_min_temp;
        cfg->cooling_rate = d->a_cooling_rate;
        cfg->backtracking_probability = d->a_backtracking_probability;
        if (announce)
            printf("-type defaults: anneal schedule %dx%d (inittemp %.3f, backtrack %.2f)\n",
                d->a_n_restarts, d->a_n_hill_climbs, d->a_init_temp,
                d->a_backtracking_probability);
    }
    return true;
}



