#include "stepkey_solver.h"
#include "stepkey.h"
#include "keyed_alpha.h"
#include "engine.h"
#include "scoring.h"
#include <pthread.h>

// =====================================================================
//  Position- / text-keyed shift ciphers (TYPE stepkey) -- see stepkey.h
// =====================================================================
//
// One CipherModel; each config is typed by its variant (cc->period) so the tiny-parameter
// variants are SWEEP cells (key_len 0) and the keyed ones are climbed:
//
//  * progcaesar / fibshift / wordcaesar / delta / neighbour: DETERMINISTIC EXHAUSTIVE over their
//    few hundred parameter values (one decrypt + n-gram per cell).
//  * beat (two-gear additive key g1[n mod p1] + g2[n mod p2]): configs over (p1, p2); for a fixed
//    g2 every g1 column is a Caesar sample (and vice versa), so the per-column monogram derivation
//    runs as COORDINATE ASCENT -- seed by alternating derivations, and every move changes one gear
//    entry and re-derives the OTHER gear. (g1 + t, g2 - t) is the same key.
//  * progstep (keyed alphabet + block-wise drift): configs over (block, step) (-period / -progression
//    pin them); the keyed alphabet is annealed and the start shift re-derived by monograms (26-way)
//    after every move.
//  * parity (two keyed tables chosen by the Thue-Morse parity of the position): a joint anneal of
//    both tables (the "joint multi-square" pattern) -- two monoalphabetic substitutions over the two
//    position classes.
//  * noise (a 31-bit mulberry32 seed): EXHAUSTIVE over all 2^31 seeds, threaded (-nthreads); each
//    seed scores the first letters' decrypt by monograms (or, with a crib, must reproduce the crib
//    exactly -- the keystream is additive), the top seeds are fully decrypted and n-gram ranked.
//    Run only on request (-stepvariant noise): ~2^31 PRNG streams. progstep also runs only on
//    request (-stepvariant progstep; pin -period block / -progression step to shrink it).

#define SK_DEFAULT_TOPK  64

typedef struct {
    int n;
    int *letters;
    int wl[MAX_CIPHER_LENGTH / 2 + 1], nw;
    bool have_words;
    int variant;                      // -1 = all (except noise)
    int kmin, kmax;
    int block_lo, block_hi, step_pin; bool step_pinned;
} SkScratch;

static const int BEAT_P1[] = { 17, 19, 23 };
static const int BEAT_P2[] = { 29, 31, 37, 41, 43, 47 };

static int pushc(SolverConfig *out, int c, int cap, int v, int a, int b, int d, int e) {
    if (c >= cap) return c;
    out[c].period = v; out[c].j = a; out[c].k = b; out[c].aux[0] = d; out[c].aux[1] = e;
    return c + 1;
}
// The default sweep ("all") runs the exhaustive variants + parity; beat (18 gear-period configs,
// length-limited), progstep (~700 anneal configs) and noise (2^31 seeds) run only when pinned.
static bool want(const SkScratch *a, int v) {
    return a->variant < 0 ? (v != SK_NOISE && v != SK_PROGSTEP && v != SK_BEAT) : a->variant == v;
}

static int sk_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    const SkScratch *a = (const SkScratch *) ctx->model_scratch;
    int c = 0;
    if (want(a, SK_PROGCAESAR)) for (int s = 0; s < 26; s++) for (int st = 0; st < 26; st++) c = pushc(out, c, cap, SK_PROGCAESAR, s, st, 0, 0);
    if (want(a, SK_FIBSHIFT))   for (int x = 0; x < 26; x++) for (int y = 0; y < 26; y++) c = pushc(out, c, cap, SK_FIBSHIFT, x, y, 0, 0);
    if (want(a, SK_DELTA))      for (int s = 0; s < 26; s++) c = pushc(out, c, cap, SK_DELTA, s, 0, 0, 0);
    if (want(a, SK_NEIGHBOUR))  for (int r = 1; r <= 40; r++) c = pushc(out, c, cap, SK_NEIGHBOUR, r, 0, 0, 0);
    if (a->have_words && want(a, SK_WORDCAESAR))
        for (int f = 0; f < 26; f++) for (int alt = 0; alt < 2; alt++) c = pushc(out, c, cap, SK_WORDCAESAR, f, alt, 0, 0);
    if (want(a, SK_BEAT))
        for (size_t i = 0; i < sizeof BEAT_P1 / sizeof BEAT_P1[0]; i++)
            for (size_t j = 0; j < sizeof BEAT_P2 / sizeof BEAT_P2[0]; j++)
                c = pushc(out, c, cap, SK_BEAT, BEAT_P1[i], BEAT_P2[j], 0, 0);
    if (want(a, SK_PROGSTEP))
        for (int b = a->block_lo; b <= a->block_hi; b++)
            for (int st = -12; st <= 12; st++) {
                if (st == 0 || (a->step_pinned && st != a->step_pin)) continue;
                c = pushc(out, c, cap, SK_PROGSTEP, b, st, 0, 0);
            }
    if (want(a, SK_PARITY)) c = pushc(out, c, cap, SK_PARITY, 0, 0, 0, 0);
    return c;
}

static int sk_key_len(const SolverCtx *ctx, const SolverConfig *cc) {
    (void) ctx;
    int v = cc->period;
    return (v == SK_BEAT || v == SK_PROGSTEP || v == SK_PARITY) ? 1 : 0;
}

// --- beat: coordinate-ascent gear derivation ---------------------------------------
static void beat_derive(const int *c, int n, int *gA, int pA, const int *gB, int pB, bool a_is_first) {
    for (int j = 0; j < pA; j++) {
        double best = -1e300; int bs = 0;
        for (int s = 0; s < 26; s++) {
            double sc = 0.0;
            for (int i = j; i < n; i += pA) {
                int other = gB[i % pB];
                sc += g_monograms[((c[i] - s - other) % 26 + 52) % 26];
            }
            if (sc > best) { best = sc; bs = s; }
        }
        gA[j] = bs;
    }
    (void) a_is_first;
}

// --- progstep: best start shift for an alphabet ---------------------------------------
// The start shift for an alphabet: histogram q_i = inv[c_i] - step*floor(i/block) once, then score
// each start against the monograms -- O(n + 26*26) per call instead of 26*n.
static int progstep_best_start(const int *c, int n, const int sub[26], int block, int step) {
    int inv[26], h[26] = {0};
    for (int x = 0; x < 26; x++) inv[sub[x]] = x;
    for (int i = 0; i < n; i++) h[((inv[c[i]] - step * (i / block)) % 26 + 26 * 64) % 26]++;
    double best = -1e300; int bs = 0;
    for (int s = 0; s < 26; s++) {
        double sc = 0.0;
        for (int q = 0; q < 26; q++) if (h[q]) sc += h[q] * g_monograms[(q - s + 26) % 26];
        if (sc > best) { best = sc; bs = s; }
    }
    return bs;
}

static void sk_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    const SkScratch *a = (const SkScratch *) ctx->model_scratch;
    int v = cc->period;
    st->key_len = 0;
    if (v == SK_BEAT) {
        int p1 = cc->j, p2 = cc->k, *g1 = st->cycleword, *g2 = st->cycleword + p1;
        for (int j = 0; j < p2; j++) g2[j] = rand_int(0, 26);
        for (int it = 0; it < 4; it++) {
            beat_derive(a->letters, a->n, g1, p1, g2, p2, true);
            beat_derive(a->letters, a->n, g2, p2, g1, p1, false);
        }
    } else if (v == SK_PROGSTEP) {
        st->aux[1] = a->kmin + rand_int(0, a->kmax - a->kmin + 1);
        ka_random(st->pt_keyword, 26, st->aux[1]);
        st->aux[2] = progstep_best_start(a->letters, a->n, st->pt_keyword, cc->j, cc->k);
    } else if (v == SK_PARITY) {
        st->aux[1] = a->kmin + rand_int(0, a->kmax - a->kmin + 1);
        st->aux[2] = a->kmin + rand_int(0, a->kmax - a->kmin + 1);
        ka_random(st->pt_keyword, 26, st->aux[1]);
        ka_random(st->ct_keyword, 26, st->aux[2]);
    }
}

static void sk_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) fp;
    const SkScratch *a = (const SkScratch *) ctx->model_scratch;
    int v = cc->period;
    if (v == SK_BEAT) {
        int p1 = cc->j, p2 = cc->k, *g1 = st->cycleword, *g2 = st->cycleword + p1;
        if (frand() < 0.5) { g1[rand_int(0, p1)] = rand_int(0, 26); beat_derive(a->letters, a->n, g2, p2, g1, p1, false); }
        else               { g2[rand_int(0, p2)] = rand_int(0, 26); beat_derive(a->letters, a->n, g1, p1, g2, p2, true); }
    } else if (v == SK_PROGSTEP) {
        ka_perturb(st->pt_keyword, 26, &st->aux[1], a->kmin, a->kmax);
        st->aux[2] = progstep_best_start(a->letters, a->n, st->pt_keyword, cc->j, cc->k);
    } else if (v == SK_PARITY) {
        if (frand() < 0.5) ka_perturb(st->pt_keyword, 26, &st->aux[1], a->kmin, a->kmax);
        else               ka_perturb(st->ct_keyword, 26, &st->aux[2], a->kmin, a->kmax);
    }
}

static void sk_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    if (cc->period == SK_BEAT) for (int i = 0; i < cc->j + cc->k; i++) dst->cycleword[i] = src->cycleword[i];
    memcpy(dst->pt_keyword, src->pt_keyword, sizeof src->pt_keyword);
    memcpy(dst->ct_keyword, src->ct_keyword, sizeof src->ct_keyword);
    for (int i = 0; i < 4; i++) dst->aux[i] = src->aux[i];
    dst->key_len = 0;
}

static void sk_make_key(const SkScratch *a, const SolverConfig *cc, const SolverState *st, SkKey *k) {
    memset(k, 0, sizeof *k);
    k->p[0] = cc->j; k->p[1] = cc->k;
    k->wl = a->wl; k->nw = a->nw;
    if (cc->period == SK_BEAT) { k->g1 = st->cycleword; k->p1 = cc->j; k->g2 = st->cycleword + cc->j; k->p2 = cc->k; }
    if (cc->period == SK_PROGSTEP) { k->sub = st->pt_keyword; k->p[0] = cc->j; k->p[1] = cc->k; k->p[2] = st->aux[2]; }
    if (cc->period == SK_PARITY) { k->tabA = st->pt_keyword; k->tabB = st->ct_keyword; }
}

static void sk_decrypt_hook(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st,
                            int *out, double *score_adjust) {
    const SkScratch *a = (const SkScratch *) ctx->model_scratch;
    SkKey k; sk_make_key(a, cc, st, &k);
    sk_decrypt(cc->period, &k, a->letters, a->n, out);
    *score_adjust = 0.0;
}

static void sk_key_string(const SolverConfig *cc, const SolverState *st, char *buf) {
    int v = cc->period, w = 0;
    switch (v) {
    case SK_PROGCAESAR: sprintf(buf, "start=%d step=%d", cc->j, cc->k); break;
    case SK_FIBSHIFT:   sprintf(buf, "seed=%d,%d", cc->j, cc->k); break;
    case SK_WORDCAESAR: sprintf(buf, "first=%d alternate=%s", cc->j, cc->k ? "yes" : "no"); break;
    case SK_DELTA:      sprintf(buf, "seed=%d", cc->j); break;
    case SK_NEIGHBOUR:  sprintf(buf, "rounds=%d", cc->j); break;
    case SK_BEAT:
        w = sprintf(buf, "gear1=");
        for (int i = 0; i < cc->j; i++) w += sprintf(buf + w, "%s%d", i ? "." : "", st->cycleword[i]);
        w += sprintf(buf + w, " gear2=");
        for (int i = 0; i < cc->k; i++) w += sprintf(buf + w, "%s%d", i ? "." : "", st->cycleword[cc->j + i]);
        break;
    case SK_PROGSTEP: {
        char kw[27]; ka_keyword_string(st->pt_keyword, st->aux[1], kw);
        sprintf(buf, "keyword=%s block=%d step=%d start=%d", kw, cc->j, cc->k, st->aux[2]);
        break;
    }
    case SK_PARITY: {
        char ka[27], kb[27];
        ka_keyword_string(st->pt_keyword, st->aux[1], ka); ka_keyword_string(st->ct_keyword, st->aux[2], kb);
        sprintf(buf, "keywordA=%s keywordB=%s", ka, kb);
        break;
    }
    default: buf[0] = '\0';
    }
}

static void sk_print_result(const SolverCtx *ctx, const SkScratch *a, double score, const int *pt,
                            const char *vname, const char *keystr) {
    ColossusConfig *cfg = ctx->cfg;
    int n = a->n;
    static char out[2 * MAX_CIPHER_LENGTH + 2];
    int w = 0;
    if (!strcmp(vname, "wordcaesar")) {
        int base = 0;
        for (int i = 0; i < a->nw; i++) {
            if (i) out[w++] = ' ';
            for (int j = 0; j < a->wl[i]; j++) out[w++] = (char) index_to_char(pt[base + j]);
            base += a->wl[i];
        }
    } else for (int i = 0; i < n; i++) out[w++] = (char) index_to_char(pt[i]);
    out[w] = '\0';
    int n_words = 0;
    if (cfg->dictionary_present && ctx->shared->dict != NULL)
        n_words = find_dictionary_words(out, ctx->shared->dict, ctx->shared->n_dict_words, ctx->shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | variant=%s | %s\n", score, n_words, vname, keystr);
    print_text(a->letters, n);
    printf("\n%s\n", out);
    print_solution_check((int *) pt, n);
    print_spaces_line(g_spaces_table, (int *) pt, n);
    printf("%s\n", ctx->cribtext);
    if (ctx->result) {
        ctx->result->solved = true;
        ctx->result->cipher_type = cfg->cipher_type;
        ctx->result->score = score;
        ctx->result->n_words = n_words;
        vec_copy((int *) pt, ctx->result->decrypted, n);
        ctx->result->decrypted_len = n;
    }
    if (cfg->dictionary_present)
        printf(">>> %.2f, %d, %d, variant=%s, %s, ", score, n_words, cfg->cipher_type, vname, keystr);
    else
        printf(">>> %.2f, %d, variant=%s, %s, ", score, cfg->cipher_type, vname, keystr);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text(a->letters, n);
    printf(", %s\n", out);
}

static void sk_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                      double score, int *decrypted) {
    const SkScratch *a = (const SkScratch *) ctx->model_scratch;
    static char keystr[4096];
    sk_key_string(cc, st, keystr);
    sk_print_result(ctx, a, score, decrypted, sk_variant_name(cc->period), keystr);
}

static const CipherModel STEPKEY_MODEL = {
    .name = "stepkey", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = sk_enumerate, .key_len = sk_key_len,
    .seed = sk_seed, .perturb = sk_perturb, .copy_state = sk_copy,
    .decrypt = sk_decrypt_hook, .report = sk_report,
};

// =====================================================================
//  Seeded-noise exhaustive scan (2^31 mulberry32 seeds, threaded)
// =====================================================================

#define NOISE_PREFIX 32   // monogram prefilter length (12 let random seeds win among millions)
#define NOISE_KEEP   512

typedef struct {
    const int *c; int n;
    uint32_t lo, hi;                  // seeds [lo, hi)
    const int *crib_k; int crib_m;    // known keystream letters at positions 0..crib_m-1 (crib prefix)
    int m;                            // letters scored when no crib
    uint32_t keep_seed[NOISE_KEEP]; double keep_sc[NOISE_KEEP]; int nkeep;
} NoiseJob;

static void noise_keep(NoiseJob *j, uint32_t seed, double sc) {
    if (j->nkeep < NOISE_KEEP) { j->keep_seed[j->nkeep] = seed; j->keep_sc[j->nkeep] = sc; j->nkeep++; return; }
    int worst = 0;
    for (int i = 1; i < NOISE_KEEP; i++) if (j->keep_sc[i] < j->keep_sc[worst]) worst = i;
    if (sc > j->keep_sc[worst]) { j->keep_seed[worst] = seed; j->keep_sc[worst] = sc; }
}

static void *noise_worker(void *arg) {
    NoiseJob *j = (NoiseJob *) arg;
    // (the keep list is a linear-scan top-K; the floor test keeps the common case one compare)
    double floor_sc = -1e300;
    for (uint32_t seed = j->lo; seed < j->hi; seed++) {
        uint32_t s = seed;
        if (j->crib_m > 0) {
            int t = 0;
            while (t < j->crib_m && sk_mul26(sk_mulberry32(&s)) == j->crib_k[t]) t++;
            if (t == j->crib_m) noise_keep(j, seed, (double) t);
            continue;
        }
        double sc = 0.0;
        for (int t = 0; t < j->m; t++) {
            int k = sk_mul26(sk_mulberry32(&s));
            sc += g_monograms[((j->c[t] - k) % 26 + 26) % 26];
        }
        if (sc > floor_sc || j->nkeep < NOISE_KEEP) {
            noise_keep(j, seed, sc);
            if (j->nkeep == NOISE_KEEP) {
                floor_sc = j->keep_sc[0];
                for (int i = 1; i < NOISE_KEEP; i++) if (j->keep_sc[i] < floor_sc) floor_sc = j->keep_sc[i];
            }
        }
    }
    return NULL;
}

static void solve_noise(const SolverCtx *ctx, SkScratch *a, const int *crib_pt, int crib_m) {
    ColossusConfig *cfg = ctx->cfg;
    int T = cfg->n_threads > 1 ? cfg->n_threads : 1;
    if (T > 64) T = 64;
    static NoiseJob jobs[64];
    static int crib_k[MAX_CIPHER_LENGTH];
    for (int t = 0; t < crib_m; t++) crib_k[t] = ((a->letters[t] - crib_pt[t]) % 26 + 26) % 26;
    uint32_t lo = cfg->sk_noise_lo, hi = cfg->sk_noise_hi;        // [lo, hi]
    uint64_t span = (uint64_t) hi - lo + 1;
    pthread_t th[64];
    for (int t = 0; t < T; t++) {
        memset(&jobs[t], 0, sizeof jobs[t]);
        jobs[t].c = a->letters; jobs[t].n = a->n;
        jobs[t].lo = (uint32_t) (lo + span * t / T);
        jobs[t].hi = (uint32_t) (lo + span * (t + 1) / T);
        jobs[t].crib_k = crib_k; jobs[t].crib_m = crib_m > 24 ? 24 : crib_m;
        jobs[t].m = a->n < NOISE_PREFIX ? a->n : NOISE_PREFIX;
        pthread_create(&th[t], NULL, noise_worker, &jobs[t]);
    }
    for (int t = 0; t < T; t++) pthread_join(th[t], NULL);
    // Full decrypt + n-gram of every kept seed.
    static int pt[MAX_CIPHER_LENGTH], best_pt[MAX_CIPHER_LENGTH];
    double best = -1e300; uint32_t best_seed = 0; int kept = 0;
    for (int t = 0; t < T; t++) for (int i = 0; i < jobs[t].nkeep; i++) {
        SkKey k; memset(&k, 0, sizeof k); k.seed = jobs[t].keep_seed[i];
        sk_decrypt(SK_NOISE, &k, a->letters, a->n, pt);
        double sc = ngram_score(pt, a->n, ctx->ngram_data, cfg->ngram_size);
        kept++;
        if (sc > best) { best = sc; best_seed = k.seed; memcpy(best_pt, pt, sizeof(int) * (size_t) a->n); }
    }
    printf("\nstepkey noise: scanned seeds %u..%u on %d thread(s)%s, %d candidate(s) kept\n",
        lo, hi, T, crib_m > 0 ? " (crib-filtered)" : "", kept);
    if (kept == 0) { printf("stepkey noise: no seed reproduces the crib.\n"); return; }
    char keystr[64]; sprintf(keystr, "seed=%u", best_seed);
    sk_print_result(ctx, a, best, best_pt, "noise", keystr);
}

// =====================================================================
//  Entry point
// =====================================================================

void solve_stepkey(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    if (g_alpha != ALPHABET_SIZE) { printf("\n\nERROR: stepkey needs the 26-letter alphabet.\n\n"); return; }
    static SkScratch a;
    static int letters[MAX_CIPHER_LENGTH];
    memset(&a, 0, sizeof a);
    a.letters = letters;
    a.variant = cfg->sk_variant;
    int run = 0;
    for (int i = 0; i < cipher_len; i++) {
        if (cipher_indices[i] >= 0 && cipher_indices[i] < 26) { letters[a.n++] = cipher_indices[i]; run++; }
        else { if (run) a.wl[a.nw++] = run; run = 0; a.have_words = true; }
    }
    if (run) a.wl[a.nw++] = run;
    if (a.nw < 2) a.have_words = false;
    if (a.n < 4) { printf("\n\nERROR: ciphertext too short for stepkey.\n\n"); return; }
    a.kmin = cfg->min_keyword_len > 0 ? cfg->min_keyword_len : 1;
    a.kmax = cfg->plaintext_max_keyword_len > a.kmin ? cfg->plaintext_max_keyword_len : a.kmin;
    if (a.kmax > 26) a.kmax = 26;
    if (cfg->period_present) a.block_lo = a.block_hi = cfg->period;
    else { a.block_lo = 2; a.block_hi = 30; }
    if (cfg->progression_present) { a.step_pinned = true; a.step_pin = cfg->progression; }

    // Cribs are in letter coordinates (spaces excluded) -- the plaintext positions.
    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str,
        letters, a.n, crib_indices, crib_positions, n_cribs);
    ctx.model_scratch = &a;
    ctx.result = result;

    if (a.variant == SK_NOISE) {
        static int crib_pt[MAX_CIPHER_LENGTH];
        int m = 0;
        if (n_cribs > 0) {
            static int pos_pt[MAX_CIPHER_LENGTH];
            for (int i = 0; i < a.n; i++) pos_pt[i] = -1;
            for (int i = 0; i < n_cribs; i++) if (crib_positions[i] >= 0 && crib_positions[i] < a.n) pos_pt[crib_positions[i]] = crib_indices[i];
            while (m < a.n && pos_pt[m] >= 0) { crib_pt[m] = pos_pt[m]; m++; }
        }
        solve_noise(&ctx, &a, crib_pt, m);
        return;
    }
    if (cfg->verbose)
        printf("\nstepkey: %d letters%s, variant %s\n", a.n, a.have_words ? " (word spaces present)" : "",
            a.variant < 0 ? "all (except noise)" : sk_variant_name(a.variant));
    run_solver(&STEPKEY_MODEL, &ctx);
}
