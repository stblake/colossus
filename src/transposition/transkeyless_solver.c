#include "transkeyless_solver.h"
#include "keyless_trans.h"
#include "engine.h"
#include "scoring.h"

// =====================================================================
//  Keyless / small-parameter transpositions (TYPE transkeyless)
// =====================================================================
//
// The cipher generator's keyless or tiny-key transpositions (keyless_trans.h): skip ("count off
// every n-th letter", with restart), reversed text, adjacent pair swap, faro shuffles, Josephus,
// seven grid routes, two scytales, the Z340 knight-move diagonal, K3's inscription+rotation, and
// the word-aware reversed words / per-word columnar, plus the null cipher (every n-th letter).
//
// DETERMINISTIC EXHAUSTIVE: every variant's whole parameter space is small (at most ~n configs
// for the skip interval), so each (variant, parameters) is one SWEEP config -- a single decrypt +
// n-gram score, no climb (the "deterministic-exhaustive for needles" rule: one parameter change
// re-orders the whole text, so there is no gradient to climb anyway). -transvariant pins one
// variant; the word-aware ones run only when the ciphertext has word spaces. The null cipher runs
// only when pinned (-transvariant nullnth): its shorter output is tiled to the scoring length (the
// Fractionated-Morse pattern), and in the default sweep a decimation-of-a-decimation fragment can
// out-score the true full-length decrypt (see kt_enumerate).
//
// Config encoding: cc->period = variant, cc->j/k/aux[0]/aux[1] = the four parameters.

typedef struct {
    int n;                            // letters (spaces stripped)
    int *letters;
    int wl[MAX_CIPHER_LENGTH / 2 + 1], nw;
    bool have_words;
    int variant;                      // -1 = all
} KtScratch;

static int push(SolverConfig *out, int c, int cap, int v, int a, int b, int d, int e) {
    if (c >= cap) return c;
    out[c].period = v; out[c].j = a; out[c].k = b; out[c].aux[0] = d; out[c].aux[1] = e;
    return c + 1;
}

static bool want(const KtScratch *a, int v) { return a->variant < 0 || a->variant == v; }

static int kt_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    const KtScratch *a = (const KtScratch *) ctx->model_scratch;
    int n = a->n, c = 0;
    static int perm[MAX_CIPHER_LENGTH];
    if (want(a, KT_REVERSE))  c = push(out, c, cap, KT_REVERSE, 0, 0, 0, 0);
    if (want(a, KT_PAIRSWAP)) c = push(out, c, cap, KT_PAIRSWAP, 0, 0, 0, 0);
    if (want(a, KT_SKIP))     for (int d = 2; d < n; d++) c = push(out, c, cap, KT_SKIP, d, 0, 0, 0);
    if (want(a, KT_FARO))     for (int kind = 0; kind < 2; kind++) for (int t = 1; t <= 20; t++) c = push(out, c, cap, KT_FARO, kind, t, 0, 0);
    if (want(a, KT_JOSEPHUS)) for (int k = 2; k <= 60 && k <= n; k++) c = push(out, c, cap, KT_JOSEPHUS, k, 0, 0, 0);
    if (want(a, KT_ROUTE))    for (int w = 2; w <= 60 && w < n; w++) for (int r = 0; r < KT_N_ROUTES; r++) c = push(out, c, cap, KT_ROUTE, w, r, 0, 0);
    if (want(a, KT_SCYTALE))  for (int rw = 2; rw <= 40 && rw < n; rw++) c = push(out, c, cap, KT_SCYTALE, rw, 0, 0, 0);
    if (want(a, KT_SCYTALE_FACES)) for (int f = 2; f <= 20 && f < n; f++) c = push(out, c, cap, KT_SCYTALE_FACES, f, 0, 0, 0);
    if (want(a, KT_KNIGHT))
        for (int rows = 2; rows <= 20; rows++) for (int cols = 2; cols <= 25; cols++)
            for (int down = 1; down <= 2; down++) for (int right = 1; right <= 3; right++) {
                int p[4] = { rows, cols, down, right };
                if (rows * cols <= n && kt_perm(KT_KNIGHT, rows * cols, p, NULL, 0, perm) == 0)
                    c = push(out, c, cap, KT_KNIGHT, rows, cols, down, right);
            }
    if (want(a, KT_INSCRIPTION))
        for (int r1 = 1; r1 <= n; r1++) if (n % r1 == 0)
            for (int r2 = 1; r2 <= n; r2++) if (n % r2 == 0)
                for (int t1 = 0; t1 < KT_N_ROT; t1++) for (int t2 = 0; t2 < KT_N_ROT; t2++)
                    c = push(out, c, cap, KT_INSCRIPTION, r1, t1, r2, t2);
    if (a->have_words) {
        if (want(a, KT_REVWORDS)) c = push(out, c, cap, KT_REVWORDS, 0, 0, 0, 0);
        if (want(a, KT_WORDCOL)) for (int K = 2; K <= 6; K++) for (int r = 0; r < kt_factorial(K); r++) c = push(out, c, cap, KT_WORDCOL, K, r, 0, 0);
    }
    // The null cipher only on request: its output is a DECIMATION, and a decimation of a decimation
    // can be a contiguous plaintext run (every 4th letter of a skip-50 cipher at n=199 is
    // consecutive plaintext, 4*50 = 1 mod 199) whose tiled n-gram beats the full decrypt.
    if (a->variant == KT_NULLNTH) for (int bl = 2; bl <= 12 && bl < n; bl++) for (int pos = 1; pos <= bl; pos++) c = push(out, c, cap, KT_NULLNTH, bl, pos, 0, 0);
    return c;
}

static int kt_key_len(const SolverCtx *ctx, const SolverConfig *cc) { (void) ctx; (void) cc; return 0; }

static void kt_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    (void) ctx; (void) cc; st->key_len = 0;
}
static void kt_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) ctx; (void) cc; (void) st; (void) fp;
}
static void kt_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc; dst->key_len = src->key_len;
}

// Decrypt into out[0..n-1]; returns the TRUE plaintext length (the null cipher's is shorter and
// is tiled to n for scoring).
static int kt_decrypt_len(const KtScratch *a, const SolverConfig *cc, int *out) {
    int v = cc->period, p[4] = { cc->j, cc->k, cc->aux[0], cc->aux[1] }, n = a->n;
    if (v == KT_NULLNTH) {
        static _Thread_local int tmp[MAX_CIPHER_LENGTH];
        int m = kt_null_nth(a->letters, n, p[0], p[1], tmp);
        if (m <= 0) { for (int i = 0; i < n; i++) out[i] = 0; return 0; }
        for (int i = 0; i < n; i++) out[i] = tmp[i % m];
        return m;
    }
    static _Thread_local int perm[MAX_CIPHER_LENGTH];
    if (kt_perm(v, n, p, a->wl, a->nw, perm) != 0) { memcpy(out, a->letters, sizeof(int) * (size_t) n); return n; }
    kt_invert(a->letters, n, perm, out);
    return n;
}

static void kt_decrypt_hook(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st,
                            int *out, double *score_adjust) {
    (void) st;
    kt_decrypt_len((const KtScratch *) ctx->model_scratch, cc, out);
    *score_adjust = 0.0;
}

static void kt_params_string(const SolverConfig *cc, char *buf) {
    int v = cc->period, a = cc->j, b = cc->k, d = cc->aux[0], e = cc->aux[1];
    switch (v) {
    case KT_SKIP:      sprintf(buf, "interval=%d", a); break;
    case KT_FARO:      sprintf(buf, "kind=%s times=%d", a ? "in" : "out", b); break;
    case KT_JOSEPHUS:  sprintf(buf, "count=%d", a); break;
    case KT_ROUTE:     sprintf(buf, "width=%d route=%s", a, kt_route_name(b)); break;
    case KT_SCYTALE:   sprintf(buf, "rows=%d", a); break;
    case KT_SCYTALE_FACES: sprintf(buf, "faces=%d", a); break;
    case KT_KNIGHT:    sprintf(buf, "block=%dx%d down=%d right=%d", a, b, d, e); break;
    case KT_INSCRIPTION: sprintf(buf, "grid1 rows=%d rot1=%s grid2 rows=%d rot2=%s", a, kt_rot_name(b), d, kt_rot_name(e)); break;
    case KT_WORDCOL: {
        int ord[16]; kt_perm_unrank(a, b, ord);
        int w = sprintf(buf, "K=%d readorder=", a);
        for (int i = 0; i < a; i++) w += sprintf(buf + w, "%s%d", i ? "," : "", ord[i] + 1);
        break;
    }
    case KT_NULLNTH:   sprintf(buf, "block=%d place=%d", a, b); break;
    default:           buf[0] = '\0'; break;
    }
}

static void kt_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                      double score, int *decrypted) {
    (void) st; (void) decrypted;
    ColossusConfig *cfg = ctx->cfg;
    const KtScratch *a = (const KtScratch *) ctx->model_scratch;
    static int pt[MAX_CIPHER_LENGTH];
    int m = kt_decrypt_len(a, cc, pt);
    char params[256]; kt_params_string(cc, params);
    // The reported plaintext: word spaces restored for the word-aware variants.
    static char out[2 * MAX_CIPHER_LENGTH + 2];
    int w = 0;
    if (cc->period == KT_REVWORDS || cc->period == KT_WORDCOL) {
        int base = 0;
        for (int i = 0; i < a->nw; i++) {
            if (i) out[w++] = ' ';
            for (int j = 0; j < a->wl[i]; j++) out[w++] = (char) index_to_char(pt[base + j]);
            base += a->wl[i];
        }
    } else {
        for (int i = 0; i < m; i++) out[w++] = (char) index_to_char(pt[i]);
    }
    out[w] = '\0';
    int n_words = 0;
    if (cfg->dictionary_present && ctx->shared->dict != NULL)
        n_words = find_dictionary_words(out, ctx->shared->dict, ctx->shared->n_dict_words,
                                        ctx->shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | variant=%s | %s\n", score, n_words,
        kt_variant_name(cc->period), params);
    print_text(a->letters, a->n);
    printf("\n%s\n", out);
    print_solution_check(pt, m);
    print_spaces_line(g_spaces_table, pt, m);
    printf("%s\n", ctx->cribtext);
    if (ctx->result) {
        ctx->result->solved = true;
        ctx->result->cipher_type = cfg->cipher_type;
        ctx->result->score = score;
        ctx->result->n_words = n_words;
        vec_copy(pt, ctx->result->decrypted, m);
        ctx->result->decrypted_len = m;
    }
    if (cfg->dictionary_present)
        printf(">>> %.2f, %d, %d, variant=%s, %s, ", score, n_words, cfg->cipher_type,
            kt_variant_name(cc->period), params);
    else
        printf(">>> %.2f, %d, variant=%s, %s, ", score, cfg->cipher_type,
            kt_variant_name(cc->period), params);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text(a->letters, a->n);
    printf(", %s\n", out);
}

static const CipherModel TRANSKEYLESS_MODEL = {
    .name = "transkeyless", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = kt_enumerate, .key_len = kt_key_len,
    .seed = kt_seed, .perturb = kt_perturb, .copy_state = kt_copy,
    .decrypt = kt_decrypt_hook, .report = kt_report,
};

void solve_transkeyless(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    static KtScratch a;
    static int letters[MAX_CIPHER_LENGTH];
    memset(&a, 0, sizeof a);
    a.letters = letters;
    a.variant = cfg->kt_variant;
    // Letters only; word lengths from the runs between non-letter sentinels.
    int run = 0;
    for (int i = 0; i < cipher_len; i++) {
        if (cipher_indices[i] >= 0 && cipher_indices[i] < g_alpha) { letters[a.n++] = cipher_indices[i]; run++; }
        else { if (run) a.wl[a.nw++] = run; run = 0; a.have_words = true; }
    }
    if (run) a.wl[a.nw++] = run;
    if (a.nw < 2) a.have_words = false;
    if (a.n < 4) { printf("\n\nERROR: ciphertext too short for transkeyless.\n\n"); return; }

    if (cfg->verbose)
        printf("\ntranskeyless: %d letters%s, deterministic exhaustive over %s\n", a.n,
            a.have_words ? " (word spaces present)" : "",
            a.variant < 0 ? "every variant" : kt_variant_name(a.variant));

    // Cribs refer to letter positions in the plaintext (spaces excluded).
    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str,
        letters, a.n, crib_indices, crib_positions, n_cribs);
    ctx.model_scratch = &a;
    ctx.result = result;
    run_solver(&TRANSKEYLESS_MODEL, &ctx);
}
