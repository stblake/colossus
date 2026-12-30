#include "rktrans_solver.h"
#include "running_key.h"
#include "running_key_solver.h"
#include "engine.h"
#include "scoring.h"

// =====================================================================
//  Running key composed with a columnar transposition (TYPE rktrans)
// =====================================================================
//
// The cipher generator's "Running Key + Transposition" (running key first, then transpose: RT)
// and "Transposition + Running Key" (transpose first: TR). The transposition is the irregular
// columnar of decrypt_columnar (keyword columnar, or the generator's numeric "simple periodic"
// key -- both are just a column READ ORDER); the running key is any colossus running-key family
// (Vigenere/Beaufort/Variant/Porta, or a Quagmire tableau with pinned alphabets via -rkquag).
//
//     RT:  CT = Col(RK(P))   =>  P = RKdec(Col^-1(CT), K)      (key aligned to plaintext positions)
//     TR:  CT = RK(Col(P))   =>  P = Col^-1(RKdec(CT, K))      (key aligned to transposed positions)
//
// MODE: KNOWN running-key text (-runningkeyfile). The key text fixes the substitution, so the
// only unknown is the column order -- a permutation anneal (swap / move / segment reverse) per
// (family, K, order) config, n-gram scored. For TR the substituted stream RKdec(CT, K) does not
// depend on the order, so this is a plain columnar solve on it; for RT the order must be undone
// before the key can be applied, so a wrong order garbles every letter and the n-gram is sharp.
// Blind (key text unknown) is NOT offered: blind straight running key is already gamed (see
// running_key_solver.c), and composing it with an unknown transposition only removes signal.

#define RKT_DEFAULT_MINK 2
#define RKT_DEFAULT_MAXK 12
#define RKT_MAX_FAMILIES 4

typedef struct {
    int n;
    int *key;                         // known running-key stream [n]
    int nfam, fam[RKT_MAX_FAMILIES];
    int minK, maxK;
    int order_lo, order_hi;           // 0 = RT, 1 = TR
    int *pre[RKT_MAX_FAMILIES];       // TR: RKdec(CT, K) per family (order-independent)
} RktScratch;

static int rkt_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    const RktScratch *a = (const RktScratch *) ctx->model_scratch;
    int c = 0;
    for (int f = 0; f < a->nfam; f++)
        for (int mode = a->order_lo; mode <= a->order_hi; mode++)
            for (int K = a->minK; K <= a->maxK && c < cap; K++) {
                out[c].period = K; out[c].j = f; out[c].k = 0;
                out[c].aux[0] = mode; out[c].aux[1] = 0; c++;
            }
    return c;
}

static void rkt_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    (void) ctx;
    int K = cc->period;
    for (int i = 0; i < K; i++) st->key[i] = i;
    for (int i = K - 1; i > 0; i--) { int j = rand_int(0, i + 1), t = st->key[i]; st->key[i] = st->key[j]; st->key[j] = t; }
    st->key_len = K;
}

static void rkt_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) ctx; (void) cc; (void) fp;
    int K = st->key_len;
    if (K < 2) return;
    double r = frand();
    int i = rand_int(0, K), j = rand_int(0, K);
    while (j == i) j = rand_int(0, K);
    if (r < 0.5) {                                   // swap two columns
        int t = st->key[i]; st->key[i] = st->key[j]; st->key[j] = t;
    } else if (r < 0.8) {                            // move one column to another slot
        int t = st->key[i];
        if (i < j) for (int m = i; m < j; m++) st->key[m] = st->key[m + 1];
        else       for (int m = i; m > j; m--) st->key[m] = st->key[m - 1];
        st->key[j] = t;
    } else {                                         // reverse a segment
        if (i > j) { int t = i; i = j; j = t; }
        while (i < j) { int t = st->key[i]; st->key[i] = st->key[j]; st->key[j] = t; i++; j--; }
    }
}

static void rkt_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    for (int i = 0; i < src->key_len; i++) dst->key[i] = src->key[i];
    dst->key_len = src->key_len;
}

static void rkt_decrypt_hook(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st,
                             int *out, double *score_adjust) {
    const RktScratch *a = (const RktScratch *) ctx->model_scratch;
    int n = a->n, K = st->key_len, fam = a->fam[cc->j];
    if (cc->aux[0] == 1) {                           // TR: columnar-undo the pre-substituted stream
        decrypt_columnar(a->pre[cc->j], n, K, st->key, COL_READ_TB, out);
    } else {                                         // RT: undo the columnar, then the key
        static _Thread_local int x[MAX_CIPHER_LENGTH];
        decrypt_columnar(ctx->cipher, n, K, st->key, COL_READ_TB, x);
        running_key_decrypt(out, x, n, a->key, fam);
    }
    *score_adjust = 0.0;
}

static void rkt_order_string(const SolverState *st, char *out) {
    int w = 0;
    for (int i = 0; i < st->key_len; i++) w += sprintf(out + w, "%s%d", i ? "," : "", st->key[i] + 1);
}

static void rkt_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                       double score, int *decrypted) {
    ColossusConfig *cfg = ctx->cfg;
    const RktScratch *a = (const RktScratch *) ctx->model_scratch;
    int n = a->n;
    char ord[4 * MAX_CIPHER_LENGTH / 8 + 64];
    rkt_order_string(st, ord);
    const char *mode = cc->aux[0] ? "transposition+runningkey" : "runningkey+transposition";
    const char *fam = rk_family_name(a->fam[cc->j]);
    int n_words = 0;
    static _Thread_local char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(decrypted[i]);
    pts[n] = '\0';
    if (cfg->dictionary_present && ctx->shared->dict != NULL)
        n_words = find_dictionary_words(pts, ctx->shared->dict, ctx->shared->n_dict_words,
                                        ctx->shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | order=%s | family=%s | K=%d | read order=%s\n",
        score, n_words, mode, fam, st->key_len, ord);
    print_cipher(ctx->cipher, n, NULL);
    printf("\n");
    print_text(decrypted, n);
    printf("\n");
    print_solution_check(decrypted, n);
    print_spaces_line(g_spaces_table, decrypted, n);
    printf("%s\n", ctx->cribtext);
    if (ctx->result) {
        ctx->result->solved = true;
        ctx->result->cipher_type = cfg->cipher_type;
        ctx->result->score = score;
        ctx->result->n_words = n_words;
        ctx->result->cycleword_len = st->key_len;
        vec_copy(decrypted, ctx->result->decrypted, n);
        ctx->result->decrypted_len = n;
    }
    if (cfg->dictionary_present)
        printf(">>> %.2f, %d, %d, order=%s, family=%s, K=%d, readorder=%s, ",
            score, n_words, cfg->cipher_type, mode, fam, st->key_len, ord);
    else
        printf(">>> %.2f, %d, order=%s, family=%s, K=%d, readorder=%s, ",
            score, cfg->cipher_type, mode, fam, st->key_len, ord);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_cipher(ctx->cipher, n, NULL);
    printf(", ");
    print_text(decrypted, n);
    printf("\n");
}

static void rkt_report_verbose(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                               double score, int *decrypted, const EngineStats *stats) {
    (void) decrypted;
    const RktScratch *a = (const RktScratch *) ctx->model_scratch;
    char ord[4 * MAX_CIPHER_LENGTH / 8 + 64];
    rkt_order_string(st, ord);
    printf("\n  %s %s K=%d order=%s score=%.4f [%.1fs]\n", cc->aux[0] ? "TR" : "RT",
        rk_family_name(a->fam[cc->j]), st->key_len, ord, score, engine_elapsed_sec(stats));
    fflush(stdout);
}

static const CipherModel RKTRANS_MODEL = {
    .name = "rktrans", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = rkt_enumerate, .key_len = NULL,
    .seed = rkt_seed, .perturb = rkt_perturb, .copy_state = rkt_copy,
    .decrypt = rkt_decrypt_hook, .report = rkt_report, .report_verbose = rkt_report_verbose,
};

void solve_rktrans(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    if (g_alpha != ALPHABET_SIZE) { printf("\n\nERROR: rktrans needs the 26-letter alphabet.\n\n"); return; }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) {
            printf("\n\nERROR: rktrans ciphertext must be solid letters (bad symbol at %d).\n\n", i);
            return;
        }
    if (!cfg->runningkey_present) {
        printf("\n\nERROR: rktrans needs the running-key text (-runningkeyfile). Blind running key is "
               "gamed even without a transposition (see the running-key solver), so it is not offered.\n\n");
        return;
    }

    RktScratch a;
    memset(&a, 0, sizeof a);
    a.n = cipher_len;
    static int key_stream[MAX_CIPHER_LENGTH];
    int klen = rk_load_key(cfg->runningkey_file, key_stream, MAX_CIPHER_LENGTH);
    if (klen < cipher_len) {
        printf("\n\nERROR: running-key file '%s' missing or shorter than the ciphertext.\n\n",
               cfg->runningkey_file);
        return;
    }
    a.key = key_stream;

    // Families: -rkquag with pinned alphabets, -beaufort / -variant, or the four straight ones.
    if (cfg->rk_quag >= 1 && cfg->rk_quag <= 4) {
        int AP[26], AC[26], kind = cfg->rk_quag;
        for (int i = 0; i < 26; i++) AP[i] = AC[i] = i;
        bool ok = cfg->user_plaintext_keyword_present &&
                  (kind != 4 || cfg->user_ciphertext_keyword_present);
        if (!ok) {
            printf("\n\nERROR: rktrans with -rkquag needs the keyed alphabet(s) pinned "
                   "(-plaintextkeyword, + -ciphertextkeyword for IV).\n\n");
            return;
        }
        int tmp[26];
        make_keyed_alphabet(cfg->user_plaintext_keyword, tmp);
        if (kind == 2) memcpy(AC, tmp, sizeof tmp);
        else           memcpy(AP, tmp, sizeof tmp);
        if (kind == 3) memcpy(AC, tmp, sizeof tmp);
        if (kind == 4) make_keyed_alphabet(cfg->user_ciphertext_keyword, AC);
        rk_set_quag_alphabets(AP, AC);
        a.fam[a.nfam++] = RK_Q1 + kind - 1;
    } else if (cfg->beaufort) a.fam[a.nfam++] = RK_BEAUFORT;
    else if (cfg->variant)    a.fam[a.nfam++] = RK_VARIANT;
    else { a.fam[a.nfam++] = RK_VIGENERE; a.fam[a.nfam++] = RK_BEAUFORT;
           a.fam[a.nfam++] = RK_VARIANT;  a.fam[a.nfam++] = RK_PORTA; }

    a.order_lo = 0; a.order_hi = 1;
    if (cfg->rk_order == 0) a.order_hi = 0;
    if (cfg->rk_order == 1) a.order_lo = 1;

    if (cfg->period_present) a.minK = a.maxK = cfg->period;
    else {
        a.minK = cfg->min_cols >= 2 ? cfg->min_cols : RKT_DEFAULT_MINK;
        a.maxK = (cfg->max_cols == 30) ? RKT_DEFAULT_MAXK : cfg->max_cols;
    }
    if (a.maxK > cipher_len) a.maxK = cipher_len;
    if (a.maxK > 500) a.maxK = 500;                 // bounds the report's read-order string
    if (a.minK < 2) a.minK = 2;
    if (a.maxK < a.minK) a.maxK = a.minK;

    // TR: the substituted stream is order-independent -- compute it once per family.
    int *prebuf = malloc(sizeof(int) * (size_t) cipher_len * (size_t) a.nfam);
    for (int f = 0; f < a.nfam; f++) {
        a.pre[f] = prebuf + (size_t) f * cipher_len;
        running_key_decrypt(a.pre[f], cipher_indices, cipher_len, a.key, a.fam[f]);
    }

    if (cfg->verbose)
        printf("\nrktrans: %d letters, KNOWN key (%d letters), %d famil%s, K %d..%d, order %s\n",
            cipher_len, klen, a.nfam, a.nfam == 1 ? "y" : "ies", a.minK, a.maxK,
            a.order_lo == a.order_hi ? (a.order_lo ? "TR" : "RT") : "RT+TR");

    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str,
        cipher_indices, cipher_len, crib_indices, crib_positions, n_cribs);
    ctx.model_scratch = &a;
    ctx.result = result;
    run_solver(&RKTRANS_MODEL, &ctx);
    free(prebuf);
}
