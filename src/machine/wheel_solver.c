#include "wheel_solver.h"
#include "wheel.h"
#include "keyed_alpha.h"
#include "engine.h"
#include "scoring.h"

// =====================================================================
//  Small stepping machines (TYPE wheel) -- see wheel.h
// =====================================================================
//
//  * single_rotor: the start is absorbed into the wiring, so the whole key is ONE free 26-permutation
//    and the cipher is an Aristocrat over a position-shifted alphabet (p + t = Winv[c + t]): anneal the
//    inverse wiring by swaps, n-gram scored (the Aristocrat profile).
//  * kryha: with the stepping sequence known (-kryhasteps 3-1-4-..., as published with the device's
//    settings) the per-position disk offsets r_t are known up to the start, which a rotation of the
//    free inner disk absorbs -- so it is a Quagmire-IV-like alphabet search: anneal the keyword-
//    structured outer ring (keyed_alpha moves) and the free inner disk, with the IoC of
//    y_t = innerinv[c_t] - r_t (a monoalphabetic image of the plaintext at the true inner disk)
//    folded in. CHARACTERISED LIMITATION: ~15-20% at 200 letters -- a free 26! inner disk on top of a
//    keyed ring, and the y-IoC alone OVERFITS (a free permutation piles coincidences up to IoC ~0.10,
//    above English 0.066), so a two-stage "IoC disk, then Aristocrat" split was tried and dropped.
//    Unknown steps: not offered.
//  * lc4: known key (-lc4state + -lc4nonce) decrypt. ElsieFour's state is a free 36-permutation that
//    every symbol re-mixes (a needle); ciphertext-only recovery is not offered.

typedef struct { int variant, n; int steps[64], nsteps; int kmin, kmax; } WhScratch;

static int wh_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    (void) ctx; if (cap < 1) return 0; memset(&out[0], 0, sizeof out[0]); return 1;
}

static void perm_random(int *a) {
    for (int i = 0; i < 26; i++) a[i] = i;
    for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = a[i]; a[i] = a[j]; a[j] = t; }
}

static void wh_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    (void) cc;
    const WhScratch *a = (const WhScratch *) ctx->model_scratch;
    st->key_len = 0;
    perm_random(st->ct_keyword);                                    // rotor: Winv; kryha: inner
    if (a->variant == WH_KRYHA) { st->aux[1] = a->kmin + rand_int(0, a->kmax - a->kmin + 1); ka_random(st->pt_keyword, 26, st->aux[1]); }
}

static void wh_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) cc; (void) fp;
    const WhScratch *a = (const WhScratch *) ctx->model_scratch;
    if (a->variant == WH_KRYHA && frand() < 0.4) { ka_perturb(st->pt_keyword, 26, &st->aux[1], a->kmin, a->kmax); return; }
    int i = rand_int(0, 26), j = rand_int(0, 26), t = st->ct_keyword[i];
    st->ct_keyword[i] = st->ct_keyword[j]; st->ct_keyword[j] = t;
}

static void wh_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    memcpy(dst->ct_keyword, src->ct_keyword, sizeof src->ct_keyword);
    memcpy(dst->pt_keyword, src->pt_keyword, sizeof src->pt_keyword);
    dst->aux[1] = src->aux[1]; dst->key_len = 0;
}

static void wh_decrypt(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, int *out, double *adj) {
    (void) cc;
    const WhScratch *a = (const WhScratch *) ctx->model_scratch;
    int n = ctx->cipher_len;
    if (a->variant == WH_ROTOR) {
        for (int t = 0; t < n; t++) out[t] = ((st->ct_keyword[(ctx->cipher[t] + t) % 26] - t) % 26 + 26) % 26;
    } else {
        int inner[26]; for (int i = 0; i < 26; i++) inner[st->ct_keyword[i]] = i;   // lane holds inner^-1
        wh_kryha_decrypt(st->pt_keyword, inner, a->steps, a->nsteps, 0, ctx->cipher, n, out);
        // Decoupling reward (the Running Key IV pattern): y_t = innerinv[c_t] - r_t is a monoalphabetic
        // image of the plaintext (through the outer ring) exactly when the inner disk is right, so its
        // IoC scores the inner disk independently of the outer ring.
        int h[26] = {0}, r = 0;
        for (int t = 0; t < n; t++) { h[((st->ct_keyword[ctx->cipher[t]] - r) % 26 + 26) % 26]++; r += a->steps[t % a->nsteps]; }
        long pairs = 0; for (int x = 0; x < 26; x++) pairs += (long) h[x] * (h[x] - 1);
        *adj = 60.0 * (double) pairs / ((double) n * (n - 1));
        return;
    }
    *adj = 0;
}

static void wh_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st, double score, int *dec) {
    (void) cc;
    const WhScratch *a = (const WhScratch *) ctx->model_scratch;
    ColossusConfig *cfg = ctx->cfg;
    int n = ctx->cipher_len;
    char k1[27], k2[27], ks[160];
    if (a->variant == WH_ROTOR) {
        int W[26]; for (int i = 0; i < 26; i++) W[st->ct_keyword[i]] = i;
        for (int i = 0; i < 26; i++) k1[i] = (char) ('A' + W[i]);
        k1[26] = 0;
        snprintf(ks, sizeof ks, "variant=single_rotor wiring=%s start=0 (start absorbed)", k1);
    } else {
        int inner[26]; for (int i = 0; i < 26; i++) inner[st->ct_keyword[i]] = i;
        for (int i = 0; i < 26; i++) { k1[i] = (char) ('A' + st->pt_keyword[i]); k2[i] = (char) ('A' + inner[i]); }
        k1[26] = k2[26] = 0;
        snprintf(ks, sizeof ks, "variant=kryha outer=%s inner=%s start=0 (absorbed)", k1, k2);
    }
    int n_words = 0;
    static char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(dec[i]);
    pts[n] = 0;
    if (cfg->dictionary_present && ctx->shared->dict != NULL)
        n_words = find_dictionary_words(pts, ctx->shared->dict, ctx->shared->n_dict_words, ctx->shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | %s\n", score, n_words, ks);
    print_text(ctx->cipher, n); printf("\n");
    print_text(dec, n); printf("\n");
    print_solution_check(dec, n);
    print_spaces_line(g_spaces_table, dec, n);
    printf("%s\n", ctx->cribtext);
    if (ctx->result) {
        ctx->result->solved = true; ctx->result->cipher_type = cfg->cipher_type; ctx->result->score = score;
        ctx->result->n_words = n_words; vec_copy(dec, ctx->result->decrypted, n); ctx->result->decrypted_len = n;
    }
    if (cfg->dictionary_present) printf(">>> %.2f, %d, %d, %s, ", score, n_words, cfg->cipher_type, ks);
    else                         printf(">>> %.2f, %d, %s, ", score, cfg->cipher_type, ks);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text(ctx->cipher, n); printf(", "); print_text(dec, n); printf("\n");
}

static const CipherModel WHEEL_MODEL = {
    .name = "wheel", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = wh_enumerate, .key_len = NULL, .seed = wh_seed, .perturb = wh_perturb,
    .copy_state = wh_copy, .decrypt = wh_decrypt, .report = wh_report,
};

void solve_wheel(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    if (cfg->wh_variant < 0) { printf("\n\nERROR: -type wheel needs -wheelvariant single_rotor|kryha|lc4.\n\n"); return; }
    if (cfg->wh_variant == WH_LC4) {
        if (!cfg->wh_lc4state[0]) { printf("\n\nERROR: lc4 needs the key: -lc4state <36 symbols> [-lc4nonce <symbols>] (ciphertext-only LC4 is not offered).\n\n"); return; }
        int st[36], no[64], nn = 0, in[MAX_CIPHER_LENGTH], out[MAX_CIPHER_LENGTH], n = 0;
        for (int i = 0; i < 36; i++) st[i] = wh_lc4_index(cfg->wh_lc4state[i]);
        for (int i = 0; i < 36; i++) if (st[i] < 0) { printf("\n\nERROR: bad -lc4state.\n\n"); return; }
        for (const char *p = cfg->wh_lc4nonce; *p && nn < 64; p++) { int v = wh_lc4_index(*p); if (v >= 0) no[nn++] = v; }
        for (const char *p = ciphertext_str; *p && n < MAX_CIPHER_LENGTH; p++) { int v = wh_lc4_index(*p); if (v >= 0) in[n++] = v; }
        wh_lc4_run(st, no, nn, in, n, out, 1);
        printf("\nResult | variant=lc4 (known key)\n");
        for (int i = 0; i < n; i++) putchar(LC4_ALPHA[out[i]]);
        printf("\n>>> 0.00, %d, variant=lc4, %s, ", cfg->cipher_type, cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
        for (int i = 0; i < n; i++) putchar(LC4_ALPHA[in[i]]);
        printf(", ");
        for (int i = 0; i < n; i++) putchar(LC4_ALPHA[out[i]]);
        printf("\n");
        if (result) {   // letters only into the result (A..Z of the output)
            int k = 0;
            for (int i = 0; i < n; i++) if (out[i] >= 10) result->decrypted[k++] = out[i] - 10;
            result->solved = true; result->decrypted_len = k; result->cipher_type = cfg->cipher_type;
        }
        return;
    }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) { printf("\n\nERROR: wheel ciphertext must be solid letters.\n\n"); return; }
    static WhScratch a;
    memset(&a, 0, sizeof a);
    a.variant = cfg->wh_variant; a.n = cipher_len;
    a.kmin = cfg->min_keyword_len > 0 ? cfg->min_keyword_len : 1;
    a.kmax = cfg->plaintext_max_keyword_len > a.kmin ? cfg->plaintext_max_keyword_len : a.kmin;
    if (a.variant == WH_KRYHA) {
        for (const char *p = cfg->wh_kryhasteps; *p && a.nsteps < 64; ) {
            if (isdigit((unsigned char) *p)) { int v = 0; while (isdigit((unsigned char) *p)) v = v * 10 + (*p++ - '0'); a.steps[a.nsteps++] = v; }
            else p++;
        }
        if (a.nsteps == 0) { printf("\n\nERROR: kryha needs the stepping sequence (-kryhasteps 3-1-4-...); unknown steps are a documented limitation.\n\n"); return; }
    }
    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str, cipher_indices, cipher_len, crib_indices, crib_positions, n_cribs);
    ctx.model_scratch = &a;
    ctx.result = result;
    run_solver(&WHEEL_MODEL, &ctx);
}
