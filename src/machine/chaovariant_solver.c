#include "chaovariant_solver.h"
#include "chaomachine.h"
#include "engine.h"
#include "scoring.h"

// =====================================================================
//  Chaocipher variants (TYPE chaovariant) -- see chaomachine.h
// =====================================================================
//
// The 26 Chaocipher-family types of David Oranchak's cipher generator (the 4 of ciphers.js and the
// 21 Chaocipher variants of ciphers_variants.js, plus Byrne's machine itself), selected by
// -chaovariant. Like Chaocipher (type 96) every variant is a NEEDLE for local search -- a starting-
// alphabet change cascades through every later disk permutation -- so the reliable attack is the
// generalised CONSTRUCTIVE known-plaintext reconstruction, and the blind anneal is kept but is a
// documented limitation.
//
// KPA (a -crib covering a prefix from position 0). The existing type-96 DFS generalised to any
// ChmSpec: walk the known (pt, ct) pairs; the pair at step t must sit at RIGHT[i] = p and
// LEFT[(i + read) mod 26] = c, so a placed letter fixes i, two new letters branch over the jointly
// unknown positions; every step then applies chm_step -- a pure POSITION permutation (rotate +
// splice, or move-to-front/back) -- to the partial disks AND to the origin maps that tie each
// current cell back to its starting-alphabet slot, and a periodic reset rewinds to the (partial)
// starting alphabets. The rotation gauge (both starting alphabets rotated together is the same key)
// pins the first placement only when it is a true symmetry (both disks move by splicing). Unknown
// cut / read / reset period are swept (cheap); compositions are first reduced to a plain machine:
// Vigenere pre/post with -chaokeyword (P + K / C - K), progressive post (C - t), OFB (the keystream
// K_t = C_t - P_t makes (seed, K_0, K_1, ...) -> (K_0, K_1, ...) a known-plaintext stream of the
// machine, with the seed letter swept), the single wheel by its own one-disk DFS. The cascade (an
// unknown middle stream) and unknown keyed splices / rotations have no KPA here (blind only).

#define CHV_KPA_MIN       12
#define CHV_NODE_CAP      30000000L
static long g_chv_node_cap = CHV_NODE_CAP;   // -kpanodes overrides (set on the main thread)
#define CHV_MAX_PROCESS   400

typedef struct {
    int variant;
    ChmSpec spec;
    ChmKey key;                       // pinned parameters (+ alphabets once known)
    int n;
} ChvScratch;

// ---------------------------------------------------------------------------------
//  Generic KPA DFS (two disks)
// ---------------------------------------------------------------------------------

#define CHV_MAX_SOL 64

typedef struct {
    const ChmSpec *s; const ChmKey *k;
    const int *pt, *ct; int m, read;
    int startL[26], startR[26];
    long nodes; bool abort, gauge;
    int nsol, solL[CHV_MAX_SOL][26], solR[CHV_MAX_SOL][26];   // every consistent key (n-gram ranked)
} Kpa;

static int ix(const int a[26], int v) { for (int i = 0; i < 26; i++) if (a[i] == v) return i; return -1; }

static bool kpa_dfs(Kpa *q, int t, int L[26], int R[26], int oL[26], int oR[26], bool placed) {
    if (q->abort) return false;
    if (++q->nodes > g_chv_node_cap) { q->abort = true; return false; }
    if (t >= q->m || t >= CHV_MAX_PROCESS) {
        // A key consistent with the whole crib. A short crib leaves several (unexercised cells,
        // branch choices), so collect them all for n-gram ranking rather than trusting the first.
        memcpy(q->solL[q->nsol], q->startL, sizeof q->startL);
        memcpy(q->solR[q->nsol], q->startR, sizeof q->startR);
        return ++q->nsol >= CHV_MAX_SOL;
    }
    if (q->s->reset && t > 0 && q->k->period > 0 && t % q->k->period == 0) {
        for (int i = 0; i < 26; i++) { L[i] = q->startL[i]; R[i] = q->startR[i]; oL[i] = oR[i] = i; }
    }
    int p = q->pt[t], c = q->ct[t], rd = q->read;
    int ip = ix(R, p), ic = ix(L, c);
    int cand[26], nc = 0;
    // A letter already on its disk fixes i; both placed must agree (and a new letter is never
    // placed a second time -- the duplicate-letter guard the type-96 DFS has).
    if (ip >= 0 && ic >= 0) { if ((ip + rd) % 26 != ic) return false; cand[nc++] = ip; }
    else if (ip >= 0) cand[nc++] = ip;
    else if (ic >= 0) cand[nc++] = ((ic - rd) % 26 + 26) % 26;
    else if (!placed && q->gauge) cand[nc++] = 0;
    else for (int i = 0; i < 26; i++) if (R[i] < 0 && L[(i + rd) % 26] < 0) cand[nc++] = i;
    for (int u = 0; u < nc; u++) {
        int i = cand[u], li = (i + rd) % 26;
        if (R[i] >= 0 && R[i] != p) continue;
        if (L[li] >= 0 && L[li] != c) continue;
        if (R[i] < 0 && q->startR[oR[i]] >= 0) continue;
        if (L[li] < 0 && q->startL[oL[li]] >= 0) continue;
        int sL[26], sR[26], sOL[26], sOR[26], sSL[26], sSR[26];
        memcpy(sL, L, sizeof sL); memcpy(sR, R, sizeof sR); memcpy(sOL, oL, sizeof sOL); memcpy(sOR, oR, sizeof sOR);
        memcpy(sSL, q->startL, sizeof sSL); memcpy(sSR, q->startR, sizeof sSR);
        if (R[i] < 0) { R[i] = p; q->startR[oR[i]] = p; }
        if (L[li] < 0) { L[li] = c; q->startL[oL[li]] = c; }
        chm_step(q->s, q->k, L, R, i, t, p);
        chm_step(q->s, q->k, oL, oR, i, t, p);
        if (kpa_dfs(q, t + 1, L, R, oL, oR, true)) return true;
        memcpy(L, sL, sizeof sL); memcpy(R, sR, sizeof sR); memcpy(oL, sOL, sizeof sOL); memcpy(oR, sOR, sizeof sOR);
        memcpy(q->startL, sSL, sizeof sSL); memcpy(q->startR, sSR, sizeof sSR);
    }
    return false;
}

static void complete(int a[26]) {
    int used[26] = {0};
    for (int i = 0; i < 26; i++) if (a[i] >= 0) used[a[i]] = 1;
    int nx = 0;
    for (int i = 0; i < 26; i++) if (a[i] < 0) { while (used[nx]) nx++; a[i] = nx; used[nx] = 1; }
}

// Collects every key consistent with the crib (up to CHV_MAX_SOL) into *out (completed); returns
// the count. Each is then ranked by the n-gram of its full decrypt.
static int kpa_two(const ChmSpec *s, const ChmKey *k, const int *pt, const int *ct, int m, long *nodes,
                   int (*outL)[26], int (*outR)[26]) {
    static Kpa q; memset(&q, 0, sizeof q);
    q.s = s; q.k = k; q.pt = pt; q.ct = ct; q.m = m;
    q.read = s->read + (s->read_keyed ? k->read : 0);
    // The rotation gauge (rotating BOTH starting alphabets by k is the same key) holds only when
    // both disks move by splicing ONCE per letter: the first rotation (by the used index) then
    // normalises both frames. With a second splice the rotation is by the absolute index again,
    // which differs by k between the frames -- pinning the first placement then excludes the
    // true key (double/triple/alternating/keyed splices). A fixed or MTF disk never normalises.
    // Exact condition (checked empirically per variant): the FIRST letter gets exactly one splice.
    int reps0 = s->reps_mode == CHM_REPS_ALT ? 1 : s->reps_mode == CHM_REPS_PTPARITY ? 1 + (pt[0] % 2)
              : s->reps_mode == CHM_REPS_KEYED ? (k->nsplices ? k->splices[0] : 1) : s->reps_n;
    q.gauge = s->L.move && s->R.move && s->L.mode == CHM_SPLICE && s->R.mode == CHM_SPLICE && reps0 == 1;
    int L[26], R[26], oL[26], oR[26];
    for (int i = 0; i < 26; i++) { q.startL[i] = q.startR[i] = L[i] = R[i] = -1; oL[i] = oR[i] = i; }
    kpa_dfs(&q, 0, L, R, oL, oR, false);
    *nodes += q.nodes;
    for (int u = 0; u < q.nsol; u++) {
        memcpy(outL[u], q.solL[u], sizeof q.solL[u]); memcpy(outR[u], q.solR[u], sizeof q.solR[u]);
        complete(outL[u]); complete(outR[u]);
    }
    return q.nsol;
}

// Single wheel: one disk W, p at i and c at i + 13; step = rotate by the cipher index, splice 1 -> 13.
typedef struct { const int *pt, *ct; int m; int start[26]; long nodes; bool abort;
                 int nsol, sol[CHV_MAX_SOL][26]; } Kpa1;

static bool kpa1_dfs(Kpa1 *q, int t, int W[26], int oW[26], bool placed) {
    if (q->abort) return false;
    if (++q->nodes > g_chv_node_cap) { q->abort = true; return false; }
    if (t >= q->m || t >= CHV_MAX_PROCESS) {
        memcpy(q->sol[q->nsol], q->start, sizeof q->start);
        return ++q->nsol >= CHV_MAX_SOL;
    }
    int p = q->pt[t], c = q->ct[t];
    int ip = ix(W, p), ic = ix(W, c), cand[26], nc = 0;
    if (ip >= 0 && ic >= 0) { if ((ip + 13) % 26 != ic) return false; cand[nc++] = ip; }
    else if (ip >= 0) cand[nc++] = ip;
    else if (ic >= 0) cand[nc++] = (ic + 13) % 26;
    else if (!placed) cand[nc++] = 0;
    else for (int i = 0; i < 26; i++) if (W[i] < 0 && W[(i + 13) % 26] < 0) cand[nc++] = i;
    static const ChmSpec one = { .L = { 0, 1, 13, 1, CHM_SPLICE }, .R = { 0, 1, 13, 0, CHM_SPLICE }, .reps_n = 1 };
    ChmKey dummy; memset(&dummy, 0, sizeof dummy);
    for (int u = 0; u < nc; u++) {
        int i = cand[u], j = (i + 13) % 26;
        if (p == c) continue;
        if (W[i] >= 0 && W[i] != p) continue;
        if (W[j] >= 0 && W[j] != c) continue;
        if (W[i] < 0 && q->start[oW[i]] >= 0) continue;
        if (W[j] < 0 && q->start[oW[j]] >= 0) continue;
        int sW[26], sO[26], sS[26], fake[26];
        memcpy(sW, W, sizeof sW); memcpy(sO, oW, sizeof sO); memcpy(sS, q->start, sizeof sS);
        if (W[i] < 0) { W[i] = p; q->start[oW[i]] = p; }
        if (W[j] < 0) { W[j] = c; q->start[oW[j]] = c; }
        chm_step(&one, &dummy, W, fake, j, t, p);
        chm_step(&one, &dummy, oW, fake, j, t, p);
        if (kpa1_dfs(q, t + 1, W, oW, true)) return true;
        memcpy(W, sW, sizeof sW); memcpy(oW, sO, sizeof sO); memcpy(q->start, sS, sizeof sS);
    }
    return false;
}

static int kpa_single(const int *pt, const int *ct, int m, long *nodes, int (*outL)[26], int (*outR)[26]) {
    static Kpa1 q; memset(&q, 0, sizeof q);
    q.pt = pt; q.ct = ct; q.m = m;
    int W[26], oW[26];
    for (int i = 0; i < 26; i++) { q.start[i] = W[i] = -1; oW[i] = i; }
    kpa1_dfs(&q, 0, W, oW, false);
    *nodes += q.nodes;
    for (int u = 0; u < q.nsol; u++) {
        memcpy(outL[u], q.sol[u], sizeof q.sol[u]); complete(outL[u]);
        memcpy(outR[u], outL[u], sizeof outL[u]);
    }
    return q.nsol;
}

// ---------------------------------------------------------------------------------
//  Blind anneal model (documented limitation)
// ---------------------------------------------------------------------------------

static int chv_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    (void) ctx;
    if (cap < 1) return 0;
    memset(&out[0], 0, sizeof out[0]);
    return 1;
}

static void shuffle26(int a[26]) {
    for (int i = 0; i < 26; i++) a[i] = i;
    for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = a[i]; a[i] = a[j]; a[j] = t; }
}

static void chv_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    (void) ctx; (void) cc;
    shuffle26(st->ct_keyword); shuffle26(st->pt_keyword);
    shuffle26(st->cycleword); shuffle26(st->cycleword + 26);
    st->key_len = 0;
}

static void swap_in(int *a) { int i = rand_int(0, 26), j = rand_int(0, 26), t = a[i]; a[i] = a[j]; a[j] = t; }

static void chv_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) cc; (void) fp;
    const ChvScratch *a = (const ChvScratch *) ctx->model_scratch;
    int lanes = (a->spec.kind == CHM_KIND_CASCADE) ? 4 : (a->spec.kind == CHM_KIND_SINGLE ? 1 : 2);
    int l = rand_int(0, lanes);
    int *lane = l == 0 ? st->ct_keyword : l == 1 ? st->pt_keyword : l == 2 ? st->cycleword : st->cycleword + 26;
    swap_in(lane);
    if (frand() < 0.15) swap_in(lane);
}

static void chv_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    memcpy(dst->ct_keyword, src->ct_keyword, sizeof src->ct_keyword);
    memcpy(dst->pt_keyword, src->pt_keyword, sizeof src->pt_keyword);
    memcpy(dst->cycleword, src->cycleword, sizeof(int) * 52);
    dst->key_len = 0;
}

static void chv_fill_key(const ChvScratch *a, const SolverState *st, ChmKey *k) {
    *k = a->key;
    memcpy(k->left, st->ct_keyword, sizeof k->left);
    memcpy(k->right, st->pt_keyword, sizeof k->right);
    memcpy(k->left2, st->cycleword, sizeof k->left2);
    memcpy(k->right2, st->cycleword + 26, sizeof k->right2);
}

static void chv_decrypt_hook(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st,
                             int *out, double *score_adjust) {
    (void) cc;
    const ChvScratch *a = (const ChvScratch *) ctx->model_scratch;
    ChmKey k; chv_fill_key(a, st, &k);
    chm_decrypt(&a->spec, &k, ctx->cipher, a->n, out);
    *score_adjust = 0.0;
}

static void alpha_str(const int a[26], char *o) { for (int i = 0; i < 26; i++) o[i] = (char) ('A' + a[i]); o[26] = 0; }

static void chv_emit(ColossusConfig *cfg, SharedData *shared, const ChvScratch *a, const ChmKey *k,
                     const int *cipher, const int *pt, double score, const char *cribtext,
                     const char *mode, SolveResult *result) {
    int n = a->n;
    char l[27], r[27];
    alpha_str(k->left, l); alpha_str(k->right, r);
    char params[256]; int w = 0;
    params[0] = 0;
    int need = CHM_VARIANTS[a->variant].need;
    if (need & CHM_NEED_CUT)    w += sprintf(params + w, " cut=%d", k->cut);
    if (need & CHM_NEED_READ)   w += sprintf(params + w, " read=%d", k->read);
    if (need & CHM_NEED_PERIOD) w += sprintf(params + w, " period=%d", k->period);
    if (need & CHM_NEED_SEED)   w += sprintf(params + w, " seed=%c", 'A' + k->seed);
    if (need & CHM_NEED_KEY2) { char l2[27], r2[27]; alpha_str(k->left2, l2); alpha_str(k->right2, r2); w += sprintf(params + w, " left2=%s right2=%s", l2, r2); }
    int n_words = 0;
    static char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(pt[i]);
    pts[n] = 0;
    if (cfg->dictionary_present && shared->dict != NULL)
        n_words = find_dictionary_words(pts, shared->dict, shared->n_dict_words, shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | variant=%s | mode=%s | left=%s right=%s%s\n",
        score, n_words, CHM_VARIANTS[a->variant].name, mode, l, r, params);
    print_text((int *) cipher, n);
    printf("\n");
    print_text((int *) pt, n);
    printf("\n");
    print_solution_check((int *) pt, n);
    print_spaces_line(g_spaces_table, (int *) pt, n);
    printf("%s\n", cribtext);
    if (result) {
        result->solved = true;
        result->cipher_type = cfg->cipher_type;
        result->score = score;
        result->n_words = n_words;
        vec_copy((int *) pt, result->decrypted, n);
        result->decrypted_len = n;
    }
    if (cfg->dictionary_present)
        printf(">>> %.2f, %d, %d, variant=%s, mode=%s, left=%s, right=%s,%s, ", score, n_words, cfg->cipher_type,
            CHM_VARIANTS[a->variant].name, mode, l, r, params);
    else
        printf(">>> %.2f, %d, variant=%s, mode=%s, left=%s, right=%s,%s, ", score, cfg->cipher_type,
            CHM_VARIANTS[a->variant].name, mode, l, r, params);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text((int *) cipher, n);
    printf(", ");
    print_text((int *) pt, n);
    printf("\n");
}

static void chv_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                       double score, int *decrypted) {
    (void) cc;
    const ChvScratch *a = (const ChvScratch *) ctx->model_scratch;
    ChmKey k; chv_fill_key(a, st, &k);
    chv_emit(ctx->cfg, ctx->shared, a, &k, ctx->cipher, decrypted, score, ctx->cribtext, "blind", ctx->result);
}

static const CipherModel CHAOVARIANT_MODEL = {
    .name = "chaovariant", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = chv_enumerate, .key_len = NULL,
    .seed = chv_seed, .perturb = chv_perturb, .copy_state = chv_copy,
    .decrypt = chv_decrypt_hook, .report = chv_report,
};

// ---------------------------------------------------------------------------------
//  Entry point
// ---------------------------------------------------------------------------------

static int parse_list(const char *s, int out[], int cap, bool letters) {
    int n = 0;
    for (const char *p = s; *p && n < cap; ) {
        if (letters) { if (isalpha((unsigned char) *p)) out[n++] = toupper((unsigned char) *p) - 'A'; p++; continue; }
        if (isdigit((unsigned char) *p)) { int v = 0; while (isdigit((unsigned char) *p)) v = v * 10 + (*p++ - '0'); out[n++] = v; }
        else p++;
    }
    return n;
}

void solve_chaovariant(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    if (g_alpha != 26) { printf("\n\nERROR: chaovariant needs the 26-letter alphabet.\n\n"); return; }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) {
            printf("\n\nERROR: chaovariant ciphertext must be solid letters (bad symbol at %d).\n\n", i);
            return;
        }
    if (cfg->chm_variant < 0) {
        printf("\n\nERROR: -type chaovariant needs -chaovariant <name>; one of:");
        for (int v = 0; v < CHM_N_VARIANTS; v++) printf(" %s", CHM_VARIANTS[v].name);
        printf("\n\n");
        return;
    }
    static ChvScratch a;
    memset(&a, 0, sizeof a);
    g_chv_node_cap = cfg->chm_kpa_nodes > 0 ? cfg->chm_kpa_nodes : CHV_NODE_CAP;
    a.variant = cfg->chm_variant;
    a.spec = CHM_VARIANTS[a.variant].spec;
    a.n = cipher_len;
    int need = CHM_VARIANTS[a.variant].need;
    a.key.cut = cfg->chm_cut; a.key.read = cfg->chm_read; a.key.period = cfg->chm_period;
    a.key.seed = cfg->chm_seed;
    a.key.nsplices = parse_list(cfg->chm_splices, a.key.splices, CHM_MAX_LIST, false);
    a.key.nrot = parse_list(cfg->chm_rot, a.key.rot, CHM_MAX_LIST, true);
    a.key.nkw = parse_list(cfg->chm_keyword, a.key.kw, CHM_MAX_LIST, true);

    // Known-plaintext prefix.
    static int kpt[MAX_CIPHER_LENGTH];
    int m = 0;
    if (n_cribs > 0) {
        for (int i = 0; i < cipher_len; i++) kpt[i] = -1;
        for (int i = 0; i < n_cribs; i++) if (crib_positions[i] >= 0 && crib_positions[i] < cipher_len) kpt[crib_positions[i]] = crib_indices[i];
        while (m < cipher_len && kpt[m] >= 0) m++;
    }
    bool kpa_possible = m >= CHV_KPA_MIN && a.spec.kind != CHM_KIND_CASCADE &&
        !((need & CHM_NEED_SPLICES) && a.key.nsplices == 0) && !((need & CHM_NEED_ROT) && a.key.nrot == 0) &&
        !((need & CHM_NEED_KW) && a.key.nkw == 0);
    if (kpa_possible) {
        // Reduce compositions to a plain machine's known (pt, ct) stream; sweep unknown params.
        static int P2[MAX_CIPHER_LENGTH + 1], C2[MAX_CIPHER_LENGTH + 1], dec[MAX_CIPHER_LENGTH];
        ChmSpec plain = a.spec; plain.kind = CHM_KIND_PLAIN;
        int cut_lo = 13, cut_hi = 13, rd_lo = 0, rd_hi = 0, pe_lo = 0, pe_hi = 0, sd_lo = 0, sd_hi = 0;
        if (need & CHM_NEED_CUT)    { if (cfg->chm_cut > 0) cut_lo = cut_hi = cfg->chm_cut; else { cut_lo = 1; cut_hi = 24; } }
        if (need & CHM_NEED_READ)   { if (cfg->chm_read >= 0) rd_lo = rd_hi = cfg->chm_read; else { rd_lo = 0; rd_hi = 25; } }
        if (need & CHM_NEED_PERIOD) { if (cfg->chm_period > 0) pe_lo = pe_hi = cfg->chm_period; else { pe_lo = 1; pe_hi = 40; } }
        if (need & CHM_NEED_SEED)   { if (cfg->chm_seed >= 0) sd_lo = sd_hi = cfg->chm_seed; else { sd_lo = 0; sd_hi = 25; } }
        double best = -1e300; ChmKey bestk; long nodes = 0; int nconsistent = 0;
        for (int cut = cut_lo; cut <= cut_hi; cut++)
        for (int rd = rd_lo; rd <= rd_hi; rd++)
        for (int pe = pe_lo; pe <= pe_hi; pe++)
        for (int sd = sd_lo; sd <= sd_hi; sd++) {
            ChmKey k = a.key;
            k.cut = cut; k.read = rd; k.period = pe; k.seed = sd;
            int mm = m;
            for (int t = 0; t < m; t++) { P2[t] = kpt[t]; C2[t] = cipher_indices[t]; }
            switch (a.spec.kind) {
            case CHM_KIND_VIG_PRE:   for (int t = 0; t < m; t++) P2[t] = (kpt[t] + k.kw[t % k.nkw]) % 26; break;
            case CHM_KIND_VIG_POST:  for (int t = 0; t < m; t++) C2[t] = ((cipher_indices[t] - k.kw[t % k.nkw]) % 26 + 26) % 26; break;
            case CHM_KIND_PROG_POST: for (int t = 0; t < m; t++) C2[t] = ((cipher_indices[t] - t) % 26 + 26) % 26; break;
            case CHM_KIND_OFB:
                for (int t = 0; t < m; t++) C2[t] = ((cipher_indices[t] - kpt[t]) % 26 + 26) % 26;   // K_t
                P2[0] = sd;
                for (int t = 1; t < m; t++) P2[t] = C2[t - 1];
                break;
            default: break;
            }
            static int solL[CHV_MAX_SOL][26], solR[CHV_MAX_SOL][26];
            int ns = (a.spec.kind == CHM_KIND_SINGLE) ? kpa_single(P2, C2, mm, &nodes, solL, solR)
                                                      : kpa_two(&plain, &k, P2, C2, mm, &nodes, solL, solR);
            for (int u = 0; u < ns; u++) {
                memcpy(k.left, solL[u], sizeof k.left); memcpy(k.right, solR[u], sizeof k.right);
                nconsistent++;
                chm_decrypt(&a.spec, &k, cipher_indices, cipher_len, dec);
                double sc = ngram_score(dec, cipher_len, shared->ngram_data, cfg->ngram_size);
                if (sc > best) { best = sc; bestk = k; }
            }
        }
        printf("\nchaovariant %s: KPA from a %d-letter crib prefix, %ld nodes, %d consistent key(s) (n-gram ranked)\n",
            CHM_VARIANTS[a.variant].name, m, nodes, nconsistent);
        if (nconsistent > 0) {
            static int pt[MAX_CIPHER_LENGTH];
            chm_decrypt(&a.spec, &bestk, cipher_indices, cipher_len, pt);
            chv_emit(cfg, shared, &a, &bestk, cipher_indices, pt, best, cribtext_str, "known-plaintext", result);
            return;
        }
        printf("chaovariant: no consistent key from the crib (node cap / contradiction); falling back to the blind anneal\n");
    }
    // Blind: unknown keyed parameters default to Byrne-like values (pin them with the flags).
    if ((need & CHM_NEED_CUT) && a.key.cut <= 0) a.key.cut = 13;
    if ((need & CHM_NEED_READ) && a.key.read < 0) a.key.read = 0;
    if ((need & CHM_NEED_PERIOD) && a.key.period <= 0) a.key.period = 10;
    if ((need & CHM_NEED_SEED) && a.key.seed < 0) a.key.seed = 0;
    if (cfg->verbose)
        printf("\nchaovariant %s: blind n-gram anneal over the starting alphabets (a NEEDLE -- documented limitation)\n",
            CHM_VARIANTS[a.variant].name);
    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str, cipher_indices, cipher_len,
        crib_indices, crib_positions, n_cribs);
    ctx.model_scratch = &a;
    ctx.result = result;
    run_solver(&CHAOVARIANT_MODEL, &ctx);
}
