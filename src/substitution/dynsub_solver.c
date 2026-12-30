#include "dynsub_solver.h"
#include "dynsub.h"
#include "keyed_alpha.h"
#include "engine.h"
#include "scoring.h"

// =====================================================================
//  Dynamic Substitution (TYPE dynsub) -- Ritter's self-shuffling table
// =====================================================================
//
// Key: the starting table T0 (the keyed alphabet of the ALPHABET keyword) and the cycling
// CONFUSION keyword (period L). See dynsub.h for the structure. Three modes:
//
//  1. KNOWN KEY (-plaintextkeyword = alphabet keyword, -dynconfusion = confusion word): a
//     deterministic decrypt (a single SWEEP cell).
//  2. KNOWN PLAINTEXT with the confusion word known (-crib prefix from position 0 +
//     -dynconfusion): every swap position is then known (the plaintext letter is), so each crib
//     pair pins one STARTING slot, T0[orig_t(p_t)] = c_t with orig_t tracking which starting slot
//     sits at each table position -- a linear constructive walk (dfs() with no branching). The
//     untouched slots complete by the keyed-alphabet ascending-tail rule and get an n-gram refine
//     with the crib-pinned slots held fixed (the engine anneal over the unpinned slots).
//  3. BLIND / crib-steered: anneal T0 (variable-length keyed alphabet) + the confusion letters per
//     period, n-gram (+ -crib) scored. FINDING: despite the self-modifying table this is NOT a
//     needle -- a wrong starting slot's letter is carried around by the swaps but only misdecodes
//     where it is looked up, so errors stay LOCAL and the landscape is smooth. Blind recovers
//     ~94-97% @200 letters (rare-letter slots / a confusion letter or two off, e.g. SHUPPLE for
//     SHUFFLE), and a crib prefix lifts it to ~100% without any constructive search. (A DFS over
//     unknown confusion letters was tried and dropped: it hit a 20M-node cap with no gain.)

#define DYN_DEFAULT_MAXL   8
#define DYN_MAX_SOLUTIONS  256
#define DYN_NODE_CAP       20000000L
#define DYN_P_TABLE_MOVE   0.6

typedef struct {
    int n;
    int minL, maxL;
    bool conf_pinned; int conf_user[MAX_CYCLEWORD_LEN], conf_user_len;
    bool table_pinned; int table_user[26];
    // Refine mode (after KPA): slot pins.
    bool refine;
    int  pin_slot[26];                // value pinned at a starting slot, or -1
    int  refine_conf[MAX_CYCLEWORD_LEN], refine_L;
    int  kmin, kmax;
} DynScratch;

// ---------------------------------------------------------------------------------
//  Constructive known-plaintext reconstruction
// ---------------------------------------------------------------------------------

typedef struct {
    const int *pt, *ct;
    int m, L;
    int slotval[26], valslot[26], orig[26], conf[MAX_CYCLEWORD_LEN];
    long nodes;
    int nsol;
    int sol_slot[DYN_MAX_SOLUTIONS][26], sol_conf[DYN_MAX_SOLUTIONS][MAX_CYCLEWORD_LEN];
} Dfs;

static void dfs(Dfs *d, int t) {
    if (d->nodes++ > DYN_NODE_CAP || d->nsol >= DYN_MAX_SOLUTIONS) return;
    if (t == d->m) {
        memcpy(d->sol_slot[d->nsol], d->slotval, sizeof d->slotval);
        memcpy(d->sol_conf[d->nsol], d->conf, sizeof(int) * (size_t) d->L);
        d->nsol++;
        return;
    }
    int p = d->pt[t], c = d->ct[t], s = d->orig[p], r = t % d->L;
    bool assigned = false;
    if (d->slotval[s] < 0) {
        if (d->valslot[c] >= 0) return;               // letter already in another slot
        d->slotval[s] = c; d->valslot[c] = s; assigned = true;
    } else if (d->slotval[s] != c) return;            // slot holds another letter
    int jlo = 0, jhi = 25;
    bool branch = (d->conf[r] < 0);
    if (!branch) jlo = jhi = d->conf[r];
    for (int j = jlo; j <= jhi; j++) {
        if (branch) d->conf[r] = j;
        int a = d->orig[p]; d->orig[p] = d->orig[j]; d->orig[j] = a;
        dfs(d, t + 1);
        a = d->orig[p]; d->orig[p] = d->orig[j]; d->orig[j] = a;
        if (d->nsol >= DYN_MAX_SOLUTIONS || d->nodes > DYN_NODE_CAP) break;
    }
    if (branch) d->conf[r] = -1;
    if (assigned) { d->valslot[c] = -1; d->slotval[s] = -1; }
}

// Ascending-tail completion of a partial starting table (keyed alphabets end in ascending order).
static void complete_table(const int slotval[26], int T0[26]) {
    int used[26] = {0};
    for (int s = 0; s < 26; s++) if (slotval[s] >= 0) used[slotval[s]] = 1;
    int v = 0;
    for (int s = 0; s < 26; s++) {
        if (slotval[s] >= 0) { T0[s] = slotval[s]; continue; }
        while (used[v]) v++;
        T0[s] = v; used[v] = 1;
    }
}

// ---------------------------------------------------------------------------------
//  Engine model (blind anneal / known-key sweep / post-KPA refine)
// ---------------------------------------------------------------------------------

static int dyn_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    const DynScratch *a = (const DynScratch *) ctx->model_scratch;
    int c = 0;
    if (a->refine) { out[0].period = a->refine_L; out[0].j = out[0].k = 0; out[0].aux[0] = out[0].aux[1] = 0; return 1; }
    for (int L = a->minL; L <= a->maxL && c < cap; L++) {
        out[c].period = L; out[c].j = out[c].k = 0; out[c].aux[0] = out[c].aux[1] = 0; c++;
    }
    return c;
}

static int dyn_key_len(const SolverCtx *ctx, const SolverConfig *cc) {
    (void) cc;
    const DynScratch *a = (const DynScratch *) ctx->model_scratch;
    return (a->conf_pinned && a->table_pinned && !a->refine) ? 0 : 1;   // fully pinned => SWEEP
}

static void dyn_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    const DynScratch *a = (const DynScratch *) ctx->model_scratch;
    int L = cc->period;
    st->aux[0] = L;
    if (a->refine) {
        int used[26] = {0}, free_v[26], nf = 0;
        for (int s = 0; s < 26; s++) if (a->pin_slot[s] >= 0) used[a->pin_slot[s]] = 1;
        for (int v = 0; v < 26; v++) if (!used[v]) free_v[nf++] = v;
        for (int i = nf - 1; i > 0; i--) { int j = rand_int(0, i + 1), t = free_v[i]; free_v[i] = free_v[j]; free_v[j] = t; }
        int k = 0;
        for (int s = 0; s < 26; s++) st->pt_keyword[s] = a->pin_slot[s] >= 0 ? a->pin_slot[s] : free_v[k++];
        for (int r = 0; r < L; r++) st->cycleword[r] = a->refine_conf[r];
        st->key_len = 0;
        return;
    }
    if (a->table_pinned) { memcpy(st->pt_keyword, a->table_user, sizeof a->table_user); st->aux[1] = 0; }
    else { st->aux[1] = a->kmin + rand_int(0, a->kmax - a->kmin + 1); ka_random(st->pt_keyword, 26, st->aux[1]); }
    for (int r = 0; r < L; r++)
        st->cycleword[r] = a->conf_pinned ? a->conf_user[r % a->conf_user_len] : rand_int(0, 26);
    st->key_len = 0;
}

static void dyn_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) cc; (void) fp;
    const DynScratch *a = (const DynScratch *) ctx->model_scratch;
    int L = st->aux[0];
    if (a->refine) {                                 // swap the values of two unpinned slots
        int fs[26], nf = 0;
        for (int s = 0; s < 26; s++) if (a->pin_slot[s] < 0) fs[nf++] = s;
        if (nf < 2) return;
        int i = fs[rand_int(0, nf)], j = fs[rand_int(0, nf)];
        int t = st->pt_keyword[i]; st->pt_keyword[i] = st->pt_keyword[j]; st->pt_keyword[j] = t;
        return;
    }
    bool can_t = !a->table_pinned, can_c = !a->conf_pinned;
    if (can_t && (!can_c || frand() < DYN_P_TABLE_MOVE))
        ka_perturb(st->pt_keyword, 26, &st->aux[1], a->kmin, a->kmax);
    else if (can_c) {
        int r = rand_int(0, L), cur = st->cycleword[r], nv;
        do { nv = rand_int(0, 26); } while (nv == cur);
        st->cycleword[r] = nv;
    }
}

static void dyn_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    memcpy(dst->pt_keyword, src->pt_keyword, sizeof src->pt_keyword);
    for (int r = 0; r < src->aux[0]; r++) dst->cycleword[r] = src->cycleword[r];
    dst->aux[0] = src->aux[0]; dst->aux[1] = src->aux[1]; dst->key_len = 0;
}

static void dyn_decrypt_hook(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st,
                             int *out, double *score_adjust) {
    (void) cc;
    dynsub_decrypt(ctx->cipher, ctx->cipher_len, st->pt_keyword, st->cycleword, st->aux[0], out);
    *score_adjust = 0.0;
}

static void dyn_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                       double score, int *decrypted) {
    (void) cc;
    ColossusConfig *cfg = ctx->cfg;
    int n = ctx->cipher_len, L = st->aux[0];
    char table[27], conf[MAX_CYCLEWORD_LEN + 1];
    for (int s = 0; s < 26; s++) table[s] = (char) ('A' + st->pt_keyword[s]);
    table[26] = '\0';
    for (int r = 0; r < L; r++) conf[r] = (char) ('A' + st->cycleword[r]);
    conf[L] = '\0';
    int n_words = 0;
    static _Thread_local char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(decrypted[i]);
    pts[n] = '\0';
    if (cfg->dictionary_present && ctx->shared->dict != NULL)
        n_words = find_dictionary_words(pts, ctx->shared->dict, ctx->shared->n_dict_words,
                                        ctx->shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | table=%s | confusion=%s (L=%d)\n", score, n_words, table, conf, L);
    print_text(ctx->cipher, n);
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
        ctx->result->cycleword_len = L;
        vec_copy(decrypted, ctx->result->decrypted, n);
        ctx->result->decrypted_len = n;
    }
    if (cfg->dictionary_present)
        printf(">>> %.2f, %d, %d, table=%s, confusion=%s, ", score, n_words, cfg->cipher_type, table, conf);
    else
        printf(">>> %.2f, %d, table=%s, confusion=%s, ", score, cfg->cipher_type, table, conf);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text(ctx->cipher, n);
    printf(", ");
    print_text(decrypted, n);
    printf("\n");
}

static const CipherModel DYNSUB_MODEL = {
    .name = "dynsub", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = dyn_enumerate, .key_len = dyn_key_len,
    .seed = dyn_seed, .perturb = dyn_perturb, .copy_state = dyn_copy,
    .decrypt = dyn_decrypt_hook, .report = dyn_report,
};

// ---------------------------------------------------------------------------------
//  Entry point
// ---------------------------------------------------------------------------------

void solve_dynsub(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    if (g_alpha != ALPHABET_SIZE) { printf("\n\nERROR: dynsub needs the 26-letter alphabet.\n\n"); return; }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) {
            printf("\n\nERROR: dynsub ciphertext must be solid letters (bad symbol at %d).\n\n", i);
            return;
        }
    static DynScratch a;
    memset(&a, 0, sizeof a);
    a.n = cipher_len;
    a.kmin = cfg->min_keyword_len > 0 ? cfg->min_keyword_len : 1;
    a.kmax = cfg->plaintext_max_keyword_len > a.kmin ? cfg->plaintext_max_keyword_len : a.kmin;
    if (a.kmax > 26) a.kmax = 26;
    if (cfg->dyn_confusion_present) {
        a.conf_pinned = true;
        for (const char *p = cfg->dyn_confusion; *p && a.conf_user_len < MAX_CYCLEWORD_LEN; p++)
            if (isalpha((unsigned char) *p)) a.conf_user[a.conf_user_len++] = toupper((unsigned char) *p) - 'A';
        a.minL = a.maxL = a.conf_user_len;
    } else if (cfg->cycleword_len_present) {
        a.minL = a.maxL = cfg->cycleword_len;
    } else {
        a.minL = 1;
        a.maxL = cfg->max_cycleword_len < DYN_DEFAULT_MAXL ? cfg->max_cycleword_len : DYN_DEFAULT_MAXL;
    }
    if (a.maxL > MAX_CYCLEWORD_LEN) a.maxL = MAX_CYCLEWORD_LEN;
    if (a.minL < 1) a.minL = 1;
    if (cfg->user_plaintext_keyword_present) {
        a.table_pinned = true;
        ka_from_string(cfg->user_plaintext_keyword, a.table_user, 26);
    }

    // KPA: a crib prefix from position 0.
    int m = 0;
    if (n_cribs > 0) {
        static int pos_pt[MAX_CIPHER_LENGTH];
        for (int i = 0; i < cipher_len; i++) pos_pt[i] = -1;
        for (int i = 0; i < n_cribs; i++) if (crib_positions[i] >= 0 && crib_positions[i] < cipher_len) pos_pt[crib_positions[i]] = crib_indices[i];
        while (m < cipher_len && pos_pt[m] >= 0) m++;
        // The linear walk needs the confusion word; with it unknown the crib-steered anneal below
        // already wins (the landscape is smooth -- see the header), so no DFS over the confusion.
        if (m >= 8 && a.conf_pinned && !a.table_pinned) {
            static Dfs d;
            static int bestT[26], bestConf[MAX_CYCLEWORD_LEN], bestSlot[26];
            double best = -1e300; int bestL = 0; long total_nodes = 0; int total_sol = 0;
            static int dec[MAX_CIPHER_LENGTH];
            for (int L = a.minL; L <= a.maxL; L++) {
                memset(&d, 0, sizeof d);
                d.pt = pos_pt; d.ct = cipher_indices; d.m = m; d.L = L;
                for (int s = 0; s < 26; s++) { d.slotval[s] = -1; d.valslot[s] = -1; d.orig[s] = s; }
                for (int r = 0; r < L; r++) d.conf[r] = a.conf_pinned ? a.conf_user[r] : -1;
                if (a.table_pinned) for (int s = 0; s < 26; s++) { d.slotval[s] = a.table_user[s]; d.valslot[a.table_user[s]] = s; }
                dfs(&d, 0);
                total_nodes += d.nodes; total_sol += d.nsol;
                for (int k = 0; k < d.nsol; k++) {
                    int T0[26], conf[MAX_CYCLEWORD_LEN];
                    complete_table(d.sol_slot[k], T0);
                    for (int r = 0; r < L; r++) conf[r] = d.sol_conf[k][r] >= 0 ? d.sol_conf[k][r] : 0;
                    dynsub_decrypt(cipher_indices, cipher_len, T0, conf, L, dec);
                    double sc = ngram_score(dec, cipher_len, shared->ngram_data, cfg->ngram_size);
                    if (sc > best) {
                        best = sc; bestL = L;
                        memcpy(bestT, T0, sizeof T0); memcpy(bestSlot, d.sol_slot[k], sizeof bestSlot);
                        memcpy(bestConf, conf, sizeof(int) * (size_t) L);
                    }
                }
            }
            printf("\ndynsub KPA: %d-letter crib prefix, L %d..%d, %ld nodes, %d consistent key(s)%s\n",
                m, a.minL, a.maxL, total_nodes, total_sol, total_nodes > DYN_NODE_CAP ? " (node cap hit)" : "");
            if (bestL > 0) {
                int pinned = 0;
                for (int s = 0; s < 26; s++) { a.pin_slot[s] = bestSlot[s]; if (bestSlot[s] >= 0) pinned++; }
                a.refine = true; a.refine_L = bestL;
                memcpy(a.refine_conf, bestConf, sizeof(int) * (size_t) bestL);
                printf("dynsub KPA: best L=%d, %d of 26 starting slots pinned by the crib; n-gram refine of the rest\n", bestL, pinned);
                if (pinned >= 25) {                  // nothing left to search: decrypt directly
                    a.table_pinned = a.conf_pinned = true;
                    memcpy(a.table_user, bestT, sizeof bestT);
                    a.conf_user_len = bestL; memcpy(a.conf_user, bestConf, sizeof(int) * (size_t) bestL);
                    a.minL = a.maxL = bestL; a.refine = false;
                }
            }
        }
    }

    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str,
        cipher_indices, cipher_len, crib_indices, crib_positions, n_cribs);
    ctx.model_scratch = &a;
    ctx.result = result;
    run_solver(&DYNSUB_MODEL, &ctx);
}
