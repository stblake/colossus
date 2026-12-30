#include "rotormachine_solver.h"
#include "rotormachine.h"
#include "engine.h"
#include "scoring.h"
#include <pthread.h>

// =====================================================================
//  Rotor / pin-and-lug machines (TYPE rotormachine) -- see rotormachine.h
// =====================================================================
//
// Keys come from a -machinekey file of "name=value" lines using the cipher generator's field names:
//   typex : rotors=W<S,W<S,W<S,W<S,W<S  reversed=NNYNY  rings=1-2-3-4-5  positions=QWERT
//           reflector=AN BC ...  plugboard=<26 letters>
//   m209  : pins=<six groups>  lugs=0-4 0-5*4 ...  positions=AAAAAA
//   sigaba: key=0R1N...01234  model=889|2900
//
//  * Known key: deterministic decrypt (all three).
//  * typex -typexsearch: the wirings / reflector / plugboard / rings known, the 26^5 start positions
//    searched (threaded): the index of coincidence of each decrypt screens (top 64), the n-gram
//    ranks. (The generator randomises the WIRINGS themselves, so ciphertext-only Typex without them
//    is out of reach -- the documented limitation.)
//  * m209 KNOWN PLAINTEXT (a -crib prefix): C = (kicks - 1 - P) mod 26 gives every crib position's
//    kick count mod 26. The start positions are absorbed into rotations of the pin patterns, so the
//    unknowns are the 131 pins + the 27 bars' lug types; anneal them (pin flips, bar retypes) to
//    match the known kick counts (+ the n-gram of the whole decrypt) -- Lasry's M-209 known-plaintext
//    hill-climb in its simplest form. Blind (no crib) the same model is n-gram only: a documented
//    limitation (Lasry's ciphertext-only attack needs ~1000+ letters and refined scoring).
//  * sigaba: known key only (documented limitation).

#define RM_TOPK 64
#define M209_PINS 131
static const int M209_OFF[6] = { 0, 26, 51, 74, 95, 114 };

typedef struct {
    int variant, n;
    TypexKey tx;
    M209Key m209;
    SigabaKey sg;
    const int *crib_k; int km;        // m209 KPA: known kick counts mod 26 at 0..km-1
} RmScratch;

// ---------------------------------------------------------------- key file
static int read_key_file(const char *file, char vals[][1024], const char *const names[], int nn) {
    FILE *fp = fopen(file, "r");
    if (!fp) return -1;
    char line[2048];
    for (int i = 0; i < nn; i++) vals[i][0] = 0;
    while (fgets(line, sizeof line, fp)) {
        char *eq = strchr(line, '=');
        if (!eq) continue;
        *eq = 0;
        char *name = line, *val = eq + 1;
        while (*name == ' ') name++;
        for (char *e = name + strlen(name) - 1; e >= name && isspace((unsigned char) *e); e--) *e = 0;
        val[strcspn(val, "\r\n")] = 0;
        for (int i = 0; i < nn; i++) if (!strcmp(name, names[i])) snprintf(vals[i], 1024, "%s", val);
    }
    fclose(fp);
    return 0;
}

// ---------------------------------------------------------------- emit
static void emit(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *cipher, int n,
                 const int *pt, double score, const char *keystr, SolveResult *result) {
    int n_words = 0;
    static char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(pt[i]);
    pts[n] = 0;
    if (cfg->dictionary_present && shared->dict != NULL)
        n_words = find_dictionary_words(pts, shared->dict, shared->n_dict_words, shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | %s\n", score, n_words, keystr);
    print_text((int *) cipher, n); printf("\n");
    print_text((int *) pt, n); printf("\n");
    print_solution_check((int *) pt, n);
    print_spaces_line(g_spaces_table, (int *) pt, n);
    printf("%s\n", cribtext);
    if (result) {
        result->solved = true; result->cipher_type = cfg->cipher_type; result->score = score;
        result->n_words = n_words; vec_copy((int *) pt, result->decrypted, n); result->decrypted_len = n;
    }
    if (cfg->dictionary_present) printf(">>> %.2f, %d, %d, %s, ", score, n_words, cfg->cipher_type, keystr);
    else                         printf(">>> %.2f, %d, %s, ", score, cfg->cipher_type, keystr);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text((int *) cipher, n); printf(", "); print_text((int *) pt, n); printf("\n");
}

// ---------------------------------------------------------------- typex position search
typedef struct { TypexKey base; const int *c; int n; int lo, hi; double sc[RM_TOPK]; int code[RM_TOPK]; int nk; } TxJob;

static double ioc26(const int *t, int n) {
    int h[26] = {0}; for (int i = 0; i < n; i++) h[t[i]]++;
    long s = 0; for (int x = 0; x < 26; x++) s += (long) h[x] * (h[x] - 1);
    return (double) s / ((double) n * (n - 1));
}

static void *tx_worker(void *arg) {
    TxJob *j = (TxJob *) arg;
    TypexKey k = j->base;
    static _Thread_local int out[MAX_CIPHER_LENGTH];
    for (int code = j->lo; code < j->hi; code++) {
        int x = code;
        for (int i = 4; i >= 0; i--) { k.pos[i] = x % 26; x /= 26; }
        typex_run(&k, j->c, j->n, out);
        double sc = ioc26(out, j->n);
        if (j->nk < RM_TOPK) { j->sc[j->nk] = sc; j->code[j->nk++] = code; continue; }
        int w = 0; for (int i = 1; i < RM_TOPK; i++) if (j->sc[i] < j->sc[w]) w = i;
        if (sc > j->sc[w]) { j->sc[w] = sc; j->code[w] = code; }
    }
    return NULL;
}

static void typex_search(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *c, int n,
                         TypexKey *k, SolveResult *result) {
    int T = cfg->n_threads > 1 ? cfg->n_threads : 1; if (T > 64) T = 64;
    static TxJob jobs[64]; pthread_t th[64];
    int total = 26 * 26 * 26 * 26 * 26;
    for (int t = 0; t < T; t++) {
        memset(&jobs[t], 0, sizeof jobs[t]);
        jobs[t].base = *k; jobs[t].c = c; jobs[t].n = n;
        jobs[t].lo = (int) ((long) total * t / T); jobs[t].hi = (int) ((long) total * (t + 1) / T);
        pthread_create(&th[t], NULL, tx_worker, &jobs[t]);
    }
    for (int t = 0; t < T; t++) pthread_join(th[t], NULL);
    static int out[MAX_CIPHER_LENGTH], best_pt[MAX_CIPHER_LENGTH];
    double best = -1e300; int bcode = 0;
    for (int t = 0; t < T; t++) for (int i = 0; i < jobs[t].nk; i++) {
        TypexKey kk = *k; int x = jobs[t].code[i];
        for (int q = 4; q >= 0; q--) { kk.pos[q] = x % 26; x /= 26; }
        typex_run(&kk, c, n, out);
        double sc = ngram_score(out, n, shared->ngram_data, cfg->ngram_size);
        if (sc > best) { best = sc; bcode = jobs[t].code[i]; memcpy(best_pt, out, sizeof(int) * (size_t) n); }
    }
    char pos[6]; int x = bcode;
    for (int q = 4; q >= 0; q--) { pos[q] = (char) ('A' + x % 26); x /= 26; }
    pos[5] = 0;
    printf("\nrotormachine typex: searched 26^5 start positions on %d thread(s) (IoC screen, n-gram rank)\n", T);
    char ks[64]; snprintf(ks, sizeof ks, "variant=typex positions=%s", pos);
    emit(cfg, shared, cribtext, c, n, best_pt, best, ks, result);
}

// ---------------------------------------------------------------- M-209 anneal (KPA / blind)
static void m209_from_state(const SolverState *st, M209Key *k) {
    memset(k, 0, sizeof *k);
    for (int w = 0; w < 6; w++) for (int q = 0; q < M209_LEN[w]; q++) k->pins[w][q] = st->key[M209_OFF[w] + q];
    for (int b = 0; b < 27; b++) {
        int ty = st->cycleword[b], L = 0;
        if (ty >= 1 && ty <= 6) k->bars[b][L++] = ty - 1;
        else if (ty >= 7) {                      // pairs (i<j), 15 of them
            int idx = ty - 7, i = 0, j;
            for (i = 0; i < 5; i++) { int cnt = 5 - i; if (idx < cnt) break; idx -= cnt; }
            j = i + 1 + idx;
            k->bars[b][L++] = i; k->bars[b][L++] = j;
        }
        k->barlen[b] = L;
    }
    k->nbars = 27;
}

static int mz_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    (void) ctx; if (cap < 1) return 0; memset(&out[0], 0, sizeof out[0]); return 1;
}
static void mz_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    (void) ctx; (void) cc;
    for (int i = 0; i < M209_PINS; i++) st->key[i] = rand_int(0, 2);
    for (int b = 0; b < 27; b++) st->cycleword[b] = (frand() < 0.75) ? 1 + rand_int(0, 6) : 7 + rand_int(0, 15);
    st->key_len = M209_PINS;
}
static void mz_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) ctx; (void) cc; (void) fp;
    if (frand() < 0.7) { int i = rand_int(0, M209_PINS); st->key[i] ^= 1; }
    else { int b = rand_int(0, 27); st->cycleword[b] = (frand() < 0.75) ? 1 + rand_int(0, 6) : 7 + rand_int(0, 15); }
}
static void mz_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    memcpy(dst->key, src->key, sizeof(int) * M209_PINS);
    memcpy(dst->cycleword, src->cycleword, sizeof(int) * 27);
    dst->key_len = M209_PINS;
}
static void mz_decrypt(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, int *out, double *adj) {
    (void) cc;
    const RmScratch *a = (const RmScratch *) ctx->model_scratch;
    M209Key k; m209_from_state(st, &k);
    static _Thread_local int kicks[MAX_CIPHER_LENGTH];
    m209_kicks(&k, ctx->cipher_len, kicks);
    for (int t = 0; t < ctx->cipher_len; t++) out[t] = ((kicks[t] - 1 - ctx->cipher[t]) % 26 + 52) % 26;
    *adj = 0;
    if (a->km > 0) {
        // Known plaintext: a GRADED kick-count error (Lasry's displacement-error idea), not 0/1
        // matches -- the known count is k or k + 26 (0..27 kicks), take the nearer; exact matches add
        // a bonus. The graded term gives the pins / lugs anneal a gradient a match count lacks.
        double err = 0; int match = 0;
        for (int t = 0; t < a->km; t++) {
            int k = a->crib_k[t], d1 = abs(kicks[t] - k), d2 = abs(kicks[t] - (k + 26));
            int d = d1 < d2 ? d1 : d2;
            err += d; match += (d == 0);
        }
        *adj = 10.0 * match / a->km - 2.0 * err / a->km;
    }
}
static void mz_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st, double score, int *dec) {
    (void) cc;
    M209Key k; m209_from_state(st, &k);
    char pins[200]; int w = 0;
    static const char *W[6] = { "ABCDEFGHIJKLMNOPQRSTUVWXYZ", "ABCDEFGHIJKLMNOPQRSTUVXYZ", "ABCDEFGHIJKLMNOPQRSTUVX",
                                "ABCDEFGHIJKLMNOPQRSTU", "ABCDEFGHIJKLMNOPQRS", "ABCDEFGHIJKLMNOPQ" };
    for (int i = 0; i < 6; i++) {
        if (i) pins[w++] = ' ';
        int any = 0;
        for (int q = 0; q < M209_LEN[i]; q++) if (k.pins[i][q]) { pins[w++] = W[i][q]; any = 1; }
        if (!any) pins[w++] = '-';
    }
    pins[w] = 0;
    char ks[320]; snprintf(ks, sizeof ks, "variant=m209 pins=%s (positions AAAAAA: absorbed)", pins);
    emit(ctx->cfg, ctx->shared, ctx->cribtext, ctx->cipher, ctx->cipher_len, dec, score, ks, ctx->result);
}
static const CipherModel M209_MODEL = {
    .name = "m209", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = mz_enumerate, .key_len = NULL, .seed = mz_seed, .perturb = mz_perturb,
    .copy_state = mz_copy, .decrypt = mz_decrypt, .report = mz_report,
};

// ---------------------------------------------------------------- entry
void solve_rotormachine(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    int v = cfg->rm_variant;
    if (v < 0) { printf("\n\nERROR: -type rotormachine needs -rmvariant typex|m209|sigaba.\n\n"); return; }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) { printf("\n\nERROR: rotormachine ciphertext must be solid letters.\n\n"); return; }
    static RmScratch a;
    memset(&a, 0, sizeof a);
    a.variant = v; a.n = cipher_len;
    static int pt[MAX_CIPHER_LENGTH];
    bool have_key = cfg->rm_keyfile[0] != 0;
    static char vals[8][1024];
    if (v == RM_TYPEX) {
        static const char *const names[] = { "rotors", "reversed", "rings", "positions", "reflector", "plugboard" };
        if (!have_key || read_key_file(cfg->rm_keyfile, vals, names, 6) != 0 ||
            typex_parse(&a.tx, vals[0], vals[1], vals[2], vals[3][0] ? vals[3] : "AAAAA", vals[4], vals[5]) != 0) {
            printf("\n\nERROR: typex needs -machinekey <file> (rotors= reversed= rings= positions= reflector= plugboard=).\n\n");
            return;
        }
        if (cfg->rm_typexsearch) { typex_search(cfg, shared, cribtext_str, cipher_indices, cipher_len, &a.tx, result); return; }
        typex_run(&a.tx, cipher_indices, cipher_len, pt);
        emit(cfg, shared, cribtext_str, cipher_indices, cipher_len, pt, ngram_score(pt, cipher_len, shared->ngram_data, cfg->ngram_size), "variant=typex (known key)", result);
        return;
    }
    if (v == RM_SIGABA) {
        static const char *const names[] = { "key", "model" };
        if (!have_key || read_key_file(cfg->rm_keyfile, vals, names, 2) != 0 ||
            sigaba_parse(&a.sg, vals[0], atoi(vals[1][0] ? vals[1] : "889")) != 0) {
            printf("\n\nERROR: sigaba needs -machinekey <file> (key=0R1N... model=889|2900); ciphertext-only SIGABA is not offered.\n\n");
            return;
        }
        sigaba_run(&a.sg, cipher_indices, cipher_len, pt, 1);
        emit(cfg, shared, cribtext_str, cipher_indices, cipher_len, pt, ngram_score(pt, cipher_len, shared->ngram_data, cfg->ngram_size), "variant=sigaba (known key)", result);
        return;
    }
    // M-209
    if (have_key) {
        static const char *const names[] = { "pins", "lugs", "positions" };
        if (read_key_file(cfg->rm_keyfile, vals, names, 3) != 0 || m209_parse(&a.m209, vals[0], vals[1], vals[2]) != 0) {
            printf("\n\nERROR: bad m209 -machinekey (pins= lugs= positions=).\n\n");
            return;
        }
        m209_run(&a.m209, cipher_indices, cipher_len, pt);
        emit(cfg, shared, cribtext_str, cipher_indices, cipher_len, pt, ngram_score(pt, cipher_len, shared->ngram_data, cfg->ngram_size), "variant=m209 (known key)", result);
        return;
    }
    static int crib_k[MAX_CIPHER_LENGTH];
    if (n_cribs > 0) {
        static int pos_pt[MAX_CIPHER_LENGTH];
        for (int i = 0; i < cipher_len; i++) pos_pt[i] = -1;
        for (int i = 0; i < n_cribs; i++) if (crib_positions[i] >= 0 && crib_positions[i] < cipher_len) pos_pt[crib_positions[i]] = crib_indices[i];
        while (a.km < cipher_len && pos_pt[a.km] >= 0) { crib_k[a.km] = (cipher_indices[a.km] + 1 + pos_pt[a.km]) % 26; a.km++; }
    }
    a.crib_k = crib_k;
    printf("\nrotormachine m209: %s (pins + lugs annealed, start positions absorbed)\n",
        a.km > 0 ? "known-plaintext kick-count matching" : "BLIND n-gram anneal (a documented limitation)");
    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str, cipher_indices, cipher_len, crib_indices, crib_positions, 0);
    ctx.model_scratch = &a;
    ctx.result = result;
    run_solver(&M209_MODEL, &ctx);
}
