#include "keystream_solver.h"
#include "keystream.h"
#include "engine.h"
#include "scoring.h"
#include <pthread.h>

// =====================================================================
//  Additive keystream ciphers (TYPE keystream) -- see keystream.h
// =====================================================================
//
// -ksvariant picks one; each has a small or structured key space, so the attacks are exhaustive or
// constructive (the "needle" rule), not local search:
//
//  * transcendental: EXHAUSTIVE over {pi, e} x every digit offset x {Vigenere, Beaufort, Variant}
//    (~6e4 decrypts). -transdigits <file> loads replacement digit strings (lines "pi <digits>" /
//    "e <digits>") -- needed to match the cipher generator's own e ciphertexts, whose embedded e
//    string is corrupt from digit 158 (see tests/test_keystream.c).
//  * lcg: needs a crib prefix (>= 4 letters; the keystream K_t = C_t - P_t is then known). For the
//    modulus m (-lcgmod, default 10000) enumerate the multiplier a = 1 + 20j (the generator's Hull-
//    Dobell family), the first state x1 in the residue class of K_0 mod 26 and the second x2 in the
//    class of K_1 -- then c = x2 - a x1 and every later K_t is a check. ~m^3/(20*26^2) work, so
//    m = 1e4 is seconds and 1e5 is minutes; 1e6, and blind recovery, are documented limitations.
//  * lagfib: the larger Fibonacci lag equals the primer length L, so past position L the plaintext
//    follows from the first L plaintext letters alone (p_t = c_t - p_{t-l1} - p_{t-L}) -- the primer
//    drops out. Lags (1,2) (2,3) (3,5): EXHAUSTIVE over the 26^L leading plaintexts (exact). Lags
//    (5,8) (8,13): a crib covering the first L letters decrypts EXACTLY; blind, a beam over the
//    leading plaintext is a documented LIMITATION -- the start of the text is too short to rank
//    (the beam loses the true prefix even at L = 5, where the exhaustive search succeeds). A primer
//    anneal / primer beam fail worse: early letters depend on SUMS of primer letters (26-fold ties).
//  * rule30: a DICTIONARY attack over the keyword (-keywordfile, else the loaded dictionary) x every
//    warm-up start 0..-r30maxstart (default 500). The start only shifts the centre-column window,
//    so each keyword is evolved ONCE; threaded (-nthreads). With a crib the keystream must match.

#define KS_KEEP 512      // top candidates kept by the cheap prefix screen
#define KS_PREFIX 60     // prefix letters scored by monograms (24 let chance winners through among ~1e7)

typedef struct { double sc; int a, b, c, d; long l1, l2; char word[32]; } KsCand;
typedef struct { KsCand v[KS_KEEP]; int n; } KsTop;

static void top_add(KsTop *t, const KsCand *c) {
    if (t->n < KS_KEEP) { t->v[t->n++] = *c; return; }
    int w = 0;
    for (int i = 1; i < KS_KEEP; i++) if (t->v[i].sc < t->v[w].sc) w = i;
    if (c->sc > t->v[w].sc) t->v[w] = *c;
}


static void ks_emit(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *cipher,
                    int n, const int *pt, double score, const char *keystr, SolveResult *result) {
    int n_words = 0;
    static char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(pt[i]);
    pts[n] = 0;
    if (cfg->dictionary_present && shared->dict != NULL)
        n_words = find_dictionary_words(pts, shared->dict, shared->n_dict_words, shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | %s\n", score, n_words, keystr);
    print_text((int *) cipher, n);
    printf("\n");
    print_text((int *) pt, n);
    printf("\n");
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
    print_text((int *) cipher, n);
    printf(", ");
    print_text((int *) pt, n);
    printf("\n");
}

static const char *FAMN[3] = { "vigenere", "beaufort", "variant" };

// ---------------------------------------------------------------------------------
//  transcendental
// ---------------------------------------------------------------------------------

static char g_user_digits[2][KS_DIGITS + 8];
static bool g_user_digits_ok[2];

static void load_transdigits(const char *file) {
    FILE *fp = fopen(file, "r");
    if (!fp) { printf("keystream: cannot open -transdigits '%s'\n", file); return; }
    static char line[KS_DIGITS + 128];
    while (fgets(line, sizeof line, fp)) {
        int which = !strncmp(line, "pi", 2) ? 0 : (line[0] == 'e') ? 1 : -1;
        if (which < 0) continue;
        int w = 0;
        for (char *p = line + (which ? 1 : 2); *p && w < KS_DIGITS; p++) if (isdigit((unsigned char) *p)) g_user_digits[which][w++] = *p;
        g_user_digits[which][w] = 0;
        g_user_digits_ok[which] = w >= 16;
    }
    fclose(fp);
}

static void trans_stream(int which, int offset, int n, int K[]) {
    if (!g_user_digits_ok[which]) { ks_trans_stream(which, offset, n, K); return; }
    const char *d = g_user_digits[which];
    int len = (int) strlen(d);
    for (int i = 0; i < n; i++) {
        int pos = offset + 2 * i;
        K[i] = pos + 1 < len ? ((d[pos] - '0') * 10 + (d[pos + 1] - '0')) % 26 : 0;
    }
}

static void solve_trans(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *c, int n,
                        SolveResult *result) {
    static int K[MAX_CIPHER_LENGTH], pt[MAX_CIPHER_LENGTH];
    double best = -1e300; int bw = 0, bo = 0, bf = 0;
    for (int which = 0; which < 2; which++) {
        int len = g_user_digits_ok[which] ? (int) strlen(g_user_digits[which]) : KS_DIGITS;
        for (int off = 0; off + 2 * n <= len; off++) {
            trans_stream(which, off, n, K);
            for (int f = 0; f < 3; f++) {
                ks_remove(c, n, K, f, pt);
                double sc = ngram_score(pt, n, shared->ngram_data, cfg->ngram_size);
                if (sc > best) { best = sc; bw = which; bo = off; bf = f; }
            }
        }
    }
    trans_stream(bw, bo, n, K);
    ks_remove(c, n, K, bf, pt);
    char ks[128];
    sprintf(ks, "variant=transcendental constant=%s offset=%d family=%s", bw ? "e" : "pi", bo, FAMN[bf]);
    ks_emit(cfg, shared, cribtext, c, n, pt, best, ks, result);
}

// ---------------------------------------------------------------------------------
//  lcg (crib-driven)
// ---------------------------------------------------------------------------------

typedef struct { long m; const int *K; int km; long jlo, jhi; KsTop top; long found; } LcgJob;

static void *lcg_worker(void *arg) {
    LcgJob *j = (LcgJob *) arg;
    long m = j->m;
    for (long jj = j->jlo; jj < j->jhi; jj++) {
        long a = 1 + 20 * jj;
        for (long x1 = j->K[0]; x1 < m; x1 += 26)
            for (long x2 = j->K[1]; x2 < m; x2 += 26) {
                long c = ((x2 - (__int128) a * x1) % m + m) % m;
                long x = x2; int t = 2;
                for (; t < j->km; t++) { x = (long) (((__int128) a * x + c) % m); if (x % 26 != j->K[t]) break; }
                if (t < j->km) continue;
                KsCand cd; memset(&cd, 0, sizeof cd);
                cd.sc = 0; cd.l1 = a; cd.l2 = c; cd.a = (int) (x1 % 2147483647); cd.d = (int) x1;
                top_add(&j->top, &cd);
                j->found++;
            }
    }
    return NULL;
}

static void solve_lcg(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *c, int n,
                      const int *kpt, int km, SolveResult *result) {
    if (km < 4) {
        printf("\n\nERROR: keystream lcg needs a crib prefix of >= 4 letters (-crib); blind LCG recovery is "
               "a documented limitation (the (a, c, seed) space is ~1e10+ even for m = 10^4).\n\n");
        return;
    }
    long m = cfg->ks_lcgmod > 0 ? cfg->ks_lcgmod : 10000;
    static int K[MAX_CIPHER_LENGTH];
    for (int t = 0; t < km; t++) K[t] = ((c[t] - kpt[t]) % 26 + 26) % 26;
    int T = cfg->n_threads > 1 ? cfg->n_threads : 1;
    if (T > 64) T = 64;
    long steps = (m - 1) / 20;
    static LcgJob jobs[64]; pthread_t th[64];
    for (int t = 0; t < T; t++) {
        memset(&jobs[t], 0, sizeof jobs[t]);
        jobs[t].m = m; jobs[t].K = K; jobs[t].km = km > 24 ? 24 : km;
        jobs[t].jlo = 1 + steps * t / T; jobs[t].jhi = 1 + steps * (t + 1) / T;
        pthread_create(&th[t], NULL, lcg_worker, &jobs[t]);
    }
    long found = 0;
    for (int t = 0; t < T; t++) { pthread_join(th[t], NULL); found += jobs[t].found; }
    static int pt[MAX_CIPHER_LENGTH], Kf[MAX_CIPHER_LENGTH];
    double best = -1e300; long ba = 0, bc = 0, bx = 0;
    for (int t = 0; t < T; t++) for (int i = 0; i < jobs[t].top.n; i++) {
        long a = jobs[t].top.v[i].l1, cc = jobs[t].top.v[i].l2, x1 = jobs[t].top.v[i].d;
        // stream from x1: K_0 = x1 mod 26, then x <- a x + c
        long x = x1;
        for (int q = 0; q < n; q++) { Kf[q] = (int) (x % 26); x = (long) (((__int128) a * x + cc) % m); }
        ks_remove(c, n, Kf, KS_VIG, pt);
        double sc = ngram_score(pt, n, shared->ngram_data, cfg->ngram_size);
        if (sc > best) { best = sc; ba = a; bc = cc; bx = x1; }
    }
    printf("\nkeystream lcg: m=%ld, %ld (a, c, x1) consistent with the %d-letter crib\n", m, found, km);
    if (found == 0) { printf("keystream lcg: no LCG with this modulus reproduces the crib keystream.\n"); return; }
    long x = bx;
    for (int q = 0; q < n; q++) { Kf[q] = (int) (x % 26); x = (long) (((__int128) ba * x + bc) % m); }
    ks_remove(c, n, Kf, KS_VIG, pt);
    char ks[160];
    sprintf(ks, "variant=lcg a=%ld c=%ld m=%ld x1=%ld", ba, bc, m, bx);
    ks_emit(cfg, shared, cribtext, c, n, pt, best, ks, result);
}

// ---------------------------------------------------------------------------------
//  lagfib: exhaustive short primers + engine anneal for long ones
// ---------------------------------------------------------------------------------

static const int LAGS[5][2] = { {1, 2}, {2, 3}, {3, 5}, {5, 8}, {8, 13} };


// Beam over the first L PLAINTEXT letters. The larger Fibonacci lag always equals the primer length
// L, so for t >= L the decryption is p_t = c_t - p_{t-l1} - p_{t-L}: once p_0..p_{L-1} are known
// the primer is irrelevant and the rest of the text follows. (A beam over the primer letters stalls:
// each early plaintext letter depends on a SUM of two primer letters, so 26 pairs tie per letter.)
// After fixing p_0..p_j the derived block p_L..p_{j+l1} is also known, so both blocks are n-gram
// scored. The reported "primer" is the equivalent leading plaintext.
#define LF_BEAM 20000
typedef struct { int p[16]; double sc; } LfNode;

static int lf_cmp(const void *x, const void *y) {
    double a = ((const LfNode *) x)->sc, b = ((const LfNode *) y)->sc;
    return (a < b) - (a > b);
}

static void lf_derive(const int *c, int n, int l1, int L, const int first[], int pt[]) {
    for (int t = 0; t < n; t++)
        pt[t] = t < L ? first[t] : ((c[t] - pt[t - l1] - pt[t - L]) % 26 + 52) % 26;
}

static double lf_block(const int *p, int len, const float *nd, int ng) {
    if (len <= 0) return 0;
    double s = 0; for (int i = 0; i < len; i++) s += 0.02 * g_monograms[p[i]];
    return s + (len >= ng ? ngram_score((int *) p, len, (float *) nd, ng) * len : 0);
}

// L <= 5: EXHAUSTIVE over the 26^L leading plaintexts (screen: monograms of a 60-letter derived
// prefix, keep KS_KEEP; then the full n-gram) -- exact, a few seconds.
static void lf_exhaustive(const int *c, int n, int l1, int L, const float *nd, int ng, int best_first[16], double *bestsc) {
    static int pt[MAX_CIPHER_LENGTH];
    int m = n < KS_PREFIX ? n : KS_PREFIX, total = 1;
    for (int i = 0; i < L; i++) total *= 26;
    static KsTop top; top.n = 0;
    int f[16];
    double floor_sc = -1e300;
    for (int code = 0; code < total; code++) {
        int x = code;
        for (int i = 0; i < L; i++) { f[i] = x % 26; x /= 26; }
        lf_derive(c, m, l1, L, f, pt);
        double sc = 0; for (int i = 0; i < m; i++) sc += g_monograms[pt[i]];
        if (top.n < KS_KEEP || sc > floor_sc) {
            KsCand cd; memset(&cd, 0, sizeof cd); cd.sc = sc; cd.a = code;
            top_add(&top, &cd);
            if (top.n == KS_KEEP) { floor_sc = top.v[0].sc; for (int i = 1; i < KS_KEEP; i++) if (top.v[i].sc < floor_sc) floor_sc = top.v[i].sc; }
        }
    }
    *bestsc = -1e300;
    for (int i = 0; i < top.n; i++) {
        int x = top.v[i].a;
        for (int q = 0; q < L; q++) { f[q] = x % 26; x /= 26; }
        lf_derive(c, n, l1, L, f, pt);
        double sc = ngram_score(pt, n, (float *) nd, ng);
        if (sc > *bestsc) { *bestsc = sc; memset(best_first, 0, sizeof(int) * 16); memcpy(best_first, f, sizeof(int) * (size_t) L); }
    }
}

static void lf_beam(const int *c, int n, int l1, int L, const float *nd, int ng, int best_first[16], double *bestsc) {
    static LfNode cur[LF_BEAM], nxt[LF_BEAM * 26];
    static int pt[MAX_CIPHER_LENGTH];
    int nc = 1; memset(&cur[0], 0, sizeof cur[0]);
    for (int j = 0; j < L && j < n; j++) {
        int m = 0, dend = j + l1 + 1;                       // derived block [L, dend)
        if (dend > n) dend = n;
        for (int u = 0; u < nc; u++)
            for (int x = 0; x < 26; x++) {
                LfNode z = cur[u]; z.p[j] = x;
                for (int q = 0; q <= j; q++) pt[q] = z.p[q];
                double sc = lf_block(pt, j + 1, nd, ng);
                if (dend > L) {
                    for (int t = L; t < dend; t++) pt[t] = ((c[t] - z.p[t - l1] - z.p[t - L]) % 26 + 52) % 26;
                    sc += lf_block(pt + L, dend - L, nd, ng);
                }
                z.sc = sc;
                nxt[m++] = z;
            }
        qsort(nxt, (size_t) m, sizeof nxt[0], lf_cmp);
        nc = m < LF_BEAM ? m : LF_BEAM;
        memcpy(cur, nxt, sizeof(LfNode) * (size_t) nc);
    }
    *bestsc = -1e300;
    for (int u = 0; u < nc; u++) {
        lf_derive(c, n, l1, L, cur[u].p, pt);
        double sc = ngram_score(pt, n, (float *) nd, ng);
        if (sc > *bestsc) { *bestsc = sc; memcpy(best_first, cur[u].p, sizeof(int) * 16); }
    }
}

static void solve_lagfib(ColossusConfig *cfg, SharedData *shared, char *cribtext, int *c, int n,
                         const int *kpt, int km, SolveResult *result) {
    static int pt[MAX_CIPHER_LENGTH];
    double best = -1e300; int blp = 0, bfirst[16] = {0};
    for (int lp = 0; lp < 5; lp++) {
        if (LAGS[lp][1] >= n) continue;
        int f[16]; double sc;
        if (km >= LAGS[lp][1]) {               // crib covers the first L letters: everything follows
            memset(f, 0, sizeof f);
            for (int q = 0; q < LAGS[lp][1]; q++) f[q] = kpt[q];
            lf_derive(c, n, LAGS[lp][0], LAGS[lp][1], f, pt);
            sc = ngram_score(pt, n, shared->ngram_data, cfg->ngram_size);
        } else if (LAGS[lp][1] <= 5) lf_exhaustive(c, n, LAGS[lp][0], LAGS[lp][1], shared->ngram_data, cfg->ngram_size, f, &sc);
        else                  lf_beam(c, n, LAGS[lp][0], LAGS[lp][1], shared->ngram_data, cfg->ngram_size, f, &sc);
        if (sc > best) { best = sc; blp = lp; memcpy(bfirst, f, sizeof f); }
    }
    lf_derive(c, n, LAGS[blp][0], LAGS[blp][1], bfirst, pt);
    char ks[96]; sprintf(ks, "variant=lagfib lags=%d,%d", LAGS[blp][0], LAGS[blp][1]);
    ks_emit(cfg, shared, cribtext, c, n, pt, best, ks, result);
}

// ---------------------------------------------------------------------------------
//  rule30 dictionary attack
// ---------------------------------------------------------------------------------

typedef struct {
    char **words; long lo, hi; int maxstart;
    const int *c; int n, m; const int *crib_k; int km;
    KsTop top;
} R30Job;

static void *r30_worker(void *arg) {
    R30Job *j = (R30Job *) arg;
    int ngen = j->maxstart + 5 * j->m + 5;
    unsigned char *bits = malloc((size_t) ngen);
    for (long w = j->lo; w < j->hi; w++) {
        const char *word = j->words[w];
        if (!word || !word[0] || strlen(word) > 30) continue;
        ks_rule30_bits(word, ngen, bits);
        for (int s = 0; s <= j->maxstart; s++) {
            int ok = 1; double sc = 0;
            for (int i = 0; i < j->m; i++) {
                int v = 0;
                for (int b = 0; b < 5; b++) v = (v << 1) | bits[s + 5 * i + b];
                int k = v % 26, p = ((j->c[i] - k) % 26 + 26) % 26;
                if (j->km > 0) { if (i < j->km && k != j->crib_k[i]) { ok = 0; break; } }
                else sc += g_monograms[p];
            }
            if (!ok) continue;
            KsCand cd; memset(&cd, 0, sizeof cd);
            cd.sc = j->km > 0 ? 1.0 : sc; cd.a = s;
            snprintf(cd.word, sizeof cd.word, "%s", word);
            top_add(&j->top, &cd);
        }
    }
    free(bits);
    return NULL;
}

static void solve_rule30(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *c, int n,
                         const int *kpt, int km, SolveResult *result) {
    char **words = shared->dict; long nwords = shared->n_dict_words;
    static char **own = NULL; static long nown = 0;
    if (cfg->ks_keywordfile[0]) {
        FILE *fp = fopen(cfg->ks_keywordfile, "r");
        if (!fp) { printf("\n\nERROR: cannot open -keywordfile '%s'\n\n", cfg->ks_keywordfile); return; }
        long cap = 1 << 16; own = malloc(sizeof(char *) * (size_t) cap); nown = 0;
        char line[256];
        while (fgets(line, sizeof line, fp)) {
            char w[64]; int k = 0;
            for (char *p = line; *p && k < 60; p++) if (isalpha((unsigned char) *p)) w[k++] = (char) toupper((unsigned char) *p);
            w[k] = 0;
            if (!k) continue;
            if (nown == cap) { cap *= 2; own = realloc(own, sizeof(char *) * (size_t) cap); }
            own[nown++] = strdup(w);
        }
        fclose(fp);
        words = own; nwords = nown;
    }
    if (!words || nwords == 0) {
        printf("\n\nERROR: keystream rule30 needs a keyword list (-keywordfile, or the dictionary).\n\n");
        return;
    }
    static int crib_k[MAX_CIPHER_LENGTH];
    for (int t = 0; t < km; t++) crib_k[t] = ((c[t] - kpt[t]) % 26 + 26) % 26;
    int maxstart = cfg->ks_r30maxstart > 0 ? cfg->ks_r30maxstart : 500;
    int T = cfg->n_threads > 1 ? cfg->n_threads : 1;
    if (T > 64) T = 64;
    static R30Job jobs[64]; pthread_t th[64];
    for (int t = 0; t < T; t++) {
        memset(&jobs[t], 0, sizeof jobs[t]);
        jobs[t].words = words; jobs[t].lo = nwords * t / T; jobs[t].hi = nwords * (t + 1) / T;
        jobs[t].maxstart = maxstart; jobs[t].c = c; jobs[t].n = n;
        jobs[t].m = n < KS_PREFIX ? n : KS_PREFIX; jobs[t].crib_k = crib_k; jobs[t].km = km > 24 ? 24 : km;
        pthread_create(&th[t], NULL, r30_worker, &jobs[t]);
    }
    for (int t = 0; t < T; t++) pthread_join(th[t], NULL);
    static int K[MAX_CIPHER_LENGTH], pt[MAX_CIPHER_LENGTH];
    double best = -1e300; KsCand bc; memset(&bc, 0, sizeof bc); int kept = 0;
    for (int t = 0; t < T; t++) for (int i = 0; i < jobs[t].top.n; i++) {
        ks_rule30_stream(jobs[t].top.v[i].word, jobs[t].top.v[i].a, n, K);
        ks_remove(c, n, K, KS_VIG, pt);
        double sc = ngram_score(pt, n, shared->ngram_data, cfg->ngram_size);
        kept++;
        if (sc > best) { best = sc; bc = jobs[t].top.v[i]; }
    }
    printf("\nkeystream rule30: %ld keyword(s) x starts 0..%d on %d thread(s)%s, %d candidate(s)\n",
        nwords, maxstart, T, km > 0 ? " (crib-filtered)" : "", kept);
    if (kept == 0) { printf("keystream rule30: no keyword / start reproduces the crib.\n"); return; }
    ks_rule30_stream(bc.word, bc.a, n, K);
    ks_remove(c, n, K, KS_VIG, pt);
    char ks[128]; sprintf(ks, "variant=rule30 keyword=%s start=%d", bc.word, bc.a);
    ks_emit(cfg, shared, cribtext, c, n, pt, best, ks, result);
}

// ---------------------------------------------------------------------------------
//  Entry point
// ---------------------------------------------------------------------------------

void solve_keystream(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    if (g_alpha != 26) { printf("\n\nERROR: keystream needs the 26-letter alphabet.\n\n"); return; }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) {
            printf("\n\nERROR: keystream ciphertext must be solid letters (bad symbol at %d).\n\n", i);
            return;
        }
    static int kpt[MAX_CIPHER_LENGTH];
    int km = 0;
    for (int i = 0; i < cipher_len; i++) kpt[i] = -1;
    for (int i = 0; i < n_cribs; i++) if (crib_positions[i] >= 0 && crib_positions[i] < cipher_len) kpt[crib_positions[i]] = crib_indices[i];
    while (km < cipher_len && kpt[km] >= 0) km++;
    if (cfg->ks_transdigits[0]) load_transdigits(cfg->ks_transdigits);
    switch (cfg->ks_variant) {
    case KS_TRANS:  solve_trans(cfg, shared, cribtext_str, cipher_indices, cipher_len, result); break;
    case KS_LCG:    solve_lcg(cfg, shared, cribtext_str, cipher_indices, cipher_len, kpt, km, result); break;
    case KS_LAGFIB: solve_lagfib(cfg, shared, cribtext_str, cipher_indices, cipher_len, kpt, km, result); break;
    case KS_RULE30: solve_rule30(cfg, shared, cribtext_str, cipher_indices, cipher_len, kpt, km, result); break;
    default:
        printf("\n\nERROR: -type keystream needs -ksvariant transcendental|lcg|lagfib|rule30.\n\n");
    }
}
