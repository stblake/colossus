//
//  In-process solver tests for the running-key extensions ported from David Oranchak's cipher
//  generator: Running Key I-IV (-rkquag, keyed alphabets annealed against a KNOWN key text) and
//  rktrans (running key composed with a columnar transposition, both orders, KNOWN key text).
//
//  Framework-free: build with `make testopt`. Planted with the C encryptors (running_key.c, whose
//  Quagmire families test_running_key.c pins byte-for-byte to the generator, and an inline
//  columnar encrypt matching decrypt_columnar / the generator's columnarEncryptRaw).
//
//    1. registry validation (rktrans);
//    2. Running Key I-IV, alphabets UNKNOWN, known key: all four tableaux recover (IV needs the
//       AC-IoC decoupling reward + long chains -- see running_key_solver.c);
//    3. rktrans RT and TR, keyword and numeric columnar keys, family + K + order swept;
//    4. rktrans with a Quagmire III tableau (alphabet pinned);
//    5. rktrans K-range characterisation (recovery vs number of columns).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "running_key.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

#define NGRAM_FILE "ngram_data/english/english_quadgrams.txt"
#define NGRAM_SIZE 4
static SharedData shared;
static char keyfile[64];

static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";
static const char *KEYTEXT =
    "ITISAMELANCHOLYOBJECTTOTHOSEWHOWALKTHROUGHTHISGREATTOWNORTRAVELINTHECOUNTRYWHENTHEYSEE"
    "THESTREETSTHEROADSANDCABBINDOORSCROWDEDWITHBEGGARSOFTHEFEMALESEXFOLLOWEDBYTHREEFOURORSIX";

static void columnar_encrypt(const int pt[], int n, const int order[], int K, int out[]) {
    int R = (n + K - 1) / K, rem = n % K, o = 0;
    for (int j = 0; j < K; j++) {
        int c = order[j], h = (rem == 0 || c < rem) ? R : R - 1;
        for (int r = 0; r < h; r++) out[o++] = pt[r * K + c];
    }
}

// Keyword -> read order (columns sorted by keyword letter; distinct letters).
static int keyword_order(const char *kw, int order[]) {
    int K = (int) strlen(kw);
    for (int j = 0; j < K; j++) order[j] = j;
    for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++)
        if (kw[order[b]] < kw[order[a]]) { int t = order[a]; order[a] = order[b]; order[b] = t; }
    return K;
}

static void kw_alpha(const char *kw, int out[26]) {
    int used[26] = {0}, w = 0;
    for (const char *p = kw; *p; p++) { int c = *p - 'A'; if (!used[c]) { used[c] = 1; out[w++] = c; } }
    for (int c = 0; c < 26; c++) if (!used[c]) out[w++] = c;
}

static int load_letters(const char *s, int out[], int cap) {
    int n = 0;
    for (; *s && n < cap; s++) out[n++] = *s - 'A';
    return n;
}

typedef struct {
    int type, rkquag, rkorder, period, family_pin;   // family_pin: 0 none, 1 beaufort, 2 variant
    const char *ptkw, *ctkw;
    int restarts, climbs;
} Run;

static double solve_frac(const char *cs, const int prep[], int n, const Run *r, uint32_t seed,
                         double *secs) {
    ColossusConfig cfg;
    init_config(&cfg);
    cfg.cipher_type = r->type;
    cfg.ngram_size = NGRAM_SIZE;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.runningkey_present = true;
    snprintf(cfg.runningkey_file, sizeof cfg.runningkey_file, "%s", keyfile);
    cfg.rk_quag = r->rkquag;
    cfg.rk_order = r->rkorder;
    if (r->period > 0) { cfg.period_present = true; cfg.period = r->period; }
    if (r->ptkw) { snprintf(cfg.user_plaintext_keyword, sizeof cfg.user_plaintext_keyword, "%s", r->ptkw); cfg.user_plaintext_keyword_present = true; }
    if (r->ctkw) { snprintf(cfg.user_ciphertext_keyword, sizeof cfg.user_ciphertext_keyword, "%s", r->ctkw); cfg.user_ciphertext_keyword_present = true; }
    if (r->restarts) cfg.n_restarts = r->restarts;
    if (r->climbs) cfg.n_hill_climbs = r->climbs;
    SolveResult res;
    memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout);
    int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { /* proceed */ }
    seed_rand(seed);
    solve_cipher((char *) cs, (char *) "", &cfg, &shared, &res);
    fflush(stdout);
    dup2(saved, fileno(stdout));
    close(saved);
    clearerr(stdout);
    if (secs) *secs = wall_time_sec() - t0;
    if (!res.solved || res.decrypted_len != n) return 0.0;
    int ok = 0;
    for (int i = 0; i < n; i++) if (res.decrypted[i] == prep[i]) ok++;
    return (double) ok / n;
}

static void to_str(const int v[], int n, char out[]) { for (int i = 0; i < n; i++) out[i] = 'A' + v[i]; out[n] = 0; }

static void test_registry(void) {
    ColossusConfig cfg;
    init_config(&cfg); cfg.cipher_type = RKTRANS; cfg.method = METHOD_DEFAULT;
    CHECK(apply_cipher_defaults(&cfg, false), "rktrans: no registry entry");
    CHECK(cfg.n_restarts == 4 && cfg.n_hill_climbs == 3000, "rktrans registry %dx%d", cfg.n_restarts, cfg.n_hill_climbs);
}

static void test_rk_quagmire(void) {
    printf("\n[Running Key I-IV, alphabets UNKNOWN, known key, 150 letters]\n");
    int pt[256], kt[256], ct[256], n = 150;
    load_letters(PLAINTEXT, pt, n); load_letters(KEYTEXT, kt, n);
    int K[26], P2[26], ID[26];
    kw_alpha("KRYPTOS", K); kw_alpha("PALIMPSEST", P2);
    for (int i = 0; i < 26; i++) ID[i] = i;
    for (int kind = 1; kind <= 4; kind++) {
        rk_set_quag_alphabets(kind == 2 ? ID : K, kind == 1 ? ID : kind == 4 ? P2 : K);
        running_key_encrypt(ct, pt, n, kt, RK_Q1 + kind - 1);
        char cs[300]; to_str(ct, n, cs);
        Run r = { .type = RUNNING_KEY, .rkquag = kind, .rkorder = -1 };
        double secs, f = solve_frac(cs, pt, n, &r, 0x7100u + kind, &secs);
        printf("  Running Key %d: %.1f%%  [%.1fs]\n", kind, 100 * f, secs);
        CHECK(f > 0.95, "Running Key %d alphabet recovery only %.1f%%", kind, 100 * f);
    }
}

static void plant_rktrans(int order_mode, const char *transkw, const int *numorder, int Knum,
                          int family, int pt[], int n, char cs[], int *K_out) {
    int kt[256], ord[64], K, tmp[256], ct[256];
    load_letters(KEYTEXT, kt, n);
    if (transkw) K = keyword_order(transkw, ord);
    else { K = Knum; for (int j = 0; j < K; j++) ord[j] = numorder[j]; }
    if (order_mode == 0) { running_key_encrypt(tmp, pt, n, kt, family); columnar_encrypt(tmp, n, ord, K, ct); }
    else                 { columnar_encrypt(pt, n, ord, K, tmp); running_key_encrypt(ct, tmp, n, kt, family); }
    to_str(ct, n, cs);
    if (K_out) *K_out = K;
}

static void test_rktrans(void) {
    printf("\n[rktrans, known key, family + K (2..12) + order swept, 150 letters]\n");
    int pt[256], n = 150; load_letters(PLAINTEXT, pt, n);
    int num7[7] = { 1, 3, 0, 2, 5, 6, 4 };              // generator key 3,1,4,2,7,5,6 -> read 2,4,1,3,6,7,5
    struct { int mode; const char *kw; int fam; const char *name; } T[] = {
        { 0, "ZEBRAS", RK_VIGENERE, "RT  ZEBRAS  vig " },
        { 1, NULL,     RK_VIGENERE, "TR  3142756 vig " },
        { 0, NULL,     RK_BEAUFORT, "RT  3142756 beau" },
        { 1, "LUCIDMEW", RK_VARIANT, "TR  LUCIDMEW var" },
    };
    for (int t = 0; t < 4; t++) {
        char cs[300]; int K;
        plant_rktrans(T[t].mode, T[t].kw, num7, 7, T[t].fam, pt, n, cs, &K);
        Run r = { .type = RKTRANS, .rkorder = -1 };
        double secs, f = solve_frac(cs, pt, n, &r, 0x7200u + t, &secs);
        printf("  %s (K=%d): %.1f%%  [%.1fs]\n", T[t].name, K, 100 * f, secs);
        CHECK(f > 0.95, "rktrans %s recovery only %.1f%%", T[t].name, 100 * f);
    }
}

static void test_rktrans_quag(void) {
    printf("\n[rktrans with Running Key III (alphabet pinned), RT, 150 letters]\n");
    int pt[256], n = 150; load_letters(PLAINTEXT, pt, n);
    int K[26]; kw_alpha("KRYPTOS", K);
    rk_set_quag_alphabets(K, K);
    char cs[300]; int Kc;
    plant_rktrans(0, "SCULPTOR", NULL, 0, RK_Q3, pt, n, cs, &Kc);
    Run r = { .type = RKTRANS, .rkquag = 3, .rkorder = 0, .ptkw = "KRYPTOS" };
    double secs, f = solve_frac(cs, pt, n, &r, 0x7300u, &secs);
    printf("  RK III + SCULPTOR columnar: %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "rktrans RK III recovery only %.1f%%", 100 * f);
}

static void test_k_range(void) {
    printf("\n[rktrans K characterisation, RT vig, K pinned, 150 letters]\n");
    int pt[256], n = 150; load_letters(PLAINTEXT, pt, n);
    const char *kws[] = { "DOG", "CRYPT", "LUCIDMEW", "BLACKSMITH", "UNPREDICTABLY" };
    for (int t = 0; t < 5; t++) {
        char cs[300]; int K;
        plant_rktrans(0, kws[t], NULL, 0, RK_VIGENERE, pt, n, cs, &K);
        Run r = { .type = RKTRANS, .rkorder = 0, .period = K, .family_pin = 0 };
        double secs, f = solve_frac(cs, pt, n, &r, 0x7400u + t, &secs);
        printf("  K=%2d (%s): %.1f%%  [%.1fs]\n", K, kws[t], 100 * f, secs);
        if (K <= 10) CHECK(f > 0.95, "rktrans K=%d recovery only %.1f%%", K, 100 * f);
    }
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams(NGRAM_FILE, NGRAM_SIZE, false);
    shared.dict = NULL; shared.n_dict_words = 0; shared.max_dict_word_len = 0;
    if (!shared.ngram_data) { printf("cannot load %s\n", NGRAM_FILE); return 1; }
    snprintf(keyfile, sizeof keyfile, "/tmp/colossus_rkkey_XXXXXX");
    int fd = mkstemp(keyfile);
    if (fd < 0) { printf("cannot create temp key file\n"); return 1; }
    if (write(fd, KEYTEXT, strlen(KEYTEXT)) < 0) { printf("write failed\n"); return 1; }
    close(fd);

    test_registry();
    test_rk_quagmire();
    test_rktrans();
    test_rktrans_quag();
    test_k_range();

    unlink(keyfile);
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
