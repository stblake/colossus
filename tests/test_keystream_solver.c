//
//  In-process solver tests for the additive keystream family (TYPE keystream). Planted with the C
//  primitives (pinned to the cipher generator by test_keystream.c) on 160 letters.
//    transcendental pi + e (exhaustive), LCG m=1e4 with a 12-letter crib, lagged Fibonacci (3,5)
//    blind (exhaustive leading plaintext) and (8,13) with a 16-letter crib, Rule 30 blind and with a
//    crib over a keyword list (-keywordfile).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "keystream.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static SharedData shared;
static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";
static int pt[256], n = 160;
static char kwfile[64];

static double solve(const int *ct, int variant, int cribm, double *secs) {
    char cs[256], crib[256];
    for (int i = 0; i < n; i++) { cs[i] = 'A' + ct[i]; crib[i] = i < cribm ? PLAINTEXT[i] : '_'; }
    cs[n] = crib[n] = 0;
    ColossusConfig cfg; init_config(&cfg);
    cfg.cipher_type = KEYSTREAM; cfg.ngram_size = 4;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.ks_variant = variant; cfg.n_threads = 4;
    snprintf(cfg.ks_keywordfile, sizeof cfg.ks_keywordfile, "%s", kwfile);
    SolveResult res; memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout); int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    seed_rand(5);
    solve_cipher(cs, cribm ? crib : (char *) "", &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    *secs = wall_time_sec() - t0;
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

static void report(const char *name, double f, double secs, double min) {
    printf("  %-28s %.1f%%  [%.1fs]\n", name, 100 * f, secs);
    CHECK(f >= min, "%s %.1f%%", name, 100 * f);
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams("ngram_data/english/english_quadgrams.txt", 4, false);
    if (!shared.ngram_data) { printf("cannot load quadgrams\n"); return 1; }
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    snprintf(kwfile, sizeof kwfile, "/tmp/colossus_kw_XXXXXX");
    int fd = mkstemp(kwfile);
    const char *words = "APPLE\nHARBOUR\nLANTERN\nKRYPTOS\nWOLFRAM\nPALIMPSEST\nSHADOW\nABSCISSA\n";
    if (fd < 0 || write(fd, words, strlen(words)) < 0) { printf("kw file\n"); return 1; }
    close(fd);

    int K[256], ct[256]; double s, f;
    printf("\n[keystream variants, 160 letters]\n");
    ks_trans_stream(0, 777, n, K); ks_apply(pt, n, K, KS_VIG, ct);
    f = solve(ct, KS_TRANS, 0, &s); report("transcendental pi 777", f, s, 0.999);
    ks_trans_stream(1, 3000, n, K); ks_apply(pt, n, K, KS_VIG, ct);
    f = solve(ct, KS_TRANS, 0, &s); report("transcendental e 3000", f, s, 0.999);
    ks_lcg_stream(4821, 7919, 10000, 1234, n, K); ks_apply(pt, n, K, KS_VIG, ct);
    f = solve(ct, KS_LCG, 12, &s); report("lcg m=1e4, 12-letter crib", f, s, 0.999);
    int pr5[5] = { 7, 0, 22, 10, 18 };
    ks_lagfib_encrypt(pt, n, 3, 5, pr5, ct);
    f = solve(ct, KS_LAGFIB, 0, &s); report("lagfib 3,5 blind", f, s, 0.999);
    int pr13[13] = { 15, 0, 11, 8, 12, 15, 18, 4, 18, 19, 23, 24, 25 };
    ks_lagfib_encrypt(pt, n, 8, 13, pr13, ct);
    f = solve(ct, KS_LAGFIB, 16, &s); report("lagfib 8,13, 16-letter crib", f, s, 0.999);
    ks_rule30_stream("LANTERN", 123, n, K); ks_apply(pt, n, K, KS_VIG, ct);
    f = solve(ct, KS_RULE30, 0, &s); report("rule30 blind (keyword list)", f, s, 0.999);
    f = solve(ct, KS_RULE30, 12, &s); report("rule30, 12-letter crib", f, s, 0.999);

    unlink(kwfile);
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
