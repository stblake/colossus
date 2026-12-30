//
//  In-process solver tests for the small stepping machines (TYPE wheel): single rotor BLIND
//  (asserted), LC4 known-key decrypt of Kaminsky's vector (asserted), Kryha with known steps
//  (characterised: free inner disk + keyed ring is beyond the anneal at 160 letters).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "wheel.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static SharedData shared;
static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";

static double run(const char *cs, int variant, const char *steps, const int *pt, int n, double *secs, int *dlen) {
    ColossusConfig cfg; init_config(&cfg);
    cfg.cipher_type = WHEEL; cfg.ngram_size = 4;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.wh_variant = variant;
    if (steps) snprintf(cfg.wh_kryhasteps, sizeof cfg.wh_kryhasteps, "%s", steps);
    if (variant == WH_LC4) { strcpy(cfg.wh_lc4state, "XV7YDQ#OPAJ_39RZUT8B45WCSGEHMIKNF26L"); strcpy(cfg.wh_lc4nonce, "SOLWBF"); }
    SolveResult res; memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout); int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    seed_rand(9);
    solve_cipher((char *) cs, (char *) "", &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    *secs = wall_time_sec() - t0;
    if (dlen) *dlen = res.decrypted_len;
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams("ngram_data/english/english_quadgrams.txt", 4, false);
    if (!shared.ngram_data) { printf("cannot load quadgrams\n"); return 1; }
    ColossusConfig rc; init_config(&rc); rc.cipher_type = WHEEL;
    CHECK(apply_cipher_defaults(&rc, false), "wheel registry");
    int n = 160, pt[200], ct[200]; char cs[256];
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    double secs, f;
    int W[26]; const char *WS = "EKMFLGDQVZNTOWYHXUSPAIBRCJ"; for (int i = 0; i < 26; i++) W[i] = WS[i] - 'A';
    wh_rotor_encrypt(W, 9, pt, n, ct);
    for (int i = 0; i < n; i++) cs[i] = 'A' + ct[i];
    cs[n] = 0;
    f = run(cs, WH_ROTOR, NULL, pt, n, &secs, NULL);
    printf("\n  single rotor blind   : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.98, "single rotor %.1f%%", 100 * f);
    {   // LC4 known key: Kaminsky's vector; the letter part of the plaintext must come back.
        const char *M = "IMABOUTTOPUTTHEHAMMERDOWNRUBBERDUCK";
        int m[64], k = (int) strlen(M), dl;
        for (int i = 0; i < k; i++) m[i] = M[i] - 'A';
        f = run("I2ZQPILR2YQGPTLTRZX2_9FZLMBO3Y8_9PYSSX8NF2", WH_LC4, NULL, m, k, &secs, &dl);
        printf("  lc4 known key        : %.1f%%  (letters %d)\n", 100 * f, dl);
        CHECK(f > 0.999, "lc4 known-key %.1f%%", 100 * f);
    }
    int outer[26], inner[26], steps[11] = { 3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5 };
    const char *O = "KRYPTOSABCDEFGHIJLMNQUVWXZ", *I = "HXUCZVAMDSLKPEFJRIGTWOBNYQ";
    for (int i = 0; i < 26; i++) { outer[i] = O[i] - 'A'; inner[i] = I[i] - 'A'; }
    wh_kryha_encrypt(outer, inner, steps, 11, 7, pt, n, ct);
    for (int i = 0; i < n; i++) cs[i] = 'A' + ct[i];
    f = run(cs, WH_KRYHA, "3-1-4-1-5-9-2-6-5-3-5", pt, n, &secs, NULL);
    printf("  kryha known steps    : %.1f%%  [%.1fs]  (characterised)\n", 100 * f, secs);
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
