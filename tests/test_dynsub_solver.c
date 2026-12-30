//
//  In-process solver tests for Dynamic Substitution (TYPE dynsub):
//    1. registry;
//    2. known key (both keywords pinned) -> exact;
//    3. KPA: crib prefix + known confusion word -> linear constructive walk, exact;
//    4. crib-steered anneal (crib prefix, confusion UNKNOWN);
//    5. BLIND: characterised recovery (the landscape is smooth, ~94-97% @200 -- not a needle).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "dynsub.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

#define NGRAM_FILE "ngram_data/english/english_quadgrams.txt"
#define NGRAM_SIZE 4
static SharedData shared;

static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";

static void kw_alpha(const char *kw, int out[26]) {
    int used[26] = {0}, w = 0;
    for (const char *p = kw; *p; p++) { int c = *p - 'A'; if (!used[c]) { used[c] = 1; out[w++] = c; } }
    for (int c = 0; c < 26; c++) if (!used[c]) out[w++] = c;
}

static int plant(int n, int pt[], char cs[]) {
    int T0[26], conf[7], ct[256];
    kw_alpha("PALIMPSEST", T0);
    for (int r = 0; r < 7; r++) conf[r] = "SHUFFLE"[r] - 'A';
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    dynsub_encrypt(pt, n, T0, conf, 7, ct);
    for (int i = 0; i < n; i++) cs[i] = 'A' + ct[i];
    cs[n] = 0;
    return n;
}

static double solve_frac(const char *cs, const int pt[], int n, int crib_m, bool pin_table, bool pin_conf,
                         uint32_t seed, double *secs) {
    ColossusConfig cfg;
    init_config(&cfg);
    cfg.cipher_type = DYNSUB;
    cfg.ngram_size = NGRAM_SIZE;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    if (pin_table) { strcpy(cfg.user_plaintext_keyword, "PALIMPSEST"); cfg.user_plaintext_keyword_present = true; }
    if (pin_conf)  { strcpy(cfg.dyn_confusion, "SHUFFLE"); cfg.dyn_confusion_present = true; }
    static char crib[512];
    for (int i = 0; i < n; i++) crib[i] = i < crib_m ? (char) ('A' + pt[i]) : '_';
    crib[n] = 0;
    SolveResult res;
    memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout);
    int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { /* proceed */ }
    seed_rand(seed);
    solve_cipher((char *) cs, crib_m > 0 ? crib : (char *) "", &cfg, &shared, &res);
    fflush(stdout);
    dup2(saved, fileno(stdout));
    close(saved);
    clearerr(stdout);
    if (secs) *secs = wall_time_sec() - t0;
    if (!res.solved || res.decrypted_len != n) return 0.0;
    int ok = 0;
    for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams(NGRAM_FILE, NGRAM_SIZE, false);
    shared.dict = NULL; shared.n_dict_words = 0; shared.max_dict_word_len = 0;
    if (!shared.ngram_data) { printf("cannot load %s\n", NGRAM_FILE); return 1; }

    ColossusConfig rc; init_config(&rc); rc.cipher_type = DYNSUB; rc.method = METHOD_DEFAULT;
    CHECK(apply_cipher_defaults(&rc, false) && rc.n_restarts == 10 && rc.n_hill_climbs == 60000,
          "dynsub registry %dx%d", rc.n_restarts, rc.n_hill_climbs);

    int pt[256]; char cs[256]; int n = plant(160, pt, cs);
    double secs, f;
    f = solve_frac(cs, pt, n, 0, true, true, 1, &secs);
    printf("\n[known key]                        : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.999, "known-key decrypt %.1f%%", 100 * f);
    f = solve_frac(cs, pt, n, 40, false, true, 2, &secs);
    printf("[KPA 40-letter crib, confusion known]: %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.99, "KPA known-confusion %.1f%%", 100 * f);
    f = solve_frac(cs, pt, n, 40, false, false, 3, &secs);
    printf("[crib-steered, confusion unknown]  : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "crib-steered %.1f%%", 100 * f);
    printf("[BLIND, 160 letters, 3 seeds]      :");
    double worst = 1;
    for (uint32_t s = 10; s < 13; s++) { f = solve_frac(cs, pt, n, 0, false, false, s, &secs); printf(" %.1f%%", 100 * f); if (f < worst) worst = f; }
    printf("\n");
    CHECK(worst > 0.85, "blind worst seed %.1f%% (characterised ~94-97%%)", 100 * worst);

    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
