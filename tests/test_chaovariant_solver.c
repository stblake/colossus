//
//  In-process solver tests for the Chaocipher variants (TYPE chaovariant). Planted with
//  chm_encrypt (pinned to the cipher generator by test_chaomachine.c) on 160 letters, solved by the
//  generalised constructive KPA from a 120-letter crib prefix with the keyed parameters UNKNOWN
//  (swept). ASSERTED: the variants the DFS reconstructs reliably across keys and plaintexts (>= 90%;
//  unexercised cells cost a letter or two). CHARACTERISED (printed, node cap 2e6): the KEY-DEPENDENT
//  ones (solved on the generator's own test case, node-capped on this one) and those whose early
//  both-letters-new branching always overruns the DFS -- multi-splice-first (no rotation gauge), a
//  fixed disk, keyed rotation / splices, the compositions on the double splice (see CLAUDE.md).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "chaomachine.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

#define NGRAM_FILE "ngram_data/english/english_quadgrams.txt"
static SharedData shared;
static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";

static double solve(const char *v, long cap, double *secs) {
    int vi = chm_variant_parse(v), n = 160, pt[200], ct[200];
    const char *Ls = "HXUCZVAMDSLKPEFJRIGTWOBNYQ", *Rs = "PTLNBQDEOYSFAVZKGJRIHWXUMC";
    ChmKey k; memset(&k, 0, sizeof k);
    for (int i = 0; i < 26; i++) { k.left[i] = Ls[i] - 'A'; k.right[i] = Rs[i] - 'A'; }
    k.cut = 9; k.read = 5; k.period = 12; k.seed = 10;
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    chm_encrypt(&CHM_VARIANTS[vi].spec, &k, pt, n, ct);
    char cs[256], crib[256];
    for (int i = 0; i < n; i++) { cs[i] = 'A' + ct[i]; crib[i] = i < 120 ? PLAINTEXT[i] : '_'; }
    cs[n] = crib[n] = 0;
    ColossusConfig cfg; init_config(&cfg);
    cfg.cipher_type = CHAOVARIANT; cfg.ngram_size = 4;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.chm_variant = vi; cfg.chm_kpa_nodes = cap;
    cfg.n_restarts = 1; cfg.n_hill_climbs = 10;          // no blind fallback budget: KPA only
    SolveResult res; memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout); int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    seed_rand(3);
    solve_cipher(cs, crib, &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    *secs = wall_time_sec() - t0;
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams(NGRAM_FILE, 4, false);
    if (!shared.ngram_data) { printf("cannot load %s\n", NGRAM_FILE); return 1; }
    ColossusConfig rc; init_config(&rc); rc.cipher_type = CHAOVARIANT;
    CHECK(apply_cipher_defaults(&rc, false), "chaovariant registry");
    // Robust across keys / plaintexts (passed on both the generator case and this one).
    const char *ok[] = { "chaocipher", "single_wheel", "symmetric", "swapped_disks", "counter_step", "mtf_wheels" };
    printf("\n[KPA, 120-letter crib of 160, keyed params swept -- asserted]\n");
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        double secs, f = solve(ok[i], 0, &secs);
        printf("  %-20s %.1f%%  [%.1fs]\n", ok[i], 100 * f, secs);
        CHECK(f > 0.90, "%s KPA %.1f%%", ok[i], 100 * f);
    }
    // KEY-DEPENDENT: solved on some keys / plaintexts, node cap on others (early both-letters-new
    // branching), or always beyond the DFS (multi-splice-first, a fixed disk, compositions).
    const char *hard[] = { "adjustable_cut", "double_splice_cut", "extra_step_2", "extract_shift", "reverse_splice",
        "alternating_splice", "periodic_reset", "double_splice", "triple_splice", "left_only", "right_only",
        "pt_parity_splice", "keyed_rotation", "progressive_post" };
    printf("\n[characterised, node cap 2e6]\n");
    for (size_t i = 0; i < sizeof hard / sizeof hard[0]; i++) {
        double secs, f = solve(hard[i], 2000000L, &secs);
        printf("  %-20s %.1f%%  [%.1fs]\n", hard[i], 100 * f, secs);
    }
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
