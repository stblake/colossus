//
//  In-process solver tests for the rotor / pin-and-lug machines (TYPE rotormachine): known-key
//  decrypts (Typex, M-209, SIGABA; keys via -machinekey files), the Typex 26^5 start search, and the
//  M-209 known-plaintext pins+lugs anneal (100-letter crib asserted, 60 characterised).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "rotormachine.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static SharedData shared;
static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";
static const char *TXROT = "MCYLPQUVRXGSAOWNBJEZIDTFHK<SWZFHMQ,KHWENRCBISXJQGOFMAPVYZDLTU<CFJMPTXZ,SUFNTKVYJXQMRBWHGPEIZLAOCD<BDGJNQUX,DTIBUWGFMOZVAEYCSJNXLKRHQP<CEGJMQT,HAFTQPZEOGKUWYBNIDRSMXCLJV<AFIKPSVY";
static const char *TXREF = "AN BC FG IE KD LU MH OR TS VZ WQ XJ YP";
static const char *PINS = "FGIKOPRSUVWYZ DFGKLMOTUY ADEFGIORTUVX ACFGHILMRSU BCDEFJKLPS EFGHIJLMNP";
static const char *LUGS = "0-4 0-5*4 0-6*6 1-0*5 1-2 1-5*4 3-0*3 3-4 3-6 5-6";

static void keyfile(char *path, const char *content) {
    snprintf(path, 64, "/tmp/colossus_rmkey_XXXXXX");
    int fd = mkstemp(path);
    if (fd < 0 || write(fd, content, strlen(content)) < 0) { printf("key file\n"); exit(1); }
    close(fd);
}

static double solve(const int *ct, int n, const int *pt, int variant, const char *kf, bool search, int cribm, double *secs) {
    char cs[256], crib[256];
    for (int i = 0; i < n; i++) { cs[i] = 'A' + ct[i]; crib[i] = i < cribm ? 'A' + pt[i] : '_'; }
    cs[n] = crib[n] = 0;
    ColossusConfig cfg; init_config(&cfg);
    cfg.cipher_type = ROTORMACHINE; cfg.ngram_size = 4;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.rm_variant = variant; cfg.rm_typexsearch = search; cfg.n_threads = 8;
    if (kf) snprintf(cfg.rm_keyfile, sizeof cfg.rm_keyfile, "%s", kf);
    SolveResult res; memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout); int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    seed_rand(2);
    solve_cipher(cs, cribm ? crib : (char *) "", &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    *secs = wall_time_sec() - t0;
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams("ngram_data/english/english_quadgrams.txt", 4, false);
    if (!shared.ngram_data) { printf("cannot load quadgrams\n"); return 1; }
    int n = 160, pt[200], ct[200]; double s, f;
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    char kf[64], kf2[64], buf[2048];
    printf("\n[rotor machines, 160 letters]\n");
    TypexKey tx; typex_parse(&tx, TXROT, "NNYNY", "1-2-3-4-5", "QWERT", TXREF, "ZYXWVUTSRQPONMLKJIHGFEDCBA");
    typex_run(&tx, pt, n, ct);
    snprintf(buf, sizeof buf, "rotors=%s\nreversed=NNYNY\nrings=1-2-3-4-5\npositions=QWERT\nreflector=%s\nplugboard=ZYXWVUTSRQPONMLKJIHGFEDCBA\n", TXROT, TXREF);
    keyfile(kf, buf);
    f = solve(ct, n, pt, RM_TYPEX, kf, false, 0, &s); printf("  typex known key       : %.1f%%  [%.1fs]\n", 100 * f, s);
    CHECK(f > 0.999, "typex known key %.1f%%", 100 * f);
    snprintf(buf, sizeof buf, "rotors=%s\nreversed=NNYNY\nrings=1-2-3-4-5\npositions=AAAAA\nreflector=%s\nplugboard=ZYXWVUTSRQPONMLKJIHGFEDCBA\n", TXROT, TXREF);
    keyfile(kf2, buf);
    f = solve(ct, n, pt, RM_TYPEX, kf2, true, 0, &s); printf("  typex 26^5 start search: %.1f%%  [%.1fs]\n", 100 * f, s);
    CHECK(f > 0.999, "typex search %.1f%%", 100 * f);
    unlink(kf); unlink(kf2);
    M209Key mk; m209_parse(&mk, PINS, LUGS, "MNOPQK");
    m209_run(&mk, pt, n, ct);
    snprintf(buf, sizeof buf, "pins=%s\nlugs=%s\npositions=MNOPQK\n", PINS, LUGS);
    keyfile(kf, buf);
    f = solve(ct, n, pt, RM_M209, kf, false, 0, &s); printf("  m209 known key        : %.1f%%  [%.1fs]\n", 100 * f, s);
    CHECK(f > 0.999, "m209 known key %.1f%%", 100 * f);
    unlink(kf);
    f = solve(ct, n, pt, RM_M209, NULL, false, 100, &s); printf("  m209 KPA, 100 crib    : %.1f%%  [%.1fs]\n", 100 * f, s);
    CHECK(f > 0.99, "m209 KPA-100 %.1f%%", 100 * f);
    f = solve(ct, n, pt, RM_M209, NULL, false, 60, &s); printf("  m209 KPA, 60 crib     : %.1f%%  [%.1fs]  (characterised)\n", 100 * f, s);
    SigabaKey sk; sigaba_parse(&sk, "0R1N2N3N4R5N6N7R8N9N01234ABCDEFGHIJ01234", 889);
    sigaba_run(&sk, pt, n, ct, 0);
    keyfile(kf, "key=0R1N2N3N4R5N6N7R8N9N01234ABCDEFGHIJ01234\nmodel=889\n");
    f = solve(ct, n, pt, RM_SIGABA, kf, false, 0, &s); printf("  sigaba known key      : %.1f%%  [%.1fs]\n", 100 * f, s);
    CHECK(f > 0.999, "sigaba known key %.1f%%", 100 * f);
    unlink(kf);
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
