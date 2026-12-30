//
//  In-process solver tests for the stepkey family (TYPE stepkey). Planted with sk_encrypt (pinned
//  to the cipher generator by test_stepkey.c).
//    1. registry;
//    2. the exhaustive variants solved BLIND over the default sweep (progcaesar, fibshift, delta,
//       neighbour, wordcaesar);
//    3. parity (two-table joint anneal), progstep (block + step pinned), both pinned variants;
//    4. noise: crib-filtered and blind scans over a narrowed seed range (-noiserange);
//    (beat is length-limited -- ~97% at 600 letters, fails at 200 with 50 gear unknowns -- and is
//     characterised in CLAUDE.md rather than here, as one solve takes minutes.)
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "stepkey.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

#define NGRAM_FILE "ngram_data/english/english_quadgrams.txt"
#define NGRAM_SIZE 4
static SharedData shared;

static const char *WORDS[] = { "WHEN", "IN", "THE", "COURSE", "OF", "HUMAN", "EVENTS", "IT", "BECOMES",
    "NECESSARY", "FOR", "ONE", "PEOPLE", "TO", "DISSOLVE", "THE", "POLITICAL", "BANDS", "WHICH",
    "HAVE", "CONNECTED", "THEM", "WITH", "ANOTHER", "AND", "TO", "ASSUME", "AMONG", "THE", "POWERS" };
#define NW ((int) (sizeof WORDS / sizeof WORDS[0]))

static int pt[512], wl[64], n;

static void kw_alpha(const char *kw, int out[26]) {
    int used[26] = {0}, w = 0;
    for (const char *p = kw; *p; p++) { int c = *p - 'A'; if (!used[c]) { used[c] = 1; out[w++] = c; } }
    for (int c = 0; c < 26; c++) if (!used[c]) out[w++] = c;
}

static double solve(int v_plant, const SkKey *k, int variant, bool spaced, int period, int prog,
                    bool crib, uint32_t lo, uint32_t hi, double *secs) {
    int ct[512];
    sk_encrypt(v_plant, k, pt, n, ct);
    char cs[1024]; int o = 0, base = 0;
    for (int w = 0; w < NW; w++) {
        if (spaced && w) cs[o++] = ' ';
        for (int j = 0; j < wl[w]; j++) cs[o++] = 'A' + ct[base + j];
        base += wl[w];
    }
    cs[o] = 0;
    ColossusConfig cfg;
    init_config(&cfg);
    cfg.cipher_type = STEPKEY; cfg.ngram_size = NGRAM_SIZE;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.sk_variant = variant;
    if (period > 0) { cfg.period_present = true; cfg.period = period; }
    if (prog != 0) { cfg.progression_present = true; cfg.progression = prog; }
    if (hi) { cfg.sk_noise_lo = lo; cfg.sk_noise_hi = hi; cfg.n_threads = 4; }
    static char cr[1024];
    if (crib) { for (int i = 0; i < n; i++) cr[i] = i < 16 ? 'A' + pt[i] : '_'; cr[n] = 0; }
    SolveResult res; memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout);
    int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    seed_rand(7);
    solve_cipher(cs, crib ? cr : (char *) "", &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    *secs = wall_time_sec() - t0;
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams(NGRAM_FILE, NGRAM_SIZE, false);
    if (!shared.ngram_data) { printf("cannot load %s\n", NGRAM_FILE); return 1; }
    n = 0;
    for (int w = 0; w < NW; w++) { wl[w] = (int) strlen(WORDS[w]); for (int j = 0; j < wl[w]; j++) pt[n++] = WORDS[w][j] - 'A'; }

    ColossusConfig rc; init_config(&rc); rc.cipher_type = STEPKEY; rc.method = METHOD_DEFAULT;
    CHECK(apply_cipher_defaults(&rc, false) && rc.n_restarts == 6 && rc.n_hill_climbs == 8000, "stepkey registry");

    SkKey k; double secs, f;
    struct { int v; int p0, p1; bool spaced; } E[] = {
        { SK_PROGCAESAR, 7, 3, false }, { SK_FIBSHIFT, 3, 5, false }, { SK_DELTA, 11, 0, false },
        { SK_NEIGHBOUR, 6, 0, false }, { SK_WORDCAESAR, 5, 1, true } };
    printf("\n[exhaustive variants, BLIND default sweep, %d letters]\n", n);
    for (int e = 0; e < 5; e++) {
        memset(&k, 0, sizeof k); k.p[0] = E[e].p0; k.p[1] = E[e].p1; k.wl = wl; k.nw = NW;
        f = solve(E[e].v, &k, -1, E[e].spaced, 0, 0, false, 0, 0, &secs);
        printf("  %-11s: %.1f%%  [%.1fs]\n", sk_variant_name(E[e].v), 100 * f, secs);
        CHECK(f > 0.99, "%s blind %.1f%%", sk_variant_name(E[e].v), 100 * f);
    }
    int ta[26], tb[26], sub[26];
    kw_alpha("GRANITE", ta); kw_alpha("VELVET", tb); kw_alpha("SHADOW", sub);
    memset(&k, 0, sizeof k); k.tabA = ta; k.tabB = tb;
    f = solve(SK_PARITY, &k, SK_PARITY, false, 0, 0, false, 0, 0, &secs);
    printf("\n[parity (pinned variant)]: %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "parity %.1f%%", 100 * f);
    memset(&k, 0, sizeof k); k.sub = sub; k.p[0] = 7; k.p[1] = -3; k.p[2] = 9;
    f = solve(SK_PROGSTEP, &k, SK_PROGSTEP, false, 7, -3, false, 0, 0, &secs);
    printf("[progstep block 7 step -3 pinned]: %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "progstep %.1f%%", 100 * f);
    memset(&k, 0, sizeof k); k.seed = 1234567u;
    f = solve(SK_NOISE, &k, SK_NOISE, false, 0, 0, true, 1u, 20000000u, &secs);
    printf("[noise, crib-filtered scan 1..2e7]: %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.999, "noise crib %.1f%%", 100 * f);
    f = solve(SK_NOISE, &k, SK_NOISE, false, 0, 0, false, 1u, 20000000u, &secs);
    printf("[noise, blind scan 1..2e7]: %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.999, "noise blind %.1f%%", 100 * f);

    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
