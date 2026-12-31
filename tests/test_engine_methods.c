//
//  In-process tests for the cipher-agnostic ENGINE search options added on top of the
//  shotgun / anneal / PSO drivers (src/core/engine.c):
//    -autotemp        calibrate init_temp per config from sampled one-move deltas
//    -kick K          iterated-local-search restarts from a perturbed best state
//    -method pt       parallel tempering (replica exchange)
//
//  Framework-free: build with `make testopt`. colossus.c is compiled with -DCOLOSSUS_NO_MAIN
//  and this file supplies its own main, driving solve_cipher directly at fixed seeds.
//
//  The vehicle is the Aristocrat (type 79): cheap, reliable, and it rides the INCREMENTAL
//  fast path + scratch_clone hooks, so it also exercises the PT driver's per-worker scratch
//  clone. Checks:
//    1. flags-off isolation: the new knobs' parameters (pt_replicas, pt_exchange, kick_prob,
//       auto_temp_accept) are inert while their feature is off -- the default solve is
//       bit-identical with them perturbed (the guarantee that keeps run_tests.sh at 100%);
//    2. PT determinism: -method pt gives the SAME result at -nthreads 1, 2 and 4 (replicas
//       own their RNG streams; only the main thread draws for swaps);
//    3. recovery: each option solves a ~120-letter Aristocrat (best of 2 seeds > 98%);
//    4. -halving: a blind-period Autokey (12 primer lengths swept, all climbed) is recovered
//       with successive halving at the flat sweep's total budget, and the flat sweep at the
//       same budget is printed for comparison.
//
//  Run from the source directory so the n-gram table is found in the cwd.
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include <unistd.h>

static int failures = 0;
static int checks = 0;

#define CHECK(cond, ...) do { \
    checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
} while (0)

#define NGRAM_FILE "ngram_data/english/english_quadgrams.txt"
#define NGRAM_SIZE 4

static SharedData shared;

static const char *PLAINTEXT =
    "it is a truth universally acknowledged that a single man in possession of a good fortune must "
    "be in want of a wife however little known the feelings or views of such a man may be on his "
    "first entering a neighbourhood this truth is so well fixed in the minds of the surrounding "
    "families that he is considered the rightful property of some one or other of their daughters";

// Plant a spaced Aristocrat (K2 keyed ciphertext alphabet) of ~pt_len letters.
static int plant(const char *kw, int pt_len, int prepared[], char cipher_str[]) {
    int cmap[26];
    aristocrat_build_map(ARIST_K2, kw, kw, 5, cmap);
    int n = 0, cn = 0; bool prev_space = false;
    for (int i = 0; PLAINTEXT[i] && n < pt_len; i++) {
        char c = PLAINTEXT[i];
        if (c == ' ') { prev_space = true; continue; }
        int idx = g_char_to_idx[(int) toupper((unsigned char) c)];
        if (idx < 0 || idx >= 26) continue;
        if (prev_space && n > 0) cipher_str[cn++] = ' ';
        cipher_str[cn++] = index_to_char(cmap[idx]);
        prepared[n++] = idx;
        prev_space = false;
    }
    cipher_str[cn] = '\0';
    return n;
}

typedef void (*CfgTweak)(ColossusConfig *cfg);

// Solve with the Aristocrat registry schedule (optionally scaled down), apply `tweak`, and
// return the SolveResult. stdout is silenced during the solve.
static void solve(const char *cs, uint32_t seed, int restarts, int climbs, CfgTweak tweak,
                  SolveResult *res) {
    ColossusConfig cfg;
    init_config(&cfg);
    cfg.cipher_type = ARISTOCRAT;
    cfg.ngram_size = NGRAM_SIZE;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    if (restarts > 0) cfg.n_restarts = restarts;
    if (climbs > 0) cfg.n_hill_climbs = climbs;
    if (tweak) tweak(&cfg);

    fflush(stdout);
    int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { /* proceed */ }
    seed_rand(seed);
    solve_cipher((char *) cs, (char *) "", &cfg, &shared, res);
    fflush(stdout);
    dup2(saved, fileno(stdout));
    close(saved);
    clearerr(stdout);
}

static double frac_of(const SolveResult *r, const int prepared[], int n) {
    if (!r->solved || r->decrypted_len != n) return 0.0;
    int ok = 0;
    for (int i = 0; i < n; i++) if (r->decrypted[i] == prepared[i]) ok++;
    return (double) ok / (double) n;
}

static bool same_result(const SolveResult *a, const SolveResult *b) {
    if (a->solved != b->solved || a->decrypted_len != b->decrypted_len) return false;
    if (a->score != b->score) return false;
    for (int i = 0; i < a->decrypted_len; i++) if (a->decrypted[i] != b->decrypted[i]) return false;
    return true;
}

// --- tweaks -------------------------------------------------------------------

static void t_inert(ColossusConfig *c) {
    c->pt_replicas = 13; c->pt_exchange = 7; c->pt_fixed = true; c->pt_spread = 3.0;
    c->halving_eta = 5;
    c->kick_prob = 0.9; c->auto_temp_accept = 0.2;
}
static void t_autotemp(ColossusConfig *c) { c->auto_temp = true; }
static void t_kick(ColossusConfig *c)     { c->kick_max = 5; }
static int g_threads = 1;
static void t_pt(ColossusConfig *c) {
    c->method = METHOD_PT; c->pt_replicas = 4; c->n_threads = g_threads;
}

// --- 1. flags-off isolation -----------------------------------------------------

static void test_flags_off(const char *cs) {
    static SolveResult a, b;
    solve(cs, 0xBEEFu, 4, 40000, NULL, &a);
    solve(cs, 0xBEEFu, 4, 40000, t_inert, &b);
    printf("[flags off] default vs inert-knobs: %s\n", same_result(&a, &b) ? "identical" : "DIFFER");
    CHECK(same_result(&a, &b), "inert knobs changed a default solve (features must be off by default)");
}

// --- 2. PT determinism across thread counts --------------------------------------

static void test_pt_determinism(const char *cs) {
    static SolveResult r[3];
    int ts[3] = { 1, 2, 4 };
    for (int i = 0; i < 3; i++) {
        g_threads = ts[i];
        solve(cs, 0x1234u, 1, 20000, t_pt, &r[i]);
    }
    g_threads = 1;
    bool ok = same_result(&r[0], &r[1]) && same_result(&r[0], &r[2]);
    printf("[pt determinism] -nthreads 1/2/4: %s (score %.4f)\n", ok ? "identical" : "DIFFER", r[0].score);
    CHECK(ok, "-method pt result depends on -nthreads");
}

// --- 3. recovery ------------------------------------------------------------------

static void test_recovery(const char *cs, const int prepared[], int n) {
    struct { const char *name; CfgTweak t; int r, h; } v[] = {
        { "autotemp", t_autotemp, 0, 0 },
        { "kick 5",   t_kick,     0, 0 },
        { "pt x4",    t_pt,       3, 200000 },
    };
    printf("\n[recovery @ %d letters, best of 2 seeds]\n", n);
    for (size_t i = 0; i < sizeof v / sizeof v[0]; i++) {
        double best = 0.0;
        for (int s = 0; s < 2; s++) {
            static SolveResult res;
            solve(cs, 0xC0DEu + 31u * (uint32_t) s, v[i].r, v[i].h, v[i].t, &res);
            double f = frac_of(&res, prepared, n);
            if (f > best) best = f;
        }
        printf("  %-9s : %.1f%%\n", v[i].name, 100.0 * best);
        CHECK(best > 0.98, "%s recovery only %.1f%%", v[i].name, 100.0 * best);
    }
}

// --- 4. successive halving on a blind-period Autokey --------------------------------

static const char *AK_PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVE"
    "THEPOLITICALBANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHE"
    "POWERSOFTHEEARTHTHESEPARATEANDEQUALSTATIONTOWHICHTHELAWSOFNATUREENTITLE";

static double autokey_solve(const char *cs, const int P[], int len, bool halving, uint32_t seed) {
    ColossusConfig cfg;
    init_config(&cfg);
    cfg.cipher_type = AUTOKEY_0;
    cfg.ngram_size = NGRAM_SIZE;
    cfg.n_restarts = 40;
    cfg.n_hill_climbs = 1500;
    cfg.max_cycleword_len = 12;           // primer lengths 1..12 swept, all climbed
    cfg.dictionary_present = false;
    cfg.halving = halving;
    strcpy(cfg.ciphertext_file, "in-process-test");

    SolveResult res;
    fflush(stdout);
    int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { /* proceed */ }
    seed_rand(seed);
    solve_cipher((char *) cs, (char *) "", &cfg, &shared, &res);
    fflush(stdout);
    dup2(saved, fileno(stdout));
    close(saved);
    clearerr(stdout);
    if (!res.solved || res.decrypted_len != len) return 0.0;
    int ok = 0;
    for (int i = 0; i < len; i++) if (res.decrypted[i] == P[i]) ok++;
    return (double) ok / (double) len;
}

static void test_halving(void) {
    int len = (int) strlen(AK_PLAINTEXT);
    static int P[MAX_CIPHER_LENGTH], C[MAX_CIPHER_LENGTH];
    static char cs[MAX_CIPHER_LENGTH];
    int ptkw[ALPHABET_SIZE], ctkw[ALPHABET_SIZE];
    int primer[7] = { 10, 17, 24, 15, 19, 14, 18 };   // KRYPTOS
    ord((char *) AK_PLAINTEXT, P);
    straight_alphabet(ptkw, ALPHABET_SIZE);
    straight_alphabet(ctkw, ALPHABET_SIZE);
    ColossusConfig ecfg;
    init_config(&ecfg);
    ecfg.cipher_type = AUTOKEY_0;
    autokey_encrypt(&ecfg, C, P, len, ptkw, ctkw, primer, 7);
    for (int i = 0; i < len; i++) cs[i] = (char) ('A' + C[i]);
    cs[len] = '\0';

    printf("\n[halving: blind-period autokey (primer 7, lengths 1..12), 40x1500 per config]\n");
    double best_h = 0.0, best_f = 0.0;
    for (int s = 0; s < 2; s++) {
        double fh = autokey_solve(cs, P, len, true, 0xA0Du + 7u * (uint32_t) s);
        double ff = autokey_solve(cs, P, len, false, 0xA0Du + 7u * (uint32_t) s);
        printf("  seed %d : halving %.1f%%   flat %.1f%%\n", s, 100.0 * fh, 100.0 * ff);
        if (fh > best_h) best_h = fh;
        if (ff > best_f) best_f = ff;
    }
    CHECK(best_h > 0.98, "halving autokey recovery only %.1f%%", 100.0 * best_h);
}

int main(void) {
    init_alphabet(NULL);                        // full 26-letter alphabet
    g_ngram_logprob = true;                     // the Aristocrat rides -logprob quadgrams
    shared.ngram_data = load_ngrams(NGRAM_FILE, NGRAM_SIZE, false);
    shared.dict = NULL; shared.n_dict_words = 0; shared.max_dict_word_len = 0;
    if (!shared.ngram_data) { printf("FAIL: cannot load %s (run from the repo root)\n", NGRAM_FILE); return 1; }

    static int prepared[MAX_CIPHER_LENGTH];
    static char cs[MAX_CIPHER_LENGTH];
    int n = plant("KRYPTOS", 120, prepared, cs);

    test_flags_off(cs);
    test_pt_determinism(cs);
    test_recovery(cs, prepared, n);
    test_halving();

    printf("\n%d/%d checks passed\n", checks - failures, checks);
    return failures ? 1 : 0;
}
