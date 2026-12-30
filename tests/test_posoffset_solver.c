//
//  In-process solver tests for the position-offset polyalphabetic family (TYPE posoffset).
//
//  Framework-free: build with `make testopt` (colossus.c compiled with -DCOLOSSUS_NO_MAIN; this
//  file drives solve_cipher directly). A fixed seed makes every stochastic solve deterministic.
//  Ciphers are planted with posoff_encrypt, which test_posoffset.c pins byte-for-byte to David
//  Oranchak's cipher generator (js/ciphers_offset.js).
//
//    1. registry validation;
//    2. capability: the four straight schemes (Vig/Beau/Porta/Autokey) with a KNOWN offset;
//    3. length cliff (Vigenere, known offset);
//    4. BLIND offset for the decoupled straight schemes (Vig/Beau): the offset-removed columnar
//       IoC ranks the true (offset, P) -- the plaintext must come back (an offset term whose
//       modulus divides P is absorbed into the key, so an EQUIVALENT offset/indicator is fine);
//    5. keyed Quagmire III at all three placements (known offset, P and keyword length pinned)
//       plus a characterised Q1/Q2/Q4 line;
//    6. BLIND offset for the decoupled keyed scheme (Quagmire III, offset on the ciphertext);
//    7. non-decoupled blind (Porta, the key-letter placement): characterised with -posmoduli;
//    8. per-method calibration (anneal / shotgun / pso).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "posoffset.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

#define NGRAM_FILE "ngram_data/english/english_quadgrams.txt"
#define NGRAM_SIZE 4
static SharedData shared;

static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE"
    "ANDEQUALSTATIONTOWHICHTHELAWSOFNATUREANDOFNATURESGODENTITLETHEMADECENTRESPECTTOTHE"
    "OPINIONSOFMANKINDREQUIRESTHATTHEYSHOULDDECLARETHECAUSESWHICHIMPELTHEMTOTHESEPARATION";

typedef struct {
    int base, place;
    const char *kw1, *kw2, *ind;
    const char *offset; int origin;
} Plant;

static int plant(const Plant *pl, int plen, int prepared[], char cs[], int *P_out) {
    int n = 0;
    for (int i = 0; PLAINTEXT[i] && n < plen; i++) prepared[n++] = PLAINTEXT[i] - 'A';
    int AP[26], AC[26], sh[MAX_CYCLEWORD_LEN];
    int P = posoff_key_from_words(pl->base, pl->kw1, pl->kw2, pl->ind, AP, AC, sh);
    PosOffset o; posoff_parse(pl->offset, &o); o.origin = pl->origin;
    static int O[MAX_CIPHER_LENGTH], ct[MAX_CIPHER_LENGTH];
    posoff_offsets(&o, n, O);
    posoff_encrypt(ct, prepared, n, pl->base, pl->place, AP, AC, sh, P, O);
    for (int i = 0; i < n; i++) cs[i] = 'A' + ct[i];
    cs[n] = '\0';
    if (P_out) *P_out = P;
    return n;
}

typedef struct {
    bool known_offset;          // pass -posoffset / -posorigin
    const char *moduli;         // -posmoduli (NULL = none)
    int period;                 // pin P (0 = sweep)
    int kwlen;                  // pin keyword length (0 = default range)
    int restarts, climbs;       // 0 = registry
    int topk;                   // -postopk (0 = default)
    int method;
} Opts;

static double solve_frac(const char *cs, const int prepared[], int n, const Plant *pl,
                         const Opts *op, uint32_t seed, double *secs) {
    ColossusConfig cfg;
    init_config(&cfg);
    cfg.cipher_type = POSOFFSET;
    cfg.ngram_size = NGRAM_SIZE;
    cfg.method = op->method;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.posoff_base = pl->base;
    cfg.posoff_place = pl->place;
    if (op->known_offset) {
        snprintf(cfg.posoff_str, sizeof cfg.posoff_str, "%s", pl->offset);
        cfg.posoff_present = true;
        cfg.posoff_origin = pl->origin; cfg.posoff_origin_present = true;
    }
    if (op->moduli) {
        snprintf(cfg.posoff_moduli, sizeof cfg.posoff_moduli, "%s", op->moduli);
        cfg.posoff_moduli_present = true;
    }
    if (op->period > 0) { cfg.cycleword_len_present = true; cfg.cycleword_len = op->period; }
    if (op->kwlen > 0) { cfg.min_keyword_len = op->kwlen; cfg.plaintext_max_keyword_len = op->kwlen + 1; }
    if (op->restarts > 0) cfg.n_restarts = op->restarts;
    if (op->climbs > 0) cfg.n_hill_climbs = op->climbs;
    if (op->topk > 0) cfg.posoff_topk = op->topk;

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
    for (int i = 0; i < n; i++) if (res.decrypted[i] == prepared[i]) ok++;
    return (double) ok / n;
}

static void test_registry(void) {
    ColossusConfig cfg;
    init_config(&cfg); cfg.cipher_type = POSOFFSET; cfg.method = METHOD_DEFAULT;
    CHECK(apply_cipher_defaults(&cfg, false), "posoffset: no registry entry");
    CHECK(cfg.n_restarts == 10 && cfg.n_hill_climbs == 1000,
          "posoffset registry wrong: %dx%d", cfg.n_restarts, cfg.n_hill_climbs);
}

static const Plant STRAIGHT[4] = {
    { POFF_BASE_VIG,   POFF_PLACE_CT,  "", "", "PALIMPSEST", "+5-12", 1 },
    { POFF_BASE_BEAU,  POFF_PLACE_CT,  "", "", "LAYERTWO",   "+3-17", 0 },
    { POFF_BASE_PORTA, POFF_PLACE_KEY, "", "", "SHADOW",     "+4+11", 1 },
    { POFF_BASE_AUTO,  POFF_PLACE_CT,  "", "", "LUCID",      "+6",    0 },
};

static void test_straight_known(void) {
    printf("\n[straight schemes, known offset, P swept, 150 letters]\n");
    for (int k = 0; k < 4; k++) {
        int prep[MAX_CIPHER_LENGTH]; char cs[MAX_CIPHER_LENGTH];
        int n = plant(&STRAIGHT[k], 150, prep, cs, NULL);
        Opts op = { .known_offset = true, .method = METHOD_DEFAULT };
        double secs, f = solve_frac(cs, prep, n, &STRAIGHT[k], &op, 0x5001u + k, &secs);
        printf("  %-9s: %.1f%%  [%.1fs]\n", posoff_base_name(STRAIGHT[k].base), 100 * f, secs);
        CHECK(f > 0.95, "%s known-offset recovery only %.1f%%", posoff_base_name(STRAIGHT[k].base), 100 * f);
    }
}

static void test_length_cliff(void) {
    printf("\n[length cliff, vigenere P=10, known offset]\n");
    int lens[] = { 50, 70, 100, 150 };
    for (int k = 0; k < 4; k++) {
        int prep[MAX_CIPHER_LENGTH]; char cs[MAX_CIPHER_LENGTH];
        int n = plant(&STRAIGHT[0], lens[k], prep, cs, NULL);
        Opts op = { .known_offset = true, .method = METHOD_DEFAULT };
        double secs, f = solve_frac(cs, prep, n, &STRAIGHT[0], &op, 0x5100u + k, &secs);
        printf("  %4d letters: %.1f%%  [%.1fs]\n", n, 100 * f, secs);
        if (lens[k] >= 100) CHECK(f > 0.95, "vig cliff @%d only %.1f%%", n, 100 * f);
    }
}

static void test_blind_straight(void) {
    printf("\n[BLIND offset, decoupled straight schemes, 200 letters]\n");
    for (int k = 0; k < 2; k++) {
        int prep[MAX_CIPHER_LENGTH]; char cs[MAX_CIPHER_LENGTH];
        int n = plant(&STRAIGHT[k], 200, prep, cs, NULL);
        Opts op = { .method = METHOD_DEFAULT };
        double secs, f = solve_frac(cs, prep, n, &STRAIGHT[k], &op, 0x5200u + k, &secs);
        printf("  %-9s: %.1f%%  [%.1fs]\n", posoff_base_name(STRAIGHT[k].base), 100 * f, secs);
        CHECK(f > 0.95, "%s blind-offset recovery only %.1f%%", posoff_base_name(STRAIGHT[k].base), 100 * f);
    }
}

static void test_keyed_known(void) {
    printf("\n[keyed Quagmire, known offset, P + keyword length pinned, 200 letters]\n");
    const Plant Q[] = {
        { POFF_BASE_Q3, POFF_PLACE_CT,  "KRYPTOS", "", "ABSCISSA", "-7+9", 0 },
        { POFF_BASE_Q3, POFF_PLACE_PT,  "KRYPTOS", "", "ABSCISSA", "-7+9", 0 },
        { POFF_BASE_Q3, POFF_PLACE_KEY, "KRYPTOS", "", "ABSCISSA", "-7+9", 0 },
        { POFF_BASE_Q1, POFF_PLACE_PT,  "KRYPTOS", "", "ABSCISSA", "+5-12", 1 },
        { POFF_BASE_Q2, POFF_PLACE_KEY, "KRYPTOS", "", "ABSCISSA", "+5-12", 1 },
        { POFF_BASE_Q4, POFF_PLACE_CT,  "KRYPTOS", "PALIMPSEST", "ABSCISSA", "+5-12", 1 },
    };
    for (size_t k = 0; k < sizeof Q / sizeof Q[0]; k++) {
        int prep[MAX_CIPHER_LENGTH]; char cs[MAX_CIPHER_LENGTH]; int P;
        int n = plant(&Q[k], 200, prep, cs, &P);
        // The pt placement on a keyed PLAINTEXT alphabet (Q1/Q3/Q4) puts the offset in straight
        // space BETWEEN the two keyed lookups, a rougher landscape: ~5x the restarts of ct/key.
        bool rough = (Q[k].place == POFF_PLACE_PT && Q[k].base != POFF_BASE_Q2);
        Opts op = { .known_offset = true, .period = P, .kwlen = 7, .restarts = rough ? 1000 : 200,
                    .climbs = 1000, .method = METHOD_DEFAULT };
        double secs, f = solve_frac(cs, prep, n, &Q[k], &op, 0x5300u + (uint32_t) k, &secs);
        printf("  %s/%s: %.1f%%  [%.1fs]\n", posoff_base_name(Q[k].base), posoff_place_name(Q[k].place),
               100 * f, secs);
        if (Q[k].base == POFF_BASE_Q3)       // Q3 is asserted; Q1/Q2/Q4 are characterised
            CHECK(f > 0.95, "q3/%s known-offset recovery only %.1f%%", posoff_place_name(Q[k].place), 100 * f);
    }
}

static void test_blind_keyed(void) {
    printf("\n[BLIND offset, Quagmire III offset on ct (decoupled), kwlen pinned, 200 letters]\n");
    const Plant q = { POFF_BASE_Q3, POFF_PLACE_CT, "KRYPTOS", "", "ABSCISSA", "-7+9", 0 };
    int prep[MAX_CIPHER_LENGTH]; char cs[MAX_CIPHER_LENGTH];
    int n = plant(&q, 200, prep, cs, NULL);
    Opts op = { .kwlen = 7, .restarts = 200, .climbs = 1000, .topk = 4, .method = METHOD_DEFAULT };
    double secs, f = solve_frac(cs, prep, n, &q, &op, 0x5400u, &secs);
    printf("  q3/ct blind offset (top-4 ranked): %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "q3/ct blind-offset recovery only %.1f%%", 100 * f);
}

static void test_nondecoupled(void) {
    printf("\n[non-decoupled scheme (Porta key letter), moduli pinned, signs/origin swept, 200 letters]\n");
    int prep[MAX_CIPHER_LENGTH]; char cs[MAX_CIPHER_LENGTH];
    int n = plant(&STRAIGHT[2], 200, prep, cs, NULL);
    Opts op = { .moduli = "4,11", .method = METHOD_DEFAULT };
    double secs, f = solve_frac(cs, prep, n, &STRAIGHT[2], &op, 0x5500u, &secs);
    printf("  porta, -posmoduli 4,11: %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "porta moduli-pinned recovery only %.1f%%", 100 * f);
}

static void test_methods(void) {
    printf("\n[per-method, vigenere, known offset, 120 letters]\n");
    struct { int m; const char *name; } M[] = {
        { METHOD_DEFAULT, "anneal " }, { METHOD_SHOTGUN, "shotgun" }, { METHOD_PSO, "pso    " } };
    // PSO is calibrated at P pinned: its swarm is per config, so a P sweep multiplies it (~90s).

    int prep[MAX_CIPHER_LENGTH]; char cs[MAX_CIPHER_LENGTH];
    int n = plant(&STRAIGHT[0], 120, prep, cs, NULL);
    for (int k = 0; k < 3; k++) {
        Opts op = { .known_offset = true, .period = 10, .method = M[k].m };
        double secs, f = solve_frac(cs, prep, n, &STRAIGHT[0], &op, 0x5600u + k, &secs);
        printf("  %s: %.1f%%  [%.1fs]\n", M[k].name, 100 * f, secs);
        if (M[k].m == METHOD_DEFAULT) CHECK(f > 0.95, "default method only %.1f%%", 100 * f);
    }
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams(NGRAM_FILE, NGRAM_SIZE, false);
    shared.dict = NULL; shared.n_dict_words = 0; shared.max_dict_word_len = 0;
    if (!shared.ngram_data) { printf("cannot load %s\n", NGRAM_FILE); return 1; }

    test_registry();
    test_straight_known();
    test_length_cliff();
    test_blind_straight();
    test_keyed_known();
    test_blind_keyed();
    test_nondecoupled();
    test_methods();

    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
