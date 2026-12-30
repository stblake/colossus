//
//  In-process solver tests for the keyless / small-parameter transpositions (TYPE transkeyless).
//  Plants each variant with kt_perm (pinned to the cipher generator by test_keyless_trans.c) on
//  English text and solves BLIND over every variant (deterministic exhaustive), then checks the
//  real Kryptos K3 (inscription+rotation) and the null cipher (pinned variant).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "keyless_trans.h"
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

static const char *K3_CT =
    "ENDYAHROHNLSRHEOCPTEOIBIDYSHNAIACHTNREYULDSLLSLLNOHSNOSMRWXMNETPRNGATIHNRARPESLNNELEBLPIIACAEWMTWNDITEENRAHCTENEUDRETNHAEOETFOLSEDTIWENHAEIOYTEYQHEENCTAYCREIFTBRSPAMHNEWENATAMATEGYEERLBTEEFOASFIOTUETUAEOTOARMAEERTNRTIBSEDDNIAAHTTMSTEWPIEROAGRIEWFEBAECTDDHILCEIHSITEGOEAOSDDRYDLORITRKLMLEHAGTDHARDPNEOHMGFMFEUHEECDMRIPFEIMEHNLSSTTRTVDOHW";
static const char *K3_PT =
    "SLOWLYDESPARATLYSLOWLYTHEREMAINSOFPASSAGEDEBRISTHATENCUMBEREDTHELOWERPARTOFTHEDOORWAYWASREMOVEDWITHTREMBLINGHANDSIMADEATINYBREACNINTHEUPPERLEFTHANDCORNERANDTHENWIDENINGTHEHOLEALITTLEIINSERTEDTHECANDLEANDPEEREDINTHEHOTAIRESCAPINGFROMTHECHAMBERCAUSEDTHEFLAMETOFLICKERBUTPRESENTLYDETAILSOFTHEROOMWITHINEMERGEDFROMTHEMISTXCANYOUSEEANYTHINGQ";

static double solve_frac(const char *cs, const int prep[], int n, int variant, double *secs, int *mlen) {
    ColossusConfig cfg;
    init_config(&cfg);
    cfg.cipher_type = TRANSKEYLESS;
    cfg.ngram_size = NGRAM_SIZE;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.kt_variant = variant;
    SolveResult res;
    memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout);
    int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { /* proceed */ }
    seed_rand(1);
    solve_cipher((char *) cs, (char *) "", &cfg, &shared, &res);
    fflush(stdout);
    dup2(saved, fileno(stdout));
    close(saved);
    clearerr(stdout);
    if (secs) *secs = wall_time_sec() - t0;
    if (mlen) *mlen = res.decrypted_len;
    if (!res.solved || res.decrypted_len != n) return 0.0;
    int ok = 0;
    for (int i = 0; i < n; i++) if (res.decrypted[i] == prep[i]) ok++;
    return (double) ok / n;
}

static void test_registry(void) {
    ColossusConfig cfg;
    init_config(&cfg); cfg.cipher_type = TRANSKEYLESS; cfg.method = METHOD_DEFAULT;
    CHECK(apply_cipher_defaults(&cfg, false), "transkeyless: no registry entry");
    CHECK(cfg.n_restarts == 1, "transkeyless registry restarts %d", cfg.n_restarts);
}

static void test_blind_variants(void) {
    printf("\n[BLIND over every variant, 160 letters]\n");
    int n = 160, pt[256], ct[256], perm[256];
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    struct { int v; int p[4]; } T[] = {
        { KT_SKIP, {23} }, { KT_SKIP, {40} }, { KT_REVERSE, {0} }, { KT_PAIRSWAP, {0} },
        { KT_FARO, {0, 5} }, { KT_FARO, {1, 3} }, { KT_JOSEPHUS, {9} },
        { KT_ROUTE, {8, KT_ROUTE_SPIRAL} }, { KT_ROUTE, {10, KT_ROUTE_DIAGONAL} },
        { KT_ROUTE, {7, KT_ROUTE_SNAKE_COLUMNS} }, { KT_SCYTALE, {6} },
        { KT_KNIGHT, {9, 17, 1, 2} }, { KT_INSCRIPTION, {16, KT_ROT_CW90, 8, KT_ROT_CW270} },
    };
    for (size_t t = 0; t < sizeof T / sizeof T[0]; t++) {
        if (kt_perm(T[t].v, n, T[t].p, NULL, 0, perm) != 0) { CHECK(0, "plant %zu invalid", t); continue; }
        kt_apply(pt, n, perm, ct);
        char cs[300]; for (int i = 0; i < n; i++) cs[i] = 'A' + ct[i]; cs[n] = 0;
        double secs, f = solve_frac(cs, pt, n, -1, &secs, NULL);
        printf("  %-12s p=%d,%d,%d,%d: %.1f%%  [%.2fs]\n", kt_variant_name(T[t].v),
            T[t].p[0], T[t].p[1], T[t].p[2], T[t].p[3], 100 * f, secs);
        CHECK(f > 0.99, "%s blind recovery only %.1f%%", kt_variant_name(T[t].v), 100 * f);
    }
}

static void test_words(void) {
    printf("\n[word-aware variants, spaced ciphertext]\n");
    const char *words[] = { "WHEN", "IN", "THE", "COURSE", "OF", "HUMAN", "EVENTS", "IT", "BECOMES",
        "NECESSARY", "FOR", "ONE", "PEOPLE", "TO", "DISSOLVE", "THE", "POLITICAL", "BANDS", "WHICH",
        "HAVE", "CONNECTED", "THEM", "WITH", "ANOTHER" };
    int nw = (int) (sizeof words / sizeof words[0]), wl[64], n = 0, pt[256], ct[256], perm[256];
    for (int w = 0; w < nw; w++) { wl[w] = (int) strlen(words[w]); for (int j = 0; j < wl[w]; j++) pt[n++] = words[w][j] - 'A'; }
    struct { int v; int p[4]; const char *name; } T[] = { { KT_REVWORDS, {0}, "revwords" }, { KT_WORDCOL, {4, 17}, "wordcol K=4" } };
    for (int t = 0; t < 2; t++) {
        kt_perm(T[t].v, n, T[t].p, wl, nw, perm);
        kt_apply(pt, n, perm, ct);
        char cs[400]; int o = 0, base = 0;
        for (int w = 0; w < nw; w++) { if (w) cs[o++] = ' '; for (int j = 0; j < wl[w]; j++) cs[o++] = 'A' + ct[base + j]; base += wl[w]; }
        cs[o] = 0;
        double secs, f = solve_frac(cs, pt, n, -1, &secs, NULL);
        printf("  %-12s: %.1f%%  [%.2fs]\n", T[t].name, 100 * f, secs);
        CHECK(f > 0.99, "%s recovery only %.1f%%", T[t].name, 100 * f);
    }
}

static void test_k3(void) {
    printf("\n[real Kryptos K3, 336 letters, BLIND]\n");
    int n = (int) strlen(K3_PT), pt[400];
    for (int i = 0; i < n; i++) pt[i] = K3_PT[i] - 'A';
    double secs, f = solve_frac(K3_CT, pt, n, -1, &secs, NULL);
    printf("  K3: %.1f%%  [%.2fs]\n", 100 * f, secs);
    CHECK(f > 0.999, "K3 recovery only %.1f%%", 100 * f);
}

static void test_null(void) {
    printf("\n[null cipher (pinned variant), every 5th letter, 300 cipher letters]\n");
    int n = 60, ct[400], pt[64];
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    // Fillers: a fixed pseudo-random letter stream (not English).
    uint32_t r = 12345u;
    for (int i = 0; i < 5 * n; i++) { r = r * 1103515245u + 12345u; ct[i] = (int) ((r >> 16) % 26); }
    for (int i = 0; i < n; i++) ct[5 * i + 2] = pt[i];          // place 3 of each block of 5
    char cs[400]; for (int i = 0; i < 5 * n; i++) cs[i] = 'A' + ct[i]; cs[5 * n] = 0;
    double secs; int m;
    double f = solve_frac(cs, pt, n, KT_NULLNTH, &secs, &m);
    printf("  null every 5th, place 3: %.1f%% (len %d)  [%.2fs]\n", 100 * f, m, secs);
    CHECK(f > 0.99, "null-nth recovery only %.1f%%", 100 * f);
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams(NGRAM_FILE, NGRAM_SIZE, false);
    shared.dict = NULL; shared.n_dict_words = 0; shared.max_dict_word_len = 0;
    if (!shared.ngram_data) { printf("cannot load %s\n", NGRAM_FILE); return 1; }
    test_registry();
    test_blind_variants();
    test_words();
    test_k3();
    test_null();
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
