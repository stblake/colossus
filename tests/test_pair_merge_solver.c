//
//  Solver regressions for the pair-merge (two-stream unit) transposition
//  (pair_merge_solver.c: pair_merge_viterbi / pair_merge_search).
//
//  Framework-free: build with `make testopt` (run from the repo root; loads
//  ngram_data/english/english_spaces_sixgrams.ngbin and OxfordEnglishWords.txt).
//
//  Each case enciphers an original Da Vinci-themed passage (written for these tests) with
//  a planted grid / unit / reading order / row split and a seeded random dealing, then:
//   1. Viterbi optimality: in the true configuration the Viterbi score is >= the score of
//      the TRUE merge pattern (pair_merge_score_pattern, the same model), and its own
//      pattern rescores to exactly its reported score. With and without the dictionary.
//      (This caught a state-cap bug: a word-break run can make a context span more units
//      than the old 2^ceil((N-1)/unit) bound, silently dropping the true path.)
//   2. Exact plaintext recovery in the true configuration.
//   3. Blind selection: pair_merge_search over all row splits, unit sizes 1..3 and both
//      reading orders returns the planted configuration and the exact plaintext. Case B
//      (row order, unit 3) is the MDL guard: without the log10 C(n, k) term unit 1 can
//      always match or beat unit 3 in row order and wins by overfitting.
//      The row split must be the planted one or an equivalent that decrypts exactly.
//   4. Threading: the search result is identical for 2 and 8 threads.
//

#include "colossus.h"
#include "pair_merge_solver.h"

static int failures = 0;
static int checks = 0;

#define CHECK(cond, ...) do { \
    checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
} while (0)

typedef struct {
    const char *name, *pt;
    int width, unit, order, mask;     // planted configuration (mask bit r = row r in A)
    unsigned seed;
} Case;

static const Case CASES[] = {
    // jarl layout: 6 x 28, pairs, column order, stream A = rows 1 and 4.
    { "A jarl 6x28 u2 col", "THE OLD CURATOR HID A CODE BEHIND THE PAINTING. ONLY A SCHOLAR OF "
      "LEONARDO COULD READ THE MIRROR WRITING. THE KEY LAY UNDER THE GLASS PYRAMID IN THE HEART "
      "OF OLD PARIS.", 28, 2, PM_ORDER_COL, 0x09, 11u },
    // 8 x 30, triples, row order, stream A = rows 2, 5, 7.
    { "B 8x30 u3 row", "AT DUSK THE SCHOLAR WALKED THROUGH THE SILENT GALLERY OF THE LOUVRE. HE "
      "STUDIED THE SMILE OF THE MONA LISA AND NOTICED FAINT LETTERS WRITTEN BACKWARDS IN THE "
      "CORNER. HELD TO A MIRROR THEY SPELLED A RIDDLE ABOUT A ROSE AND AN ANCIENT CHAPEL.",
      30, 3, PM_ORDER_ROW, 0x52, 12u },
    // 10 x 22, pairs, column order, stream A = rows 1, 4, 8 ("LEFT. AGES": a period then a
    // space must score as one word break).
    { "C 10x22 u2 col", "LEONARDO FILLED HIS NOTEBOOKS WITH MACHINES AND SKETCHES WRITTEN FROM "
      "RIGHT TO LEFT. AGES LATER A YOUNG CRYPTOGRAPHER IN PARIS SPOTTED A PATTERN IN THE MARGINS "
      "AND BEGAN TO DECODE A MESSAGE HIDDEN FOR FIVE HUNDRED YEARS.", 22, 2, PM_ORDER_COL, 0x89, 13u },
};

// Same partition, either labelling (the search always puts row 0 in stream A).
static int same_split(int m1, int m2, int R) {
    int full = (1 << R) - 1;
    return m1 == m2 || m1 == (full ^ m2);
}

static void run_case(const Case *c, const SpacesNgramTable *tbl, const WordSet *ws, double pen) {
    int len = (int) strlen(c->pt), W = c->width, u = c->unit, R = len / W;
    static char ct[MAX_CIPHER_LENGTH], back[MAX_CIPHER_LENGTH];
    static unsigned char to_a[MAX_CIPHER_LENGTH], pat[MAX_CIPHER_LENGTH];
    static int symA[MAX_CIPHER_LENGTH], symB[MAX_CIPHER_LENGTH], pa[MAX_CIPHER_LENGTH], pb[MAX_CIPHER_LENGTH];

    CHECK(len % W == 0, "%s: plaintext length %d does not fill width %d", c->name, len, W);
    int rows_a[PM_MAX_ROWS], rows_b[PM_MAX_ROWS], n_a = 0, n_b = 0;
    for (int r = 0; r < R; r++) { if (c->mask >> r & 1) rows_a[n_a++] = r; else rows_b[n_b++] = r; }

    // Seeded dealing of exactly cap_a units to stream A.
    seed_rand(c->seed);
    int n_units = len / u, cap_a = n_a * (W / u);
    for (int k = 0; k < n_units; k++) to_a[k] = 0;
    for (int dealt = 0; dealt < cap_a; ) { int k = rand_int(0, n_units); if (!to_a[k]) { to_a[k] = 1; dealt++; } }
    CHECK(pair_merge_encrypt(c->pt, len, W, u, rows_a, n_a, c->order, to_a, ct) == 0, "%s: encrypt", c->name);

    int na = pair_merge_stream(W, u, rows_a, n_a, c->order, pa);
    int nb = pair_merge_stream(W, u, rows_b, n_b, c->order, pb);
    for (int k = 0; k < na; k++) for (int q = 0; q < u; q++) symA[k * u + q] = pair_merge_sym(ct[pa[k] + q]);
    for (int k = 0; k < nb; k++) for (int q = 0; q < u; q++) symB[k * u + q] = pair_merge_sym(ct[pb[k] + q]);

    // 1 + 2: optimality and recovery in the true configuration, with and without words.
    for (int use_dict = 0; use_dict <= 1; use_dict++) {
        const WordSet *w = use_dict ? ws : NULL;
        double p = use_dict ? pen : 0.0;
        double truth = pair_merge_score_pattern(symA, na, symB, nb, u, tbl, w, p, to_a);
        double vit = pair_merge_viterbi(symA, na, symB, nb, u, tbl, w, p, pat);
        double resc = pair_merge_score_pattern(symA, na, symB, nb, u, tbl, w, p, pat);
        CHECK(vit >= truth - 1e-6, "%s (dict=%d): Viterbi %.4f below the true merge %.4f",
              c->name, use_dict, vit, truth);
        CHECK(fabs(vit - resc) < 1e-6, "%s (dict=%d): Viterbi score %.4f != its pattern's %.4f",
              c->name, use_dict, vit, resc);
        if (use_dict) {
            pair_merge_decrypt(ct, len, W, u, rows_a, n_a, c->order, pat, back);
            CHECK(strcmp(back, c->pt) == 0, "%s: true-config Viterbi decrypt\n  got  %s\n  want %s",
                  c->name, back, c->pt);
        }
    }

    // 3 + 4: blind search (width fixed, as when the file gives the layout).
    int units[3] = {1, 2, 3}, orders[2] = {PM_ORDER_COL, PM_ORDER_ROW};
    static PMResult r1, r4;
    pair_merge_search(ct, len, W, W, units, 3, orders, 2, tbl, ws, pen, 2, &r1, false);
    pair_merge_search(ct, len, W, W, units, 3, orders, 2, tbl, ws, pen, 8, &r4, false);
    CHECK(r1.unit == u && r1.order == c->order,
          "%s: blind search chose unit %d order %d (want unit %d order %d)",
          c->name, r1.unit, r1.order, u, c->order);
    int ra[PM_MAX_ROWS], nra = 0;
    for (int r = 0; r < R; r++) if (r1.mask >> r & 1) ra[nra++] = r;
    pair_merge_decrypt(ct, len, r1.width, r1.unit, ra, nra, r1.order, r1.pattern, back);
    CHECK(strcmp(back, c->pt) == 0, "%s: blind decrypt\n  got  %s\n  want %s", c->name, back, c->pt);
    // The row split is identifiable only up to equivalence: in row order the leading rows
    // of the two streams can trade places when the dealing allows, and the merge just
    // reorders (case B picks rows {1,5,7} for the planted {2,5,7}; same plaintext). So
    // the split must be the planted one OR decrypt exactly (checked just above).
    CHECK(same_split(r1.mask, c->mask, R) || strcmp(back, c->pt) == 0,
          "%s: blind split 0x%x is neither the planted 0x%x nor an exact equivalent",
          c->name, r1.mask, c->mask);
    CHECK(r1.score == r4.score && r1.mask == r4.mask && r1.unit == r4.unit && r1.order == r4.order &&
          memcmp(r1.pattern, r4.pattern, (size_t) (len / r1.unit)) == 0,
          "%s: 2-thread and 8-thread searches differ", c->name);
    printf("  %-20s blind: unit %d, %s order, split 0x%x (planted 0x%x), score %.2f %s\n", c->name,
           r1.unit, r1.order == PM_ORDER_COL ? "column" : "row", r1.mask, c->mask, r1.score,
           strcmp(back, c->pt) == 0 ? "EXACT" : "WRONG");
}

int main(void) {
    init_alphabet(NULL);
    SpacesNgramTable *tbl = load_spaces_ngrams("ngram_data/english/english_spaces_sixgrams.ngbin", 6, false);
    if (!tbl) { printf("FAIL: could not load the spaces sixgram table (run from the repo root)\n"); return 1; }
    char **dict = NULL; int n_dict = 0, max_len = 0;
    load_dictionary("OxfordEnglishWords.txt", &dict, &n_dict, &max_len, false);
    if (!dict) { printf("FAIL: could not load OxfordEnglishWords.txt\n"); return 1; }
    WordSet *ws = word_set_build(dict, n_dict);

    for (size_t i = 0; i < sizeof CASES / sizeof CASES[0]; i++) run_case(&CASES[i], tbl, ws, 4.3);

    word_set_free(ws);
    free_dictionary(dict, n_dict);
    free_spaces_ngrams(tbl);
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
