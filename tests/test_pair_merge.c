//
//  Unit tests for the pair-merge (two-stream unit) transposition primitives
//  (pair_merge.c): grid layout, encipher, decipher.
//
//  Framework-free: build with `make test`. Exits non-zero if any check fails.
//
//  Strategy: hand-computed known-answer vectors pin the layout convention for both
//  reading orders; randomized round-trips over grid shapes, unit sizes, row splits and
//  dealings check decrypt(encrypt(P)) == P, that the two streams tile the grid exactly,
//  and that a dealing which does not fill the streams is rejected.
//

#include "pair_merge.h"

static int failures = 0;
static int checks = 0;

#define CHECK(cond, ...) do { \
    checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
} while (0)

// 4 x 4 grid, unit 2, stream A = rows 1 and 3 (0-based 0, 2), units AB CD EF GH IJ KL MN OP
// dealt A,B,A,A,B,B,A,B.
//  Column order: A fills (r0,u0)=0, (r2,u0)=8, (r0,u1)=2, (r2,u1)=10 with AB EF GH MN;
//                B fills 4, 12, 6, 14 with CD IJ KL OP  -> ABGHCDKLEFMNIJOP.
//  Row order:    A fills 0, 2, 8, 10; B fills 4, 6, 12, 14  -> ABEFCDIJGHMNKLOP.
static void test_known_answer(void) {
    const char *pt = "ABCDEFGHIJKLMNOP";
    int rows_a[2] = {0, 2};
    unsigned char to_a[8] = {1, 0, 1, 1, 0, 0, 1, 0};
    char ct[17], back[17];

    CHECK(pair_merge_encrypt(pt, 16, 4, 2, rows_a, 2, PM_ORDER_COL, to_a, ct) == 0, "KAT col encrypt failed");
    CHECK(strcmp(ct, "ABGHCDKLEFMNIJOP") == 0, "KAT col order: got %s", ct);
    pair_merge_decrypt(ct, 16, 4, 2, rows_a, 2, PM_ORDER_COL, to_a, back);
    CHECK(strcmp(back, pt) == 0, "KAT col decrypt: got %s", back);

    CHECK(pair_merge_encrypt(pt, 16, 4, 2, rows_a, 2, PM_ORDER_ROW, to_a, ct) == 0, "KAT row encrypt failed");
    CHECK(strcmp(ct, "ABEFCDIJGHMNKLOP") == 0, "KAT row order: got %s", ct);
    pair_merge_decrypt(ct, 16, 4, 2, rows_a, 2, PM_ORDER_ROW, to_a, back);
    CHECK(strcmp(back, pt) == 0, "KAT row decrypt: got %s", back);

    // Spaces and punctuation are ordinary cells.
    const char *sp = "A. B C.D  EF. GH";
    CHECK(pair_merge_encrypt(sp, 16, 4, 2, rows_a, 2, PM_ORDER_COL, to_a, ct) == 0, "KAT spaced encrypt failed");
    pair_merge_decrypt(ct, 16, 4, 2, rows_a, 2, PM_ORDER_COL, to_a, back);
    CHECK(strcmp(back, sp) == 0, "KAT spaced round-trip: got '%s'", back);
}

static void test_stream_tiling(void) {
    // For every split, A's and B's units are disjoint and together cover every cell once.
    int W = 12, R = 5;
    for (int u = 1; u <= 3; u++) {
        for (int order = PM_ORDER_COL; order <= PM_ORDER_ROW; order++) {
            for (int mask = 1; mask < (1 << R) - 1; mask++) {
                int ra[PM_MAX_ROWS], rb[PM_MAX_ROWS], na_r = 0, nb_r = 0;
                for (int r = 0; r < R; r++) { if (mask >> r & 1) ra[na_r++] = r; else rb[nb_r++] = r; }
                int pa[64], pb[64], seen[60] = {0};
                int na = pair_merge_stream(W, u, ra, na_r, order, pa);
                int nb = pair_merge_stream(W, u, rb, nb_r, order, pb);
                for (int k = 0; k < na; k++) for (int q = 0; q < u; q++) seen[pa[k] + q]++;
                for (int k = 0; k < nb; k++) for (int q = 0; q < u; q++) seen[pb[k] + q]++;
                int ok = (na + nb) * u == W * R;
                for (int c = 0; c < W * R; c++) if (seen[c] != 1) ok = 0;
                CHECK(ok, "streams do not tile the grid (u=%d order=%d mask=0x%x)", u, order, mask);
            }
        }
    }
}

static void test_roundtrip(void) {
    static char pt[MAX_CIPHER_LENGTH], ct[MAX_CIPHER_LENGTH], back[MAX_CIPHER_LENGTH];
    static unsigned char to_a[MAX_CIPHER_LENGTH];
    const char alpha[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZ .";
    for (int trial = 0; trial < 400; trial++) {
        int u = 1 + rand_int(0, 3);
        int W = u * (1 + rand_int(0, 15));
        int R = 2 + rand_int(0, PM_MAX_ROWS - 1);
        int len = W * R, n_units = len / u;
        for (int i = 0; i < len; i++) pt[i] = alpha[rand_int(0, (int) sizeof alpha - 1)];
        pt[len] = '\0';

        int rows_a[PM_MAX_ROWS], n_a = 0, mask;
        do { mask = rand_int(1, (1 << R) - 1); } while (mask == 0);
        for (int r = 0; r < R; r++) if (mask >> r & 1) rows_a[n_a++] = r;
        int order = rand_int(0, 2);

        // Deal exactly cap_a units to A.
        int cap_a = n_a * (W / u);
        for (int k = 0; k < n_units; k++) to_a[k] = 0;
        for (int dealt = 0; dealt < cap_a; ) {
            int k = rand_int(0, n_units);
            if (!to_a[k]) { to_a[k] = 1; dealt++; }
        }
        int rc = pair_merge_encrypt(pt, len, W, u, rows_a, n_a, order, to_a, ct);
        CHECK(rc == 0, "encrypt rejected a valid dealing (W=%d R=%d u=%d)", W, R, u);
        pair_merge_decrypt(ct, len, W, u, rows_a, n_a, order, to_a, back);
        CHECK(memcmp(back, pt, (size_t) len) == 0,
              "round-trip mismatch (W=%d R=%d u=%d order=%d mask=0x%x)", W, R, u, order, mask);

        // One unit too many for A must be rejected.
        for (int k = 0; k < n_units; k++) if (!to_a[k]) { to_a[k] = 1; break; }
        CHECK(pair_merge_encrypt(pt, len, W, u, rows_a, n_a, order, to_a, ct) == -1,
              "encrypt accepted an overfull dealing (W=%d R=%d u=%d)", W, R, u);
    }
}

int main(void) {
    seed_rand(20261130u);
    test_known_answer();
    test_stream_tiling();
    test_roundtrip();
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
