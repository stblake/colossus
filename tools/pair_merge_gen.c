// Pair-merge (two-stream unit) transposition generator (test-data tool, not part of the
// solver). Links the REAL primitive (pair_merge.c), so generator and solver share one
// convention.
//
// The plaintext (spaces and punctuation are real cells) is cut into units of <unit>
// characters; a random subset of the units -- exactly as many as stream A holds -- goes
// to stream A (the listed rows), the rest to stream B, each written in its reading order.
//
//   make pair_merge_gen
//   ./tools/pair_merge_gen plaintext.txt 28 2 1,4 col 7 >cipher.txt 2>solution.txt
//
// argv: <plaintext-file|-> <width> <unit> <A rows, 1-based, comma-separated> <col|row> <seed>
//   The plaintext must fill the grid exactly (length a multiple of <width>, 2..12 rows).
// stdout: the ciphertext grid, one row per line (the layout pairmerge reads).
// stderr: the plaintext (what the solver should recover).

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "pair_merge.h"

int main(int argc, char **argv) {
    if (argc != 7) {
        fprintf(stderr, "usage: %s <plaintext|-> <width> <unit> <Arows e.g. 1,4> <col|row> <seed>\n", argv[0]);
        return 1;
    }
    static char pt[MAX_CIPHER_LENGTH], ct[MAX_CIPHER_LENGTH];
    FILE *fp = strcmp(argv[1], "-") == 0 ? stdin : fopen(argv[1], "r");
    if (!fp) { fprintf(stderr, "cannot open %s\n", argv[1]); return 1; }
    int len = 0, ch;
    while ((ch = fgetc(fp)) != EOF && ch != '\n' && len < MAX_CIPHER_LENGTH - 1)
        if (ch != '\r') pt[len++] = (char) ch;
    pt[len] = '\0';
    if (fp != stdin) fclose(fp);

    int width = atoi(argv[2]), unit = atoi(argv[3]);
    int order = strcmp(argv[5], "row") == 0 ? PM_ORDER_ROW : PM_ORDER_COL;
    srand((unsigned) atoi(argv[6]));
    if (width < 1 || unit < 1 || width % unit || len % width) {
        fprintf(stderr, "plaintext length %d must be a multiple of width %d (itself a multiple of unit %d)\n",
                len, width, unit);
        return 1;
    }
    int R = len / width;
    if (R < 2 || R > PM_MAX_ROWS) { fprintf(stderr, "grid needs 2..%d rows (got %d)\n", PM_MAX_ROWS, R); return 1; }

    int rows_a[PM_MAX_ROWS], n_a = 0;
    for (char *tok = strtok(argv[4], ","); tok && n_a < PM_MAX_ROWS; tok = strtok(NULL, ",")) {
        int r = atoi(tok) - 1;
        if (r < 0 || r >= R) { fprintf(stderr, "row %s out of range 1..%d\n", tok, R); return 1; }
        rows_a[n_a++] = r;
    }
    if (n_a < 1 || n_a >= R) { fprintf(stderr, "stream A needs 1..%d rows\n", R - 1); return 1; }

    // Choose exactly cap_a of the n_units plaintext units for stream A (partial Fisher-Yates).
    int n_units = len / unit, cap_a = n_a * (width / unit);
    static int idx[MAX_CIPHER_LENGTH];
    static unsigned char to_a[MAX_CIPHER_LENGTH];
    for (int k = 0; k < n_units; k++) { idx[k] = k; to_a[k] = 0; }
    for (int k = 0; k < cap_a; k++) {
        int j = k + rand() % (n_units - k);
        int t = idx[k]; idx[k] = idx[j]; idx[j] = t;
        to_a[idx[k]] = 1;
    }
    if (pair_merge_encrypt(pt, len, width, unit, rows_a, n_a, order, to_a, ct) != 0) {
        fprintf(stderr, "internal error: dealing does not fill the streams\n");
        return 1;
    }
    for (int r = 0; r < R; r++) printf("%.*s\n", width, ct + r * width);
    fprintf(stderr, "%s\n", pt);
    return 0;
}
