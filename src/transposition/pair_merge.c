//
// Pair-merge (two-stream unit) transposition primitives -- see pair_merge.h.
//

#include "pair_merge.h"

int pair_merge_stream(int width, int unit, const int rows[], int n_rows, int order,
                      int out_pos[]) {
    int ucols = width / unit, n = 0;
    if (order == PM_ORDER_ROW) {
        for (int r = 0; r < n_rows; r++)
            for (int j = 0; j < ucols; j++) out_pos[n++] = rows[r] * width + j * unit;
    } else {
        for (int j = 0; j < ucols; j++)
            for (int r = 0; r < n_rows; r++) out_pos[n++] = rows[r] * width + j * unit;
    }
    return n;
}

// Stream B's rows: the complement of rows_a in 0..n_grid_rows-1.
static int pm_complement(const int rows_a[], int n_a, int n_grid_rows, int rows_b[]) {
    int n = 0;
    for (int r = 0; r < n_grid_rows; r++) {
        int in_a = 0;
        for (int k = 0; k < n_a; k++) if (rows_a[k] == r) in_a = 1;
        if (!in_a) rows_b[n++] = r;
    }
    return n;
}

int pair_merge_encrypt(const char *pt, int len, int width, int unit,
                       const int rows_a[], int n_a, int order,
                       const unsigned char to_a[], char *ct) {
    int R = len / width, rows_b[PM_MAX_ROWS];
    int n_b = pm_complement(rows_a, n_a, R, rows_b);
    static int pos_a[MAX_CIPHER_LENGTH], pos_b[MAX_CIPHER_LENGTH];
    int na = pair_merge_stream(width, unit, rows_a, n_a, order, pos_a);
    int nb = pair_merge_stream(width, unit, rows_b, n_b, order, pos_b);
    int n_units = len / unit, ka = 0, kb = 0;
    for (int k = 0; k < n_units; k++) { if (to_a[k]) ka++; else kb++; }
    if (ka != na || kb != nb) return -1;
    ka = kb = 0;
    for (int k = 0; k < n_units; k++) {
        int p = to_a[k] ? pos_a[ka++] : pos_b[kb++];
        for (int c = 0; c < unit; c++) ct[p + c] = pt[k * unit + c];
    }
    ct[len] = '\0';
    return 0;
}

void pair_merge_decrypt(const char *ct, int len, int width, int unit,
                        const int rows_a[], int n_a, int order,
                        const unsigned char pattern[], char *pt) {
    int R = len / width, rows_b[PM_MAX_ROWS];
    int n_b = pm_complement(rows_a, n_a, R, rows_b);
    static int pos_a[MAX_CIPHER_LENGTH], pos_b[MAX_CIPHER_LENGTH];
    pair_merge_stream(width, unit, rows_a, n_a, order, pos_a);
    pair_merge_stream(width, unit, rows_b, n_b, order, pos_b);
    int n_units = len / unit, ka = 0, kb = 0;
    for (int k = 0; k < n_units; k++) {
        int p = pattern[k] ? pos_a[ka++] : pos_b[kb++];
        for (int c = 0; c < unit; c++) pt[k * unit + c] = ct[p + c];
    }
    pt[len] = '\0';
}

