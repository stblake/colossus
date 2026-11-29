#ifndef PAIR_MERGE_H
#define PAIR_MERGE_H

// Pair-merge (two-stream unit) transposition primitives: the grid layout and the
// encipher/decipher maps for a known merge pattern. The cipher model and the attack are
// described in pair_merge_solver.h. Characters are carried as-is (spaces and punctuation
// are real cells), so these work on plain C strings.

#include "colossus.h"

#define PM_ORDER_COL 0
#define PM_ORDER_ROW 1
#define PM_ORDER_BOTH 2
#define PM_MAX_ROWS 12

// Start positions (indices into the row-major grid string) of a stream's units, in the
// stream's reading order. rows[] are 0-based grid rows in increasing order. Returns the
// number of units (n_rows * width / unit).
int pair_merge_stream(int width, int unit, const int rows[], int n_rows, int order,
                      int out_pos[]);

// Encipher: deal plaintext unit k to stream A iff to_a[k] (the number of A units must
// equal the A stream's capacity). rows_a[] lists stream A's rows; the rest are stream B.
// pt and ct are len-character strings, len = n_grid_rows * width. Returns 0 on success,
// -1 if the dealing does not exactly fill both streams.
int pair_merge_encrypt(const char *pt, int len, int width, int unit,
                       const int rows_a[], int n_a, int order,
                       const unsigned char to_a[], char *ct);

// Decipher with a known merge pattern (pattern[k] = 1 if plaintext unit k comes from A).
void pair_merge_decrypt(const char *ct, int len, int width, int unit,
                        const int rows_a[], int n_a, int order,
                        const unsigned char pattern[], char *pt);

#endif
