#ifndef STEPKEY_SOLVER_H
#define STEPKEY_SOLVER_H
#include "colossus.h"

// Position- / text-keyed shift ciphers from the cipher generator (TYPE stepkey): progressive
// Caesar, Fibonacci shift, word-length Caesar, delta, iterated neighbour sum (exhaustive), beat
// (two-gear coordinate ascent), progressive step (keyed-alphabet anneal per block/step), parity
// (two-table joint anneal), seeded noise (2^31-seed threaded scan, -stepvariant noise).
// See stepkey_solver.c.
void solve_stepkey(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
