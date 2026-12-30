#ifndef KEYSTREAM_SOLVER_H
#define KEYSTREAM_SOLVER_H
#include "colossus.h"

// Additive keystream ciphers of the cipher generator (TYPE keystream, -ksvariant): transcendental
// (exhaustive pi/e offsets), LCG (crib-driven enumeration), lagged-Fibonacci autokey (exhaustive /
// annealed primer), Rule 30 (threaded keyword-dictionary attack). See keystream_solver.c.
void solve_keystream(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
