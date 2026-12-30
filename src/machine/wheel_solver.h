#ifndef WHEEL_SOLVER_H
#define WHEEL_SOLVER_H
#include "colossus.h"

// Small stepping machines of the cipher generator (TYPE wheel, -wheelvariant): single rotor (anneal
// of the free wiring; start absorbed), Kryha (alphabet anneal given the step sequence), LC4 (known
// key decrypt). See wheel_solver.c.
void solve_wheel(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
