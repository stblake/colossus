#ifndef TRANSKEYLESS_SOLVER_H
#define TRANSKEYLESS_SOLVER_H
#include "colossus.h"

// Keyless / small-parameter transpositions from the cipher generator (TYPE transkeyless): skip,
// reverse, pair swap, faro, Josephus, routes, scytales, Z340 knight-move, K3 inscription+rotation,
// reversed words, per-word columnar, null every n-th. Deterministic exhaustive (one SWEEP config
// per variant x parameters); -transvariant pins one. See transkeyless_solver.c.
void solve_transkeyless(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
