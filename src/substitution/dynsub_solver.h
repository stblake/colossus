#ifndef DYNSUB_SOLVER_H
#define DYNSUB_SOLVER_H
#include "colossus.h"

// Dynamic Substitution (Ritter) solver (TYPE dynsub): known-key decrypt (-plaintextkeyword +
// -dynconfusion), linear constructive known-plaintext reconstruction from a crib prefix when the
// confusion word is known, and a blind / crib-steered anneal (smooth landscape: ~97% @200).
// See dynsub_solver.c.
void solve_dynsub(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
