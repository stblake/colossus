#ifndef RKTRANS_SOLVER_H
#define RKTRANS_SOLVER_H
#include "colossus.h"

// Running key composed with a columnar transposition (TYPE rktrans), the cipher generator's
// "Running Key + Transposition" (-rkorder rt) and "Transposition + Running Key" (-rkorder tr).
// KNOWN running-key text (-runningkeyfile): anneal the column read order per (family, K, order)
// config. See rktrans_solver.c.
void solve_rktrans(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
