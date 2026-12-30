#ifndef MTF_SOLVER_H
#define MTF_SOLVER_H
#include "colossus.h"

// Move-to-Front / Move-to-Back substitution (TYPE mtf). Reduced EXACTLY to a Patristocrat:
// decoding with the straight alphabet gives a monoalphabetic image of the plaintext (the list
// moves are position-only), which the Aristocrat core solves; the mode is picked by IoC and the
// starting keyed alphabet read off the substitution. See mtf_solver.c / mtf.h.
void solve_mtf(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
