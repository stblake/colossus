#ifndef POSOFFSET_SOLVER_H
#define POSOFFSET_SOLVER_H
#include "colossus.h"

// Position-offset polyalphabetic solver (TYPE posoffset): the 14 "Position Offset" schemes of
// the cipher generator -- Vigenere/Beaufort/Porta/Autokey/Quagmire I-IV with a position-only
// offset O(n) = sum coef*(n mod m) added at the ciphertext, plaintext or key. Configs are
// (scheme, period, offset candidate); the per-column shifts come from an offset-aware optimal
// derivation and keyed alphabets are annealed (variable keyword length). An unknown offset is
// ranked by the offset-removed columnar IoC for the decoupled schemes. See posoffset_solver.c.
void solve_posoffset(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
