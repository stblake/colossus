#ifndef CHAOVARIANT_SOLVER_H
#define CHAOVARIANT_SOLVER_H
#include "colossus.h"

// Chaocipher variants of the cipher generator (TYPE chaovariant, -chaovariant <name>): generalised
// constructive known-plaintext reconstruction (crib prefix; unknown cut / read / period / OFB seed
// swept; compositions reduced to a plain machine), plus a blind anneal (needle, documented).
// See chaovariant_solver.c / chaomachine.h.
void solve_chaovariant(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
