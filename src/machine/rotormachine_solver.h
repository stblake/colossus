#ifndef ROTORMACHINE_SOLVER_H
#define ROTORMACHINE_SOLVER_H
#include "colossus.h"

// Rotor / pin-and-lug machines of the cipher generator (TYPE rotormachine, -rmvariant): Typex
// (known key; -typexsearch scans the 26^5 start positions), M-209 (known key; known-plaintext
// pins+lugs anneal from a crib), SIGABA (known key). Keys from -machinekey. See the .c file.
void solve_rotormachine(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
