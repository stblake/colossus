#ifndef DECKSTREAM_SOLVER_H
#define DECKSTREAM_SOLVER_H
#include "colossus.h"

// Passphrase-keyed deck / state ciphers of the cipher generator (TYPE deckstream, -deckvariant):
// Solitaire + 18 variants, deck successor, Mirdek (+ no IV), RC4 / Spritz on 26 letters. Known
// passphrase (-deckpass) or a threaded dictionary attack over words / word pairs (-deckpairs) with
// the first word's keyed state cached and a crib as an exact early-exit filter. See the .c file.
void solve_deckstream(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
