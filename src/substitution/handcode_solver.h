#ifndef HANDCODE_SOLVER_H
#define HANDCODE_SOLVER_H

#include "colossus.h"

enum { HC_ALBERTI = 0, HC_TWOLINE, HC_DUMMY, HC_BOOK, HC_N_VARIANTS };
extern const char *const HC_VARIANT_NAMES[HC_N_VARIANTS];
int hc_variant_parse(const char *s);

void solve_handcode(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result);

#endif
