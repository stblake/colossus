// Keyword-structured keyed alphabets with a VARIABLE keyword length.
//
// An ACA keyed alphabet is a keyword (distinct letters) followed by the remaining letters in
// ascending order. Searching that structure (rather than a free 26! permutation) tracks the
// keyword and is what makes the Quagmire/fracmorse/digrafid/ragbaby searches converge. The
// existing helpers (`random_keyword` / `perturbate_keyword` in scoring.c) fix the keyword
// length per engine config, which multiplies the outer sweep by the keyword-length range. The
// helpers here carry the keyword length IN THE STATE and let the move grow or shrink it, so a
// solver that has other outer dimensions (period, offset, variant ...) does not also have to
// sweep keyword lengths. Used by the posoffset / mtf / dynsub / running-key-quagmire solvers.
//
// Invariant (ka_normalize restores it): alpha[0..k-1] = the keyword letters (any order),
// alpha[k..n-1] = every other letter in ascending order. k == 0 is the straight alphabet.

#ifndef KEYED_ALPHA_H
#define KEYED_ALPHA_H

#include "colossus.h"

#define KA_MIN_LEN 1

// Rebuild the ascending tail after alpha[0..k-1] (keyword letters are kept as they are).
void ka_normalize(int alpha[], int n, int k);

// A random keyword of length k (distinct letters) + ascending tail.
void ka_random(int alpha[], int n, int k);

// One keyword-structured move. *k may change by +/-1 within [kmin, kmax] (a length move);
// otherwise a letter swap inside the keyword or a keyword<->tail exchange (perturbate_keyword).
// kmin == kmax pins the length.
void ka_perturb(int alpha[], int n, int *k, int kmin, int kmax);

// Build a keyed alphabet from a keyword string (letters A..Z, duplicates dropped); returns k.
int ka_from_string(const char *kw, int alpha[], int n);

// Inverse permutation: inv[alpha[i]] = i.
static inline void ka_invert(const int alpha[], int inv[], int n) {
    for (int i = 0; i < n; i++) inv[alpha[i]] = i;
}

// The keyword (alpha[0..k-1]) as an A..Z string.
void ka_keyword_string(const int alpha[], int k, char out[]);

#endif
