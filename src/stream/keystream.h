// Additive keystream ciphers from David Oranchak's cipher generator (TYPE keystream): the
// "looks like Chaocipher" family of js/ciphers.js -- aperiodic, flat, one substitution per
// position, all C = P + K (mod 26) once K is generated:
//
//   transcendental  K_i = (two decimal digits of pi or e from `offset`) mod 26
//   lcg             x_{t+1} = (a x_t + c) mod m, K_t = x_{t+1} mod 26
//   lagfib          K_i = S[i - lag1] + S[i - lag2], S = primer || plaintext (dual-tap autokey)
//   rule30          elementary CA rule 30 on a 101-cell ring seeded from a keyword; after
//                   `start` warm-up generations, every 5 centre-column bits make one letter (mod 26)
//
// The generator uses the straight Vigenere tableau (C = P + K); keystream_decrypt also offers
// Beaufort (P = K - C) and Variant (P = C + K) for robustness.

#ifndef KEYSTREAM_H
#define KEYSTREAM_H

#include "colossus.h"

enum { KS_TRANS = 0, KS_LCG, KS_LAGFIB, KS_RULE30, KS_N_VARIANTS };
enum { KS_VIG = 0, KS_BEAU, KS_VAR };
#define KS_DIGITS 9999                  // the generator's pi / e digit strings (leading digit incl.)

const char *ks_variant_name(int v);
int ks_variant_parse(const char *s);

// Decimal digits of pi (which = 0) or e (which = 1): "31415..." / "27182...", KS_DIGITS long.
// Computed once (Machin / factorial series, base-10^4 fixed point) on first use.
const char *ks_digits(int which);

void ks_trans_stream(int which, int offset, int n, int K[]);
void ks_lcg_stream(long a, long c, long m, long seed, int n, int K[]);
void ks_rule30_stream(const char *keyword, int start, int n, int K[]);
// Rule 30 centre-column bits for generations 1..ngen after the keyword row (bits[g-1]).
void ks_rule30_bits(const char *keyword, int ngen, unsigned char bits[]);

// Apply / remove a keystream: family KS_VIG (C = P + K), KS_BEAU, KS_VAR.
void ks_apply(const int pt[], int n, const int K[], int fam, int ct[]);
void ks_remove(const int ct[], int n, const int K[], int fam, int pt[]);

// Lagged Fibonacci autokey (the stream depends on the plaintext).
void ks_lagfib_encrypt(const int pt[], int n, int lag1, int lag2, const int primer[], int ct[]);
void ks_lagfib_decrypt(const int ct[], int n, int lag1, int lag2, const int primer[], int pt[]);

#endif
