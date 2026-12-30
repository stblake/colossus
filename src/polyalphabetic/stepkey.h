// Position- / text-keyed shift ciphers from David Oranchak's cipher generator (one family,
// TYPE stepkey): the four "Control/Other" ciphers of js/ciphers.js and the progressive shift
// ciphers of js/ciphers_collection.js.
//
//   progcaesar  C_i = P_i + start + step*i                         (Trithemius generalised)
//   fibshift    C_i = P_i + f_i,  f = a, b, a+b, ... (mod 26)
//   wordcaesar  each word shifted by the previous word's length (first word: `first`),
//               optionally alternating direction word by word     (word-aware)
//   delta       C_0 = P_0 + seed, C_i = P_i - P_{i-1}
//   neighbour   `rounds` rounds of x[i] += x[i+1] (all but the last letter)
//   beat        C_n = P_n + g1[n mod p1] + g2[n mod p2]             (two-gear additive key)
//   progstep    C_n = sub[P_n + start + step*floor(n/block)]        (keyed alphabet + block drift)
//   noise       C_n = P_n + floor(26 * mulberry32(seed)_n)          (31-bit seeded PRNG)
//   parity      C_n = (popcount(n) even ? tableA : tableB)[P_n]     (Thue-Morse alternation)

#ifndef STEPKEY_H
#define STEPKEY_H

#include "colossus.h"

enum { SK_PROGCAESAR = 0, SK_FIBSHIFT, SK_WORDCAESAR, SK_DELTA, SK_NEIGHBOUR,
       SK_BEAT, SK_PROGSTEP, SK_NOISE, SK_PARITY, SK_N_VARIANTS };

const char *sk_variant_name(int v);
int sk_variant_parse(const char *s);           // -1 on unknown

// mulberry32 (the generator's seedable PRNG), exact: returns the next 32-bit output.
static inline uint32_t sk_mulberry32(uint32_t *s) {
    *s += 0x6D2B79F5u;
    uint32_t t = (*s ^ (*s >> 15)) * (1u | *s);
    t = (t + ((t ^ (t >> 7)) * (61u | t))) ^ t;
    return t ^ (t >> 14);
}
// floor(26 * u / 2^32): the generator's Math.floor(rng() * 26).
static inline int sk_mul26(uint32_t u) { return (int) (((uint64_t) u * 26u) >> 32); }

static inline int sk_parity(int n) { return __builtin_popcount((unsigned) n) & 1; }

// Encrypt / decrypt with explicit parameters. p[] holds the small parameters; tables are only
// used by progstep (sub) and parity (A, B); g1/g2 only by beat; wl/nw only by wordcaesar.
typedef struct {
    int p[4];                       // progcaesar: start, step | fibshift: a, b | wordcaesar: first, alt
                                    // delta: seed | neighbour: rounds | progstep: block, step, start
                                    // noise: (seed in `seed`)
    uint32_t seed;
    const int *g1, *g2; int p1, p2; // beat
    const int *sub;                 // progstep (keyed alphabet, sub[x] = cipher letter)
    const int *tabA, *tabB;         // parity
    const int *wl; int nw;          // wordcaesar word lengths
} SkKey;

void sk_encrypt(int variant, const SkKey *k, const int pt[], int n, int ct[]);
void sk_decrypt(int variant, const SkKey *k, const int ct[], int n, int pt[]);

#endif
