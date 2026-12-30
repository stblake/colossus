// Position-offset polyalphabetic ciphers (David Oranchak's cipher-generator "Position
// Offset: ..." family, js/ciphers_offset.js).
//
// A periodic polyalphabetic cipher whose every letter is ALSO shifted by an amount that
// depends only on its position:
//
//     O(n) = sum over terms of coef * (n mod modulus),     n = i + origin
//
// written as a term string: "+5-12" is (n mod 5) - (n mod 12), "+2*7" is 2*(n mod 7).
// The offset is added at one of three PLACES, all on the straight A..Z alphabet except key:
//
//     ct  : C = base(P) + O(n)
//     pt  : C = base(P + O(n))
//     key : the cipher alphabet slides by the indicator shift plus O(n)
//           (Porta: the key letter moves by O(n))
//
// Placements that act on a straight alphabet coincide, so there are 14 distinct schemes
// (POFF_SCHEME_*). Quagmire I-IV follow the ACA convention used by the generator (Quagmire I
// = keyed PLAINTEXT alphabet, straight ciphertext alphabet).
//
// Key representation (cipher-convention-free): a plaintext alphabet AP, a ciphertext
// alphabet AC (both permutations of 0..25; the identity for straight sides), and P per-column
// SHIFTS s[0..P-1] in AC-index space. Decrypt of position i (column j = i mod P):
//
//     c' = c - O(ct)        idx = ACinv[c'] - s[j] - O(key)        p = AP[idx] - O(pt)
//
// Beaufort: p = s[j] + O - c.  Porta: g = ((s[j] + O) mod 26) / 2, p = porta(c, g).
// Autokey: p = c - O - stream[i], stream = (s[0..P-1] as the primer) then the plaintext.
// `posoff_shifts_from_indicator` converts the generator's (keyword(s), indicator word) key
// into shifts exactly as js/ciphers_offset.js does, so ciphertexts match it byte for byte.

#ifndef POSOFFSET_H
#define POSOFFSET_H

#include "colossus.h"

#define POFF_MAX_TERMS 3

typedef struct {
    int nterms;
    int coef[POFF_MAX_TERMS];
    int modulus[POFF_MAX_TERMS];
    int origin;
} PosOffset;

enum { POFF_PLACE_CT = 0, POFF_PLACE_PT = 1, POFF_PLACE_KEY = 2 };
enum { POFF_BASE_VIG = 0, POFF_BASE_BEAU, POFF_BASE_PORTA, POFF_BASE_AUTO,
       POFF_BASE_Q1, POFF_BASE_Q2, POFF_BASE_Q3, POFF_BASE_Q4, POFF_N_BASES };

// The 14 distinct schemes, in the generator's order.
typedef struct { int base, place; const char *id; } PoffScheme;
#define POFF_N_SCHEMES 14
extern const PoffScheme POFF_SCHEMES[POFF_N_SCHEMES];

// Parse "+5-12", "+2*7", "5,-12", "i mod 5 - i mod 12". Returns 0 on success (fills nterms,
// coef, modulus; origin untouched), -1 on a malformed string.
int posoff_parse(const char *s, PosOffset *o);
// Format back to the generator's canonical term string.
void posoff_format(const PosOffset *o, char *out);

// O[i] (mod 26) for i in 0..n-1.
void posoff_offsets(const PosOffset *o, int n, int O[]);

// Base / place name helpers. posoff_base_parse returns -1 on unknown.
int posoff_base_parse(const char *s);
const char *posoff_base_name(int base);
int posoff_place_parse(const char *s);
const char *posoff_place_name(int place);
// Scheme index for (base, place), folding equivalent placements; -1 if impossible.
int posoff_scheme_index(int base, int place);

// Decrypt / encrypt one whole text. AP/AC: 26-perms (ignored for vig/beau/porta/auto).
void posoff_decrypt(int out[], const int ct[], int n, int base, int place,
                    const int AP[], const int AC[], const int shifts[], int P, const int O[]);
void posoff_encrypt(int out[], const int pt[], int n, int base, int place,
                    const int AP[], const int AC[], const int shifts[], int P, const int O[]);

// Single-position decrypt (the per-column derivation's inner loop). ACinv is AC's inverse.
static inline int posoff_dec1(int c, int s, int o, int base, int place,
                              const int AP[], const int ACinv[]) {
    switch (base) {
    case POFF_BASE_BEAU:
        return ((s + o - c) % 26 + 52) % 26;
    case POFF_BASE_PORTA: {
        int g = ((s + o) % 26) / 2;
        if (c < 13) return 13 + (c + g) % 13;
        return ((c - 13 - g) % 13 + 13) % 13;
    }
    default: {
        if (place == POFF_PLACE_CT) c = (c - o + 26) % 26;
        int idx = ACinv[c] - s - (place == POFF_PLACE_KEY ? o : 0);
        idx = ((idx % 26) + 26) % 26;
        int p = AP[idx];
        if (place == POFF_PLACE_PT) p = (p - o + 26) % 26;
        return p;
    }
    }
}

// Generator-key conversion: kw1 = keyword (Q1-Q3) or keyword1 (Q4), kw2 = keyword2 (Q4 only),
// ind = indicator word (or the keyword itself for vig/beau/porta, the primer for autokey).
// Fills AP, AC (identity where straight) and shifts[0..len(ind)-1]; returns the period.
int posoff_key_from_words(int base, const char *kw1, const char *kw2, const char *ind,
                          int AP[], int AC[], int shifts[]);

// Indicator letters back from shifts (for the report): the inverse of the conversion above.
void posoff_indicator_string(int base, const int AP[], const int AC[], const int shifts[],
                             int P, char out[]);

#endif
