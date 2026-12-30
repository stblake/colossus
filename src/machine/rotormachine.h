// Rotor / pin-and-lug machines from David Oranchak's cipher generator (TYPE rotormachine):
//
//   typex   British Typex: 5 rotors (the two nearest the plugboard never step), multi-notch rotors
//           that may be inserted reversed, a configurable pair-set reflector and a full-substitution
//           plugboard. Wirings are key material (no real Typex wiring was ever declassified).
//   m209    US Army Hagelin M-209 (Brian Neal's m209 package conventions): six pinned wheels of
//           26/25/23/21/19/17, guide offsets 15..10, a 27-bar lug drum; C = (kicks - 1 - P) mod 26.
//   sigaba  SIGABA / ECM Mark II as simulated for MysteryTwister C3 (models CSP-889, CSP-2900).

#ifndef ROTORMACHINE_H
#define ROTORMACHINE_H

#include "colossus.h"

enum { RM_TYPEX = 0, RM_M209, RM_SIGABA, RM_N_VARIANTS };
const char *rm_variant_name(int v);
int rm_variant_parse(const char *s);

typedef struct {
    int wiring[5][26], nsteps[5], steps[5][26], reversed[5];
    int rings[5], pos[5];             // 1-based rings, start positions 0..25 (left to right)
    int reflector[26], plug[26];      // plug: the generator's plugboard wiring (letters)
} TypexKey;

typedef struct {
    int pins[6][26];                  // effective pins (1/0) per wheel letter
    int nbars, bars[27][2], barlen[27];
    int pos[6];
} M209Key;

typedef struct {
    int cr[5], crev[5], kr[5], krev[5], ir[5], cp[5], kp[5], ip[5];
    int model;                        // 889 or 2900
} SigabaKey;

extern const int M209_LEN[6];

void typex_run(const TypexKey *k, const int in[], int n, int out[]);        // self-reciprocal
void m209_run(const M209Key *k, const int in[], int n, int out[]);          // self-reciprocal
void m209_kicks(const M209Key *k, int n, int kicks[]);                       // per-position kick counts
void sigaba_run(const SigabaKey *k, const int in[], int n, int out[], int decrypt);

// Key parsing from the generator's field values ("name=value" lines of a -machinekey file).
int typex_parse(TypexKey *k, const char *rotors, const char *reversed, const char *rings,
                const char *positions, const char *reflector, const char *plugboard);
int m209_parse(M209Key *k, const char *pins, const char *lugs, const char *positions);
int sigaba_parse(SigabaKey *k, const char *key, int model);

#endif
