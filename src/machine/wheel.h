// Small stepping machines from David Oranchak's cipher generator (TYPE wheel):
//
//   single_rotor  Hebern-style one rotor stepping once per letter: C = W[P + s] - s, s = start + t.
//                 The start is absorbed into the wiring (W'[x] = W[x + start] - start), so the key
//                 is one free 26-permutation.
//   kryha         a keyed plaintext ring over a mixed cipher disk turned by a repeating irregular
//                 step sequence: C = inner[outerinv[P] + r_t], r_0 = start, r_{t+1} = r_t + steps[t mod L].
//   lc4           ElsieFour (Kaminsky 2017): a 6x6 grid of 36 symbols "#_23456789A-Z", a marker,
//                 row/column rotations after every symbol; key = the 36-symbol state + a nonce.

#ifndef WHEEL_H
#define WHEEL_H

#include "colossus.h"

enum { WH_ROTOR = 0, WH_KRYHA, WH_LC4, WH_N_VARIANTS };
const char *wh_variant_name(int v);
int wh_variant_parse(const char *s);

void wh_rotor_encrypt(const int W[26], int start, const int pt[], int n, int ct[]);
void wh_rotor_decrypt(const int W[26], int start, const int ct[], int n, int pt[]);

void wh_kryha_encrypt(const int outer[26], const int inner[26], const int steps[], int ns, int start,
                      const int pt[], int n, int ct[]);
void wh_kryha_decrypt(const int outer[26], const int inner[26], const int steps[], int ns, int start,
                      const int ct[], int n, int pt[]);

#define LC4_ALPHA "#_23456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
int  wh_lc4_index(int ch);                        // symbol -> 0..35, -1 if not in the alphabet
void wh_lc4_run(const int state[36], const int nonce[], int nn, const int in[], int n, int out[], int decrypt);

#endif
