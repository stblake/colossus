// Dynamic Substitution (Terry Ritter 1990, as in David Oranchak's cipher generator).
//
// A keyed substitution table T (T[x] = cipher letter for plain letter x, initially the keyed
// alphabet of the ALPHABET keyword) enciphers each letter like a simple substitution, then the
// entry just used is SWAPPED with the entry at position j = the next letter of a cycling
// CONFUSION keyword: swap(T[x], T[j]). Both keywords are the key.
//
// Structure used by the solver (dynsub_solver.c):
//  * Ciphertext-side relabelling: starting from tau o T0 instead of T0 relabels every output by
//    tau (the swaps act on plaintext POSITIONS). So the keyed starting table is a monoalphabetic
//    substitution of the ciphertext in front of a straight-table decode.
//  * Plaintext-side: the swap positions are the plaintext letter and the confusion letter. A wrong
//    starting slot's letter is carried around by the swaps but only misdecodes where it is looked
//    up, so key errors stay LOCAL (not a needle -- blind anneal works, see dynsub_solver.c). With
//    known plaintext and a known confusion word the swaps are known: each (p_t, c_t) pins one
//    STARTING slot T0[orig_t(p_t)] = c_t, where orig_t tracks which starting slot sits where.

#ifndef DYNSUB_H
#define DYNSUB_H

#include "colossus.h"

void dynsub_encrypt(const int pt[], int n, const int T0[26], const int conf[], int L, int ct[]);
void dynsub_decrypt(const int ct[], int n, const int T0[26], const int conf[], int L, int pt[]);

#endif
