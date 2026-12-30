// Move-to-Front / Move-to-Back substitution (David Oranchak's cipher generator,
// js/ciphers.js "Move-to-Front Substitution" / "Move-to-Back Substitution").
//
// A keyed 26-letter list is a self-modifying table: to encipher P, its CURRENT position (0..25)
// in the list is the ciphertext letter (A=0..Z=25); then P moves to the front (MTF) or the back
// (MTB) of the list.
//
// KEY FACT (the whole attack): the list operations depend only on POSITIONS, never on letter
// identities. Running the decoder from a different starting list L' = pi(L) (pi any relabelling)
// keeps list'_t = pi(list_t) at every step, so decode(C, L') = pi(decode(C, L)). Decoding with the
// STRAIGHT alphabet therefore yields a fixed MONOALPHABETIC image of the plaintext -- MTF/MTB is
// an Aristocrat in disguise, and the starting keyed alphabet is read off the recovered
// substitution (letters that never occur stay unknown).

#ifndef MTF_H
#define MTF_H

#include "colossus.h"

enum { MTF_FRONT = 0, MTF_BACK = 1 };

void mtf_encrypt(const int pt[], int n, const int alpha[26], int mode, int ct[]);
void mtf_decrypt(const int ct[], int n, const int alpha[26], int mode, int pt[]);

#endif
