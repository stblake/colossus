// Hand systems from the cipher generator's collection (TYPE handcode, -hcvariant):
//   alberti      Alberti's disk, first method: plaintext on the outer A..Z ring, ciphertext from a
//                keyword-mixed inner ring written in SMALL letters; each CAPITAL is a new setting
//                (turn the inner index letter under it). p = inner.indexOf(c) + cap - index.
//   twolinepair  Two-Line Pair: consonant (21) and vowel (5) rings; a source letter (line 1) and a
//                free instruction letter (line 2) per plaintext letter. KEYLESS.
//   dummygroups  Dummy (null) groups: whole groups of filler slipped in at given group numbers.
//   bookcipher   Book cipher: each letter is a word number ("w", the word's initial) or "w.p" (its
//                p-th letter) in a key text.
// Every function is pinned to the generator by tests/test_handcode.c.

#ifndef HANDCODE_H
#define HANDCODE_H

#include "colossus.h"

// Alberti: split mixed-case ciphertext into cipher letters c[] (0..25) and the capital in force
// for each (cap[], 0 before the first capital). Returns the number of cipher letters.
int alberti_parse(const char *s, int c[], int cap[], int max);
// Decrypt with the inner ring inner[26] (position -> letter) and the index letter's position ix.
void alberti_decrypt(const int c[], const int cap[], int n, const int inner[26], int ix, int pt[]);
// Equivalent one-permutation form: p = (sig[c] + cap) mod 26, sig[c] = inner.indexOf(c) - ix.
void alberti_decrypt_sig(const int c[], const int cap[], int n, const int sig[26], int pt[]);
// Recover (inner, ix) from sig: the rotation whose ring looks most like a keyword + ascending tail.
int alberti_inner_from_sig(const int sig[26], int inner[26]);

// Two-Line Pair: a[] (sources) and b[] (instructions), letters 0..25.
void twoline_decode(const int a[], const int b[], int n, int pt[]);

// Dummy groups: groups g[0..ng-1] (each a start offset + length into the letter stream);
// remove the 1-based group numbers pos[0..np-1]; returns the remaining letter count.
int dummy_strip(const int letters[], const int gstart[], const int glen[], int ng,
                const int pos[], int np, int out[]);

// Book cipher: words[] are the key text's words (uppercased letters), tokens "w" / "w.p".
// Returns the decoded length (unresolvable tokens decode to -1).
int book_decode(const char *ct, char *const words[], int nwords, int out[], int max);

#endif
