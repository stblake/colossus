// Passphrase-keyed deck / state ciphers from David Oranchak's cipher generator (TYPE deckstream):
// Solitaire (Schneier's Pontifex) and its 18 one-rule variants (the generator's solMachine), the
// "Deck Substitution" successor cipher, Mirdek (Paul Crowley) with and without its IV, and RC4 /
// Spritz shrunk to a 26-letter state. All are keyed by a passphrase; the deck / state evolves
// letter by letter.

#ifndef DECKSTREAM_H
#define DECKSTREAM_H

#include "colossus.h"

enum { DK_SOL = 0, DK_SUCCESSOR, DK_MIRDEK, DK_MIRDEK_NOIV, DK_RC4, DK_SPRITZ };
enum { DK_CC_BOTTOM = 0, DK_CC_NONE, DK_CC_DOUBLE };
enum { DK_OUT_COUNT_TOP = 0, DK_OUT_TOP, DK_OUT_BOTTOM_COUNT };
enum { DK_COMB_ADD = 0, DK_COMB_SUB, DK_COMB_BEAU };
enum { DK_FB_NONE = 0, DK_FB_PT, DK_FB_CT };

typedef struct {
    int kind;
    int ncards, one_joker, moves[2], count_cut, triple_cut, output, joker_value, rank, pairs, combine, feedback;
} DkSpec;

typedef struct { const char *name; DkSpec spec; } DkVariant;
extern const DkVariant DK_VARIANTS[];
extern const int DK_N_VARIANTS;
int dk_variant_parse(const char *name);        // accepts the generator ids (solitaire_*, mirdek_no_iv, rc4_26 ...)

#define DK_MAX_DECK 56

// A Solitaire-family deck: cards 1..ncards, jokers ncards+1 (A) and ncards+2 (B).
typedef struct { int d[DK_MAX_DECK]; int size; } DkDeck;

void dk_key_deck(const DkSpec *s, const char *pass, int plen, DkDeck *deck);   // Schneier keying method 3
void dk_key_deck_continue(const DkSpec *s, const char *pass, int plen, DkDeck *deck);   // key more letters
int  dk_next(const DkSpec *s, DkDeck *deck);                                   // next keystream value
void dk_count_cut_by(const DkSpec *s, DkDeck *deck, int n);                    // feedback cut

// Mirdek state: three piles (left, right, discard), tops at index 0.
typedef struct { int L[26], nL, R[26], nR, D[26], nD; } DkMirdek;
void dk_mirdek_setup(const int iv25[25], const char *pass, int plen, DkMirdek *m);
void dk_mirdek_init(const int iv25[25], DkMirdek *m);
void dk_mirdek_key(DkMirdek *m, const char *pass, int plen);
void dk_mirdek_mix(DkMirdek *m);

// Run text through an already-keyed deck / Mirdek state (the dictionary attack caches the state
// after the first passphrase word). dec = 1 decrypts.
void dk_deck_run(const DkSpec *s, DkDeck *dk, const int in[], int n, int out[], int dec);
void dk_mirdek_run(DkMirdek *m, const int in[], int n, int out[], int dec);
void dk_mirdek_noiv(const char *pass, int plen, int iv25[25]);   // Mirdek-no-IV's derived IV

// RC4 / Spritz on 26 letters.
void dk_rc4_ksa(const char *pass, int plen, int S[26]);

// Whole-text encrypt / decrypt. For DK_MIRDEK the ciphertext carries the 25-letter IV in front
// (ct length n + 25 on encrypt; decrypt reads it); `iv` is used only on encrypt.
int dk_encrypt(const DkSpec *s, const char *pass, const int *iv, int spritz_w, const int pt[], int n, int ct[]);
int dk_decrypt(const DkSpec *s, const char *pass, int spritz_w, const int ct[], int n, int pt[]);

#endif
