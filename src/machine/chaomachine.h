// Generic Chaocipher machine ("chaoMachine" of David Oranchak's cipher generator,
// js/ciphers_variants.js) and the generator's Chaocipher variants (TYPE chaovariant).
//
// Two 26-letter disks, LEFT (ciphertext) and RIGHT (plaintext). Encipher P: i = index of P in
// RIGHT, C = LEFT[(i + read) mod 26]. Then, `reps` times, each MOVING disk is stepped at index
// ii = i + rot(t): in splice mode it is rotated so index ii + off comes to the zenith and the
// letter at `ex` is pulled out and reinserted at `cut`; in mtf / mtb mode the letter at ii moves
// to the front / back. Byrne's Chaocipher is read 0, LEFT {off 0, ex 1, cut 13}, RIGHT {off 1,
// ex 2, cut 13}, reps 1 -- the default spec, which reproduces chaocipher.c exactly.
//
// Compositions: CASCADE (two machines in series), VIG_PRE / VIG_POST (Vigenere keyword before /
// after a double-splice machine), PROG_POST (double splice then +t), OFB (the double-splice machine
// enciphers its own previous output from a seed letter; the stream is added to the plaintext), and
// SINGLE WHEEL (one disk, C = W[i+13], then rotate by the cipher index and splice 1 -> 13).

#ifndef CHAOMACHINE_H
#define CHAOMACHINE_H

#include "colossus.h"

enum { CHM_SPLICE = 0, CHM_MTF = 1, CHM_MTB = 2 };
enum { CHM_REPS_FIXED = 0, CHM_REPS_ALT, CHM_REPS_PTPARITY, CHM_REPS_KEYED };
enum { CHM_KIND_PLAIN = 0, CHM_KIND_CASCADE, CHM_KIND_VIG_PRE, CHM_KIND_VIG_POST,
       CHM_KIND_PROG_POST, CHM_KIND_OFB, CHM_KIND_SINGLE };

typedef struct { int off, ex, cut, move, mode; } ChmDisk;

typedef struct {
    ChmDisk L, R;
    int read;                 // fixed read offset (readKey: + key.read)
    int reps_mode, reps_n;
    bool read_keyed, cut_keyed, rot_keyed, reset;
    int kind;
} ChmSpec;

#define CHM_MAX_LIST 32
typedef struct {
    int left[26], right[26];              // starting alphabets
    int left2[26], right2[26];            // CASCADE: machine 2
    int read, cut, period;                // keyed parameters
    int splices[CHM_MAX_LIST], nsplices;  // CHM_REPS_KEYED
    int rot[CHM_MAX_LIST], nrot;          // rot_keyed
    int kw[CHM_MAX_LIST], nkw;            // VIG_PRE / VIG_POST keyword
    int seed;                             // OFB seed letter
} ChmKey;

typedef struct { const char *name; ChmSpec spec; int need; } ChmVariant;
// `need` bits: which key parameters the variant uses.
#define CHM_NEED_CUT     1
#define CHM_NEED_READ    2
#define CHM_NEED_PERIOD  4
#define CHM_NEED_SPLICES 8
#define CHM_NEED_ROT     16
#define CHM_NEED_KW      32
#define CHM_NEED_SEED    64
#define CHM_NEED_KEY2    128

extern const ChmVariant CHM_VARIANTS[];
extern const int CHM_N_VARIANTS;
int chm_variant_parse(const char *name);      // -1 on unknown

// The machine step on a (possibly partial: -1 cells) disk pair at plaintext index i, position t,
// plaintext letter p. Position-only, so the same call steps origin maps.
void chm_step(const ChmSpec *s, const ChmKey *k, int L[26], int R[26], int i, int t, int p);

// Whole-text encrypt / decrypt of a variant.
void chm_encrypt(const ChmSpec *s, const ChmKey *k, const int pt[], int n, int ct[]);
void chm_decrypt(const ChmSpec *s, const ChmKey *k, const int ct[], int n, int pt[]);

#endif
