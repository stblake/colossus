// The 41 "K4-like" layered schemes of David Oranchak's cipher generator (js/ciphers_k4like.js,
// TYPE k4like): pipelines of one to three same-length letter->letter layers -- grid autokeys
// (ciphertext / plaintext above, two-way, two-row), repeating keys, row-stepped tableau overlays,
// grid routes, columnar / keyed column writes, 2x13 fractionation, Hill on vertical pairs, Slidefair
// on vertical / gapped / neighbouring pairs, interrupted keys, move-to-front/back (whole alphabet and
// per column). Keys use the generator's own field values ("s1_keyword=...", "s2_route=...").

#ifndef K4LIKE_H
#define K4LIKE_H

#include "colossus.h"

enum { K4L_AUTOKEY = 0, K4L_AUTOKEY2, K4L_PERIODIC, K4L_ROUTE, K4L_COLUMNAR, K4L_COLWRITE, K4L_TABLEAU,
       K4L_FRAC, K4L_VHILL, K4L_VSLIDE, K4L_VSLIDEGAP, K4L_HSLIDE, K4L_INTERRUPTED, K4L_MTF, K4L_MTB,
       K4L_COLMTF, K4L_N_KINDS };

#define K4L_MAXSTR 64
// All-int layer key (the solver packs K4Layer arrays into an int state lane).
typedef struct {
    int kind, feedback_ct, left;      // autokey: feedback ct (1) / pt (0); two-way (left column) flag
    int alph[26];                     // keyed alphabet, index -> letter (MTF/MTB/colmtf: starting list)
    int kalen;                        // keyword length of alph (solver bookkeeping; 0 = straight)
    int kw[K4L_MAXSTR], nkw;          // keyword / primer letters (columnar: the column ORDER itself)
    int mode;                         // 0 vig, 1 beau, 2 var
    int width, offset, route, inverse, start, across, down, gap, shape13x2, shift, leftcol, on_ct, letter;
    int a, b, c, d, tail;
    int flags;                        // solver bookkeeping: K4L_F_* (ignored by the primitive)
} K4Layer;
#define K4L_F_LETTER_FREE 1           // interrupted: the interrupting letter is annealed
#define K4L_F_ON_FREE     2           // interrupted: the watched stream (pt/ct) is annealed

#define K4L_MAXLAYERS 3
typedef struct { const char *id; int nlayers; int kinds[K4L_MAXLAYERS]; int fb_ct[K4L_MAXLAYERS], left[K4L_MAXLAYERS]; } K4Scheme;
extern const K4Scheme K4L_SCHEMES[];
extern const int K4L_N_SCHEMES;
int k4l_scheme_parse(const char *id);         // accepts "k4l_<name>" or "<name>"

// Parse the generator's field values for one layer ("keyword", "alph", "mode", "width", ...).
// `get` returns the value for a field name or NULL.
typedef const char *(*K4Get)(void *ctx, int layer, const char *field);
int k4l_parse_layer(K4Layer *L, int kind, int fb_ct, int left, K4Get get, void *ctx, int layer);

int k4l_route_parse(const char *s);
const char *k4l_route_name(int r);
void k4l_keyed_alpha(const char *kw, int alph[26]);
void k4l_layer_run(const K4Layer *L, const int in[], int n, int out[], int dec);
void k4l_encrypt(const K4Layer layers[], int nl, const int pt[], int n, int ct[]);
void k4l_decrypt(const K4Layer layers[], int nl, const int ct[], int n, int pt[]);

#endif
