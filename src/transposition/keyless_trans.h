// Keyless / small-parameter transpositions ported from David Oranchak's cipher generator
// (ciphers.js "Transposition: Periodic", "Transposition: Inscription+Rotation", "Scytale";
// ciphers_collection.js reversed text, adjacent pair swap, faro shuffle, Josephus, route,
// scytale, Z340 knight-move diagonal, reversed words, per-word columnar, null every n-th).
//
// Each permutation variant is a map perm[] with ct[j] = pt[perm[j]] (the generator's
// permApply), so decrypt is pt[perm[j]] = ct[j]. Every variant's parameter space is small, so
// the solver (transkeyless_solver.c) enumerates it exhaustively -- deterministic, n-gram ranked.

#ifndef KEYLESS_TRANS_H
#define KEYLESS_TRANS_H

#include "colossus.h"

enum {
    KT_SKIP = 0,        // p0 = interval: read every p0-th letter, wrapping; restart at the lowest unvisited
    KT_REVERSE,         // whole text backwards
    KT_PAIRSWAP,        // letters 1-2, 3-4, ... swapped
    KT_FARO,            // p0 = kind (0 out: first half leads, 1 in), p1 = number of shuffles
    KT_JOSEPHUS,        // p0 = count k: every k-th remaining letter leaves the circle
    KT_ROUTE,           // p0 = grid width, p1 = route (KT_ROUTE_*)
    KT_SCYTALE,         // p0 = rows around the rod (collection scytale: route 'columns', width ceil(n/rows))
    KT_SCYTALE_FACES,   // p0 = faces (ciphers.js scytale: identity-order columnar with p0 columns)
    KT_KNIGHT,          // p0 = block rows, p1 = block cols, p2 = down, p3 = right (Z340 diagonal)
    KT_INSCRIPTION,     // p0 = rows1, p1 = rotation1, p2 = rows2, p3 = rotation2 (K3 mechanism)
    KT_REVWORDS,        // each word backwards (word-aware: needs the ciphertext's spaces)
    KT_WORDCOL,         // per-word columnar: p0 = K, p1 = permutation rank of the column read order
    KT_NULLNTH,         // p0 = block length n, p1 = message letter's place 1..n (NOT a permutation)
    KT_N_VARIANTS
};

enum { KT_ROUTE_SPIRAL = 0, KT_ROUTE_SPIRAL_CCW, KT_ROUTE_SNAKE, KT_ROUTE_COLUMNS,
       KT_ROUTE_SNAKE_COLUMNS, KT_ROUTE_DIAGONAL, KT_ROUTE_COLUMNS_UP_RTL, KT_N_ROUTES };

// Rotations: CW90, CW180, CW270 (CCW90 == CW270, CCW180 == CW180, CCW270 == CW90).
enum { KT_ROT_CW90 = 0, KT_ROT_CW180, KT_ROT_CW270, KT_N_ROT };

const char *kt_variant_name(int v);
int kt_variant_parse(const char *s);          // -1 on unknown
const char *kt_route_name(int r);
const char *kt_rot_name(int r);

// Fill perm[0..n-1] for a permutation variant; returns 0, or -1 if the parameters are invalid
// for this n (e.g. a knight step that does not visit every block cell, grid dims not dividing n).
// Word-aware variants take the word lengths (wl[0..nw-1], summing to n).
int kt_perm(int variant, int n, const int p[4], const int *wl, int nw, int perm[]);

void kt_apply(const int pt[], int n, const int perm[], int ct[]);     // ct[j] = pt[perm[j]]
void kt_invert(const int ct[], int n, const int perm[], int pt[]);    // pt[perm[j]] = ct[j]

// Null cipher, every n-th letter: out[] = the letters at i % n == pos-1. Returns the count.
int kt_null_nth(const int ct[], int len, int n, int pos, int out[]);

// The i-th permutation of 0..K-1 in lexicographic order (K <= 8).
void kt_perm_unrank(int K, int rank, int out[]);
int kt_factorial(int K);

#endif
