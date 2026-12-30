// Hand systems (TYPE handcode) -- see handcode.h. Ports of the cipher generator's collection
// stages alberti / two_line_pair / dummy_groups / book_cipher (js/ciphers_collection.js).

#include "handcode.h"

static inline int md(int v, int n) { v %= n; return v < 0 ? v + n : v; }

int alberti_parse(const char *s, int c[], int cap[], int max) {
    int n = 0, cur = 0;
    for (const char *p = s; *p && n < max; p++) {
        if (*p >= 'A' && *p <= 'Z') cur = *p - 'A';
        else if (*p >= 'a' && *p <= 'z') { c[n] = *p - 'a'; cap[n] = cur; n++; }
    }
    return n;
}

void alberti_decrypt(const int c[], const int cap[], int n, const int inner[26], int ix, int pt[]) {
    int pos[26];
    for (int i = 0; i < 26; i++) pos[inner[i]] = i;
    for (int i = 0; i < n; i++) pt[i] = md(pos[c[i]] + cap[i] - ix, 26);
}

void alberti_decrypt_sig(const int c[], const int cap[], int n, const int sig[26], int pt[]) {
    for (int i = 0; i < n; i++) pt[i] = md(sig[c[i]] + cap[i], 26);
}

int alberti_inner_from_sig(const int sig[26], int inner[26]) {
    // inner[(sig[c] + ix) mod 26] = c. A keyed ring is keyword + ascending tail: score each
    // rotation by its longest ascending run ending at the last cell.
    int best = -1, bix = 0;
    for (int ix = 0; ix < 26; ix++) {
        int ring[26];
        for (int c = 0; c < 26; c++) ring[md(sig[c] + ix, 26)] = c;
        int run = 1;
        for (int i = 25; i > 0 && ring[i - 1] < ring[i]; i--) run++;
        if (run > best) { best = run; bix = ix; }
    }
    for (int c = 0; c < 26; c++) inner[md(sig[c] + bix, 26)] = c;
    return bix;
}

static const char *CONS = "BCDFGHJKLMNPQRSTVWXYZ", *VOW = "AEIOU";

void twoline_decode(const int a[], const int b[], int n, int pt[]) {
    int ring_of[26], idx[26];
    for (int i = 0; i < 26; i++) ring_of[i] = -1;
    for (int i = 0; CONS[i]; i++) { ring_of[CONS[i] - 'A'] = 0; idx[CONS[i] - 'A'] = i; }
    for (int i = 0; VOW[i]; i++) { ring_of[VOW[i] - 'A'] = 1; idx[VOW[i] - 'A'] = i; }
    for (int i = 0; i < n; i++) {
        int sc = a[i], k = b[i], R = ring_of[sc], rn = R ? 5 : 21, x = idx[sc];
        const char *ring = R ? VOW : CONS;
        int y = (ring_of[k] == R) ? md((x + idx[k]) * (rn == 21 ? 11 : 3), rn)   // midpoint: 2^-1 mod n
                                  : md(x + k + 1, rn);                            // instruction number A=1
        pt[i] = ring[y] - 'A';
    }
}

int dummy_strip(const int letters[], const int gstart[], const int glen[], int ng,
                const int pos[], int np, int out[]) {
    int m = 0;
    for (int g = 0; g < ng; g++) {
        bool drop = false;
        for (int q = 0; q < np; q++) if (pos[q] == g + 1) drop = true;
        if (drop) continue;
        for (int j = 0; j < glen[g]; j++) out[m++] = letters[gstart[g] + j];
    }
    return m;
}

int book_decode(const char *ct, char *const words[], int nwords, int out[], int max) {
    int n = 0;
    const char *p = ct;
    while (*p && n < max) {
        if (!isdigit((unsigned char) *p)) { p++; continue; }
        long w = 0, q = 0;
        while (isdigit((unsigned char) *p)) w = w * 10 + (*p++ - '0');
        if (*p == '.' && isdigit((unsigned char) p[1])) { p++; while (isdigit((unsigned char) *p)) q = q * 10 + (*p++ - '0'); }
        int v = -1;
        if (w >= 1 && w <= nwords) {
            const char *word = words[w - 1];
            long len = (long) strlen(word);
            if (q == 0) v = word[0] - 'A';
            else if (q <= len) v = word[q - 1] - 'A';
        }
        out[n++] = v;
    }
    return n;
}
