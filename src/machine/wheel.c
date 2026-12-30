// Small stepping machines -- see wheel.h. Mirrors singleRotor / kryha / lc4 of the cipher
// generator exactly (tests/test_wheel.c, incl. Kaminsky's published LC4 vector).

#include "wheel.h"

static const char *WHN[WH_N_VARIANTS] = { "single_rotor", "kryha", "lc4" };
const char *wh_variant_name(int v) { return (v >= 0 && v < WH_N_VARIANTS) ? WHN[v] : "?"; }
int wh_variant_parse(const char *s) {
    for (int v = 0; v < WH_N_VARIANTS; v++) if (!strcmp(s, WHN[v])) return v;
    if (!strcmp(s, "rotor")) return WH_ROTOR;
    if (!strcmp(s, "lc4_elsiefour") || !strcmp(s, "elsiefour")) return WH_LC4;
    return -1;
}

static inline int m26(int v) { v %= 26; return v < 0 ? v + 26 : v; }

void wh_rotor_encrypt(const int W[26], int start, const int pt[], int n, int ct[]) {
    for (int t = 0; t < n; t++) { int s = start + t; ct[t] = m26(W[m26(pt[t] + s)] - s); }
}
void wh_rotor_decrypt(const int W[26], int start, const int ct[], int n, int pt[]) {
    int inv[26];
    for (int i = 0; i < 26; i++) inv[W[i]] = i;
    for (int t = 0; t < n; t++) { int s = start + t; pt[t] = m26(inv[m26(ct[t] + s)] - s); }
}

void wh_kryha_encrypt(const int outer[26], const int inner[26], const int steps[], int ns, int start,
                      const int pt[], int n, int ct[]) {
    int oinv[26]; for (int i = 0; i < 26; i++) oinv[outer[i]] = i;
    int r = start;
    for (int t = 0; t < n; t++) { ct[t] = inner[m26(oinv[pt[t]] + r)]; r += steps[t % ns]; }
}
void wh_kryha_decrypt(const int outer[26], const int inner[26], const int steps[], int ns, int start,
                      const int ct[], int n, int pt[]) {
    int iinv[26]; for (int i = 0; i < 26; i++) iinv[inner[i]] = i;
    int r = start;
    for (int t = 0; t < n; t++) { pt[t] = outer[m26(iinv[ct[t]] - r)]; r += steps[t % ns]; }
}

int wh_lc4_index(int ch) {
    const char *p = strchr(LC4_ALPHA, toupper(ch));
    return (ch && p) ? (int) (p - LC4_ALPHA) : -1;
}

void wh_lc4_run(const int state[36], const int nonce[], int nn, const int in[], int n, int out[], int decrypt) {
    int g[6][6], mi = 0, mj = 0;
    for (int r = 0; r < 6; r++) for (int c = 0; c < 6; c++) g[r][c] = state[6 * r + c];
    for (int q = -nn; q < n; q++) {
        int dec = q >= 0 ? decrypt : 0, v = q < 0 ? nonce[q + nn] : in[q];
        int mv = g[mi][mj], dx = mv % 6, dy = mv / 6, r = 0, c = 0, x = 0, y = 0, pv, cv;
        if (!dec) {
            for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) if (g[a][b] == v) { r = a; c = b; }
            x = (r + dy) % 6; y = (c + dx) % 6; pv = v; cv = g[x][y];
        } else {
            for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) if (g[a][b] == v) { x = a; y = b; }
            r = ((x - dy) % 6 + 6) % 6; c = ((y - dx) % 6 + 6) % 6; cv = v; pv = g[r][c];
        }
        int last = g[r][5];                                         // rotate row r right by one
        for (int b = 5; b > 0; b--) g[r][b] = g[r][b - 1];
        g[r][0] = last;
        if (mi == r) mj = (mj + 1) % 6;
        if (x == r) y = (y + 1) % 6;
        int lastc = g[5][y];                                        // rotate column y down by one
        for (int a = 5; a > 0; a--) g[a][y] = g[a - 1][y];
        g[0][y] = lastc;
        if (mj == y) mi = (mi + 1) % 6;
        mi = (mi + cv / 6) % 6;
        mj = (mj + cv % 6) % 6;
        if (q >= 0) out[q] = dec ? pv : cv;
        (void) c;
    }
}
