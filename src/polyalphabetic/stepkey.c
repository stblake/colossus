// Position- / text-keyed shift cipher primitives -- see stepkey.h. Each mirrors the cipher
// generator's JS exactly (pinned by tests/test_stepkey.c).

#include "stepkey.h"

static const char *SKN[SK_N_VARIANTS] = {
    "progcaesar", "fibshift", "wordcaesar", "delta", "neighbour", "beat", "progstep", "noise", "parity"
};
const char *sk_variant_name(int v) { return (v >= 0 && v < SK_N_VARIANTS) ? SKN[v] : "?"; }
int sk_variant_parse(const char *s) {
    for (int v = 0; v < SK_N_VARIANTS; v++) if (!strcmp(s, SKN[v])) return v;
    return -1;
}

static inline int m26(int v) { v %= 26; return v < 0 ? v + 26 : v; }

// Per-position additive shift for the purely additive variants (NOT delta / neighbour / progstep
// / parity). Fills sh[0..n-1].
static void additive_shifts(int variant, const SkKey *k, int n, int sh[]) {
    switch (variant) {
    case SK_PROGCAESAR:
        for (int i = 0; i < n; i++) sh[i] = m26(k->p[0] + k->p[1] * (i % 26));
        break;
    case SK_FIBSHIFT: {
        int x = m26(k->p[0]), y = m26(k->p[1]);
        for (int i = 0; i < n; i++) { sh[i] = x; int t = (x + y) % 26; x = y; y = t; }
        break;
    }
    case SK_WORDCAESAR: {
        int i = 0;
        for (int w = 0; w < k->nw; w++) {
            int s = (w == 0 ? k->p[0] : k->wl[w - 1]) * ((k->p[1] && (w & 1)) ? -1 : 1);
            for (int j = 0; j < k->wl[w] && i < n; j++) sh[i++] = m26(s);
        }
        while (i < n) sh[i++] = 0;
        break;
    }
    case SK_BEAT:
        for (int i = 0; i < n; i++) sh[i] = m26(k->g1[i % k->p1] + k->g2[i % k->p2]);
        break;
    case SK_NOISE: {
        uint32_t s = k->seed;
        for (int i = 0; i < n; i++) sh[i] = sk_mul26(sk_mulberry32(&s));
        break;
    }
    default:
        for (int i = 0; i < n; i++) sh[i] = 0;
    }
}

void sk_encrypt(int variant, const SkKey *k, const int pt[], int n, int ct[]) {
    static _Thread_local int sh[MAX_CIPHER_LENGTH];
    switch (variant) {
    case SK_DELTA:
        for (int i = 0; i < n; i++) ct[i] = (i == 0) ? m26(pt[0] + k->p[0]) : m26(pt[i] - pt[i - 1]);
        return;
    case SK_NEIGHBOUR:
        memcpy(ct, pt, sizeof(int) * (size_t) n);
        for (int r = 0; r < k->p[0]; r++) for (int i = 0; i < n - 1; i++) ct[i] = m26(ct[i] + ct[i + 1]);
        return;
    case SK_PROGSTEP:
        for (int i = 0; i < n; i++) ct[i] = k->sub[m26(pt[i] + k->p[2] + k->p[1] * (i / k->p[0]))];
        return;
    case SK_PARITY:
        for (int i = 0; i < n; i++) ct[i] = (sk_parity(i) ? k->tabB : k->tabA)[pt[i]];
        return;
    default:
        additive_shifts(variant, k, n, sh);
        for (int i = 0; i < n; i++) ct[i] = m26(pt[i] + sh[i]);
    }
}

void sk_decrypt(int variant, const SkKey *k, const int ct[], int n, int pt[]) {
    static _Thread_local int sh[MAX_CIPHER_LENGTH];
    switch (variant) {
    case SK_DELTA:
        for (int i = 0; i < n; i++) pt[i] = (i == 0) ? m26(ct[0] - k->p[0]) : m26(ct[i] + pt[i - 1]);
        return;
    case SK_NEIGHBOUR:
        memcpy(pt, ct, sizeof(int) * (size_t) n);
        for (int r = 0; r < k->p[0]; r++) for (int i = n - 2; i >= 0; i--) pt[i] = m26(pt[i] - pt[i + 1]);
        return;
    case SK_PROGSTEP: {
        int inv[26];
        for (int x = 0; x < 26; x++) inv[k->sub[x]] = x;
        for (int i = 0; i < n; i++) pt[i] = m26(inv[ct[i]] - k->p[2] - k->p[1] * (i / k->p[0]));
        return;
    }
    case SK_PARITY: {
        int ia[26], ib[26];
        for (int x = 0; x < 26; x++) { ia[k->tabA[x]] = x; ib[k->tabB[x]] = x; }
        for (int i = 0; i < n; i++) pt[i] = (sk_parity(i) ? ib : ia)[ct[i]];
        return;
    }
    default:
        additive_shifts(variant, k, n, sh);
        for (int i = 0; i < n; i++) pt[i] = m26(ct[i] - sh[i]);
    }
}
