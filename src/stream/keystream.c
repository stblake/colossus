// Additive keystream primitives -- see keystream.h. Pinned to the cipher generator by
// tests/test_keystream.c.

#include "keystream.h"

static const char *KSN[KS_N_VARIANTS] = { "transcendental", "lcg", "lagfib", "rule30" };
const char *ks_variant_name(int v) { return (v >= 0 && v < KS_N_VARIANTS) ? KSN[v] : "?"; }
int ks_variant_parse(const char *s) {
    for (int v = 0; v < KS_N_VARIANTS; v++) if (!strcmp(s, KSN[v])) return v;
    return -1;
}

static inline int m26(long v) { v %= 26; return (int) (v < 0 ? v + 26 : v); }

// --- pi / e digits: base-10^4 fixed point ------------------------------------------
#define KS_WORDS (KS_DIGITS / 4 + 12)   // + guard words: truncation error stays far below digit 9999
static char g_ks_digits[2][KS_DIGITS + 8];
static int g_ks_ready[2];

static void fx_div(int *a, int d) {                    // a /= d  (a: integer word + fraction words)
    long r = 0;
    for (int i = 0; i < KS_WORDS; i++) { long v = r * 10000 + a[i]; a[i] = (int) (v / d); r = v % d; }
}
static void fx_addsub(int *acc, const int *t, int sign) {
    if (sign > 0) { int carry = 0; for (int i = KS_WORDS - 1; i >= 0; i--) { int v = acc[i] + t[i] + carry; carry = v / 10000; acc[i] = v % 10000; } }
    else { int borrow = 0; for (int i = KS_WORDS - 1; i >= 0; i--) { int v = acc[i] - t[i] - borrow; borrow = v < 0; acc[i] = v < 0 ? v + 10000 : v; } }
}
static int fx_zero(const int *a) { for (int i = 0; i < KS_WORDS; i++) if (a[i]) return 0; return 1; }

static void arctan_inv(int *out, int x, int mult) {     // out += mult * arctan(1/x)
    static int term[KS_WORDS], t[KS_WORDS];
    memset(term, 0, sizeof term);
    term[0] = mult; fx_div(term, x);                     // mult / x
    for (int k = 0; !fx_zero(term); k++) {
        memcpy(t, term, sizeof t); fx_div(t, 2 * k + 1);
        fx_addsub(out, t, (k % 2) ? -1 : 1);
        fx_div(term, x); fx_div(term, x);
    }
}

static void fx_to_digits(const int *a, char *out) {
    int w = sprintf(out, "%d", a[0]);
    for (int i = 1; i < KS_WORDS && w < KS_DIGITS + 4; i++) w += sprintf(out + w, "%04d", a[i]);
    out[KS_DIGITS] = '\0';
}

const char *ks_digits(int which) {
    if (g_ks_ready[which]) return g_ks_digits[which];
    static int acc[KS_WORDS];
    memset(acc, 0, sizeof acc);
    if (which == 0) { arctan_inv(acc, 5, 16); { static int neg[KS_WORDS]; memset(neg, 0, sizeof neg); arctan_inv(neg, 239, 4); fx_addsub(acc, neg, -1); } }
    else {
        static int term[KS_WORDS];
        memset(term, 0, sizeof term); term[0] = 1;
        for (int k = 1; !fx_zero(term); k++) { fx_addsub(acc, term, 1); fx_div(term, k); }
    }
    fx_to_digits(acc, g_ks_digits[which]);
    g_ks_ready[which] = 1;
    return g_ks_digits[which];
}

void ks_trans_stream(int which, int offset, int n, int K[]) {
    const char *d = ks_digits(which);
    for (int i = 0; i < n; i++) {
        int pos = offset + 2 * i;
        K[i] = (pos + 1 < KS_DIGITS) ? ((d[pos] - '0') * 10 + (d[pos + 1] - '0')) % 26 : 0;
    }
}

void ks_lcg_stream(long a, long c, long m, long seed, int n, int K[]) {
    long x = ((seed % m) + m) % m;
    for (int i = 0; i < n; i++) { x = (long) (((__int128) a * x + c) % m); if (x < 0) x += m; K[i] = m26(x); }
}

#define R30_W 101
static void r30_row(const char *kw, unsigned char row[R30_W]) {
    unsigned char base[640]; int nb = 0;
    for (const char *p = kw; *p && nb < 600; p++) {
        if (!isalpha((unsigned char) *p)) continue;
        int v = toupper((unsigned char) *p) - 'A';
        for (int b = 4; b >= 0; b--) base[nb++] = (unsigned char) ((v >> b) & 1);
    }
    if (nb == 0) base[nb++] = 1;
    for (int i = 0; i < R30_W; i++) row[i] = base[i % nb];
}
static void r30_step(unsigned char row[R30_W]) {
    unsigned char nx[R30_W];
    for (int i = 0; i < R30_W; i++) {
        int l = row[(i + R30_W - 1) % R30_W], c = row[i], r = row[(i + 1) % R30_W];
        nx[i] = (unsigned char) (l ^ (c | r));
    }
    memcpy(row, nx, sizeof nx);
}
void ks_rule30_bits(const char *keyword, int ngen, unsigned char bits[]) {
    unsigned char row[R30_W];
    r30_row(keyword, row);
    for (int g = 0; g < ngen; g++) { r30_step(row); bits[g] = row[R30_W / 2]; }
}
void ks_rule30_stream(const char *keyword, int start, int n, int K[]) {
    static _Thread_local unsigned char bits[5 * MAX_CIPHER_LENGTH + 1024];
    int ngen = start + 5 * n;
    ks_rule30_bits(keyword, ngen, bits);
    for (int i = 0; i < n; i++) {
        int v = 0;
        for (int b = 0; b < 5; b++) v = (v << 1) | bits[start + 5 * i + b];
        K[i] = v % 26;
    }
}

void ks_apply(const int pt[], int n, const int K[], int fam, int ct[]) {
    for (int i = 0; i < n; i++)
        ct[i] = fam == KS_BEAU ? m26(K[i] - pt[i]) : fam == KS_VAR ? m26(pt[i] - K[i]) : m26(pt[i] + K[i]);
}
void ks_remove(const int ct[], int n, const int K[], int fam, int pt[]) {
    for (int i = 0; i < n; i++)
        pt[i] = fam == KS_BEAU ? m26(K[i] - ct[i]) : fam == KS_VAR ? m26(ct[i] + K[i]) : m26(ct[i] - K[i]);
}

void ks_lagfib_encrypt(const int pt[], int n, int lag1, int lag2, const int primer[], int ct[]) {
    int L = lag1 > lag2 ? lag1 : lag2;
    for (int i = 0; i < n; i++) {
        int s1 = (i - lag1 + L) < L ? primer[i - lag1 + L] : pt[i - lag1];
        int s2 = (i - lag2 + L) < L ? primer[i - lag2 + L] : pt[i - lag2];
        ct[i] = m26(pt[i] + s1 + s2);
    }
}
void ks_lagfib_decrypt(const int ct[], int n, int lag1, int lag2, const int primer[], int pt[]) {
    int L = lag1 > lag2 ? lag1 : lag2;
    for (int i = 0; i < n; i++) {
        int s1 = (i - lag1 + L) < L ? primer[i - lag1 + L] : pt[i - lag1];
        int s2 = (i - lag2 + L) < L ? primer[i - lag2 + L] : pt[i - lag2];
        pt[i] = m26(ct[i] - s1 - s2);
    }
}
