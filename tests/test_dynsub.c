//
//  Primitive tests for Dynamic Substitution (dynsub.c): generator KATs (js/ciphers.js
//  dynamic_substitution, incl. Ritter-style BANANA/ABC/ABC -> BBNACA), round trips, and the
//  ciphertext-side relabelling property (starting from tau o T0 relabels every output by tau).
//

#include "colossus.h"
#include "dynsub.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static void kw_alpha(const char *kw, int out[26]) {
    int used[26] = {0}, w = 0;
    for (const char *p = kw; *p; p++) { int c = *p - 'A'; if (!used[c]) { used[c] = 1; out[w++] = c; } }
    for (int c = 0; c < 26; c++) if (!used[c]) out[w++] = c;
}

static void kat(const char *akw, const char *ckw, const char *pt, const char *want) {
    int T0[26], conf[32], L = (int) strlen(ckw), n = (int) strlen(pt), p[128] = {0}, c[128], b[128];
    kw_alpha(akw, T0);
    for (int i = 0; i < L; i++) conf[i] = ckw[i] - 'A';
    for (int i = 0; i < n; i++) p[i] = pt[i] - 'A';
    dynsub_encrypt(p, n, T0, conf, L, c);
    char got[128]; for (int i = 0; i < n; i++) got[i] = 'A' + c[i]; got[n] = 0;
    CHECK(!strcmp(got, want), "dynsub %s/%s KAT\n  want %s\n  got  %s", akw, ckw, want, got);
    dynsub_decrypt(c, n, T0, conf, L, b);
    CHECK(!memcmp(b, p, sizeof(int) * (size_t) n), "dynsub %s/%s decrypt", akw, ckw);
}

int main(void) {
    init_alphabet(NULL);
    rng_state = 99u;
    kat("ABC", "ABC", "BANANA", "BBNACA");
    kat("PALIMPSEST", "SHUFFLE", "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHT", "AMRWTWHARQUWHARPIBFEUBQTQUAMBMRLFJFJWHWI");
    for (int trial = 0; trial < 300; trial++) {
        int T0[26], tau[26], tT0[26], conf[16], L = 1 + rand_int(0, 12), n = 1 + rand_int(0, 299);
        int p[300], c[300], c2[300], b[300];
        for (int i = 0; i < 26; i++) { T0[i] = i; tau[i] = i; }
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = T0[i]; T0[i] = T0[j]; T0[j] = t; }
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = tau[i]; tau[i] = tau[j]; tau[j] = t; }
        for (int i = 0; i < 26; i++) tT0[i] = tau[T0[i]];
        for (int r = 0; r < L; r++) conf[r] = rand_int(0, 26);
        for (int i = 0; i < n; i++) p[i] = rand_int(0, 26);
        dynsub_encrypt(p, n, T0, conf, L, c);
        dynsub_decrypt(c, n, T0, conf, L, b);
        CHECK(!memcmp(b, p, sizeof(int) * (size_t) n), "round trip %d", trial);
        dynsub_encrypt(p, n, tT0, conf, L, c2);
        int ok = 1; for (int i = 0; i < n; i++) if (c2[i] != tau[c[i]]) ok = 0;
        CHECK(ok, "ciphertext-side relabelling %d", trial);
    }
    printf("test_dynsub: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
