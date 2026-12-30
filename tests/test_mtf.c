//
//  Primitive tests for Move-to-Front / Move-to-Back substitution (mtf.c): generator KATs
//  (js/ciphers.js move_to_front / move_to_back), round trips, and the structural fact the solver
//  rests on -- decoding from a relabelled starting list relabels the plaintext monoalphabetically.
//

#include "colossus.h"
#include "mtf.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static void kw_alpha(const char *kw, int out[26]) {
    int used[26] = {0}, w = 0;
    for (const char *p = kw; *p; p++) { int c = *p - 'A'; if (!used[c]) { used[c] = 1; out[w++] = c; } }
    for (int c = 0; c < 26; c++) if (!used[c]) out[w++] = c;
}

static void enc_check(const char *kw, const char *pt, int mode, const char *want) {
    int A[26], p[128] = {0}, c[128], b[128], n = (int) strlen(pt);
    kw_alpha(kw, A);
    for (int i = 0; i < n; i++) p[i] = pt[i] - 'A';
    mtf_encrypt(p, n, A, mode, c);
    char got[128]; for (int i = 0; i < n; i++) got[i] = 'A' + c[i]; got[n] = 0;
    CHECK(!strcmp(got, want), "%s %s KAT\n  want %s\n  got  %s", mode ? "MTB" : "MTF", kw, want, got);
    mtf_decrypt(c, n, A, mode, b);
    CHECK(!memcmp(b, p, sizeof(int) * (size_t) n), "%s %s decrypt", mode ? "MTB" : "MTF", kw);
}

int main(void) {
    init_alphabet(NULL);
    rng_state = 777u;
    enc_check("SCULPTOR", "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHT", MTF_FRONT, "JLHWCAUFHGGIGFQNORKRECEJGIFKJDHNCPRNNNLM");
    enc_check("SCULPTOR", "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHT", MTF_BACK,  "JKFTXZQABTTBTUIEEGPFVXVQTRUPQWSAXBCMMMON");
    enc_check("ABC", "BANANA", MTF_FRONT, "BBNBBB");
    enc_check("ABC", "BANANA", MTF_BACK,  "BALYYY");

    // Relabelling invariance: decode(C, pi(L)) == pi(decode(C, L)) for random L, pi.
    for (int trial = 0; trial < 300; trial++) {
        int L[26], pi[26], piL[26], c[300], p1[300], p2[300], n = 1 + rand_int(0, 299), mode = trial & 1;
        for (int i = 0; i < 26; i++) { L[i] = i; pi[i] = i; }
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = L[i]; L[i] = L[j]; L[j] = t; }
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = pi[i]; pi[i] = pi[j]; pi[j] = t; }
        for (int i = 0; i < 26; i++) piL[i] = pi[L[i]];
        for (int i = 0; i < n; i++) c[i] = rand_int(0, 26);
        mtf_decrypt(c, n, L, mode, p1);
        mtf_decrypt(c, n, piL, mode, p2);
        int ok = 1; for (int i = 0; i < n; i++) if (p2[i] != pi[p1[i]]) ok = 0;
        CHECK(ok, "relabelling invariance trial %d", trial);
        // round trip
        int back[300]; mtf_encrypt(p1, n, L, mode, back);
        CHECK(!memcmp(back, c, sizeof(int) * (size_t) n), "round trip trial %d", trial);
    }
    printf("test_mtf: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
