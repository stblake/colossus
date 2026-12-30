//
//  Primitive tests for the stepkey family (stepkey.c): byte-for-byte KATs against David
//  Oranchak's cipher generator for all nine variants (cg_oracle kat_stepkey.js) + round trips.
//

#include "colossus.h"
#include "stepkey.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION";
static const int G1[17] = {3,11,4,22,9,0,7,15,1,19,24,5,13,2,18,8,25};
static const int G2[29] = {1,14,20,7,18,5,9,12,0,23,3,16,21,6,10,2,17,11,24,4,19,8,13,22,15,25,1,9,14};

static void kw_alpha(const char *kw, int out[26]) {
    int used[26] = {0}, w = 0;
    for (const char *p = kw; *p; p++) { int c = *p - 'A'; if (!used[c]) { used[c] = 1; out[w++] = c; } }
    for (int c = 0; c < 26; c++) if (!used[c]) out[w++] = c;
}

static void check(int v, const SkKey *k, const char *pt, const char *want) {
    int n = (int) strlen(pt), p[128] = {0}, c[128], b[128];
    for (int i = 0; i < n; i++) p[i] = pt[i] - 'A';
    sk_encrypt(v, k, p, n, c);
    char got[128]; for (int i = 0; i < n; i++) got[i] = 'A' + c[i]; got[n] = 0;
    CHECK(!strcmp(got, want), "%s KAT\n  want %s\n  got  %s", sk_variant_name(v), want, got);
    sk_decrypt(v, k, c, n, b);
    CHECK(!memcmp(b, p, sizeof(int) * (size_t) n), "%s decrypt", sk_variant_name(v));
}

int main(void) {
    init_alphabet(NULL);
    rng_state = 31337u;
    SkKey k; int sub[26], ta[26], tb[26];
    memset(&k, 0, sizeof k); k.p[0] = 7; k.p[1] = 3;
    check(SK_PROGCAESAR, &k, PT, "IOGMXAMUZJEZVMEAGOWSPFYRIIHLFUGYDQKTTUYNIIHYCTTFPYOGLYSYJHTUNWY");
    memset(&k, 0, sizeof k); k.p[0] = 3; k.p[1] = 5;
    check(SK_FIBSHIFT, &k, PT, "EJBJZMQDIAGXDDRVIISLKCCHUFOQVWIPMJIJJFHSKGBNLUJFRPZDRCGXGQPSDJD");
    memset(&k, 0, sizeof k); k.p[0] = 11;
    check(SK_DELTA, &k, PT, "MDPDIAJFCHSSTOPTDFFTUNQQOXWBRMJPCKRGXYBMSXWOBOXJHGNPCKRDIVJYQGZ");
    memset(&k, 0, sizeof k); k.p[0] = 4;
    check(SK_NEIGHBOUR, &k, PT, "PYECILUJEVKHROSOHFOLXPHUTILVUUCDMIYWFSDPCHOJNZHRGQCAIBPCALBEMON");
    memset(&k, 0, sizeof k); k.g1 = G1; k.p1 = 17; k.g2 = G2; k.p2 = 29;
    check(SK_BEAT, &k, PT, "FDRZFJDTVRUGMAJKTWWOPEQWLEUILSDOTFNFYCNWISLVTDCNQBUSLHASZGKHVTK");
    memset(&k, 0, sizeof k); kw_alpha("SHADOW", sub); k.sub = sub; k.p[0] = 5; k.p[1] = -3; k.p[2] = 9;
    check(SK_PROGSTEP, &k, PT, "GKAWKGRYSCVLCUGSDEKBXGSNOYTUJYORUWVZVTUCVRMDOMJUAEQCFRGGQKVTCKJ");
    memset(&k, 0, sizeof k); k.seed = 123456789u;
    check(SK_NOISE, &k, PT, "HDNBLXHZUFCWSWTVSSHBBXWETXHPNIKNLUIQIKBQUULWKQIGPUKBNUTQEQEONGM");
    memset(&k, 0, sizeof k); kw_alpha("GRANITE", ta); kw_alpha("VELVET", tb); k.tabA = ta; k.tabB = tb;
    check(SK_PARITY, &k, PT, "RARWAIKQSRSIIQDGTCKCGKTSBAVRQIKLALTICCDSHFAQRBIKUVKAALTFOHUQCMK");
    {   // THE QUICK BROWN FOX JUMPS OVER THE LAZY DOG, first = 3, alternating
        static const int wl[9] = { 3, 5, 5, 3, 5, 4, 3, 4, 3 };
        memset(&k, 0, sizeof k); k.p[0] = 3; k.p[1] = 1; k.wl = wl; k.nw = 9;
        check(SK_WORDCAESAR, &k, "THEQUICKBROWNFOXJUMPSOVERTHELAZYDOG", "WKHNRFZHGWTBSAJSMXPSVJQZMXLIIXWVHSK");
    }
    // Random round trips for the parameterised variants.
    for (int t = 0; t < 400; t++) {
        int v = t % SK_N_VARIANTS, n = 1 + rand_int(0, 300), p[300], c[300], b[300], g1[50], g2[50], wl[300], nw = 0;
        for (int i = 0; i < n; i++) p[i] = rand_int(0, 26);
        memset(&k, 0, sizeof k);
        k.p[0] = 1 + rand_int(0, 25); k.p[1] = rand_int(-12, 13); k.p[2] = rand_int(0, 26);
        if (v == SK_PROGSTEP && k.p[1] == 0) k.p[1] = 1;
        k.seed = (uint32_t) rand_int(1, 1 << 30);
        k.p1 = 2 + rand_int(0, 20); k.p2 = 2 + rand_int(0, 40);
        for (int i = 0; i < 50; i++) { g1[i] = rand_int(0, 26); g2[i] = rand_int(0, 26); }
        k.g1 = g1; k.g2 = g2;
        kw_alpha("KRYPTOS", sub); kw_alpha("PALIMPSEST", ta); kw_alpha("ABSCISSA", tb);
        k.sub = sub; k.tabA = ta; k.tabB = tb;
        { int left = n; while (left > 0) { int w = 1 + rand_int(0, 9); if (w > left) w = left; wl[nw++] = w; left -= w; } }
        k.wl = wl; k.nw = nw;
        if (v == SK_WORDCAESAR) k.p[1] = rand_int(0, 2);
        sk_encrypt(v, &k, p, n, c);
        sk_decrypt(v, &k, c, n, b);
        CHECK(!memcmp(b, p, sizeof(int) * (size_t) n), "%s round trip n=%d", sk_variant_name(v), n);
    }
    printf("test_stepkey: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
