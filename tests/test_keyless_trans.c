//
//  Primitive tests for the keyless / small-parameter transpositions (keyless_trans.c). Every
//  variant is pinned byte-for-byte to David Oranchak's cipher generator (cg_oracle
//  kat_keyless.js) and round-tripped over random lengths / parameters.
//

#include "colossus.h"
#include "keyless_trans.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSIONX";

typedef struct { const char *name; int v; int p[4]; const char *ct; } Kat;
static const Kat KATS[] = {
    { "skip7",     KT_SKIP,     {7},         "BSHNSLEAQXNSABFIUINEEGAOLNFOELNEETEOIWTIHCHHESTBDTNGTCUEUADEISNL" },
    { "skip8",     KT_SKIP,     {8},         "BUDHELUQEBIEOIALTTNAFENUWLGBLSCSEEASITEIESNEGHOONHDNHEFNSATCTNIX" },
    { "rev",       KT_REVERSE,  {0},         "XNOISULQIFOECNAUNEHTSEILTHGILFOECNESBAEHTDNAGNIDAHSELTBUSNEEWTEB" },
    { "pair",      KT_PAIRSWAP, {0},         "EBWTEESNBULTSEAHIDGNNATDEHBAESCNOELFGITHILSEHTNEAUCNOEIFLQSUOIXN" },
    { "faro_out3", KT_FARO,     {0, 3},      "BUDHELUQEBIEOIALTTNAFENUWLGBLSCSEEASITEIESNEGHOONHDNHEFNSATCTNIX" },
    { "faro_in2",  KT_FARO,     {1, 2},      "UEDBAOIENFNTCLGWEIAEOGNEFHDNITTSQLHULIEBUEATSSBLITSEOHESNENHXNCA" },
    { "jos5",      KT_JOSEPHUS, {5},         "EBHGHEFTTAFSBNENECGSNQNESNSIHEIWATOEOXTDLNUUALISBEEAULHTIIOLDECN" },
    { "knight",    KT_KNIGHT,   {4, 7, 1, 2}, "BEUEDAHNEEEBSIHNDATNTSLAGTBWSEILTUEAOEOGIHEENFNFHLTSNCICQILOUNXS" },
    { "faces5",    KT_SCYTALE_FACES, {5},    "BETAAENLLHNIIENLDNACIIECQOTSEIDBEGENELNWUSNTSOHSUOUXEBHGHEFTTAFS" },
    { "insc",      KT_INSCRIPTION, {8, KT_ROT_CW90, 4, KT_ROT_CW270}, "EBOEFTLWIEGEHNTSLUIBETSLTEHSEHNAUDAINNCGEAONFDITQHLEUASBISOENNXC" },
    { "spiral",    KT_ROUTE, {7, KT_ROUTE_SPIRAL},         "BETWEENSABFIUINXQAELSNHSUBTLEGAOLNFOISULNSIEDADINEETEOECTGNTHCHH" },
    { "spiralccw", KT_ROUTE, {7, KT_ROUTE_SPIRAL_CCW},     "BSHNSLEAQXNIUIFBASNEEWTEUADEISNLUSIOFNLOAGELTBDTNGTCEOETEENIHCHH" },
    { "snake",     KT_ROUTE, {7, KT_ROUTE_SNAKE},          "BETWEENSELTBUSHADINGABAEHTDNSENCEOFILTHGILESTHENUIFOECNAQLUSIONX" },
    { "columns",   KT_ROUTE, {7, KT_ROUTE_COLUMNS},        "BSHNSLEAQXEUADEISNLTBDTNGTCUWTIHCHHESELNEETEOIEEGAOLNFONSABFIUIN" },
    { "snakecols", KT_ROUTE, {7, KT_ROUTE_SNAKE_COLUMNS},  "BSHNSLEAQXLNSIEDAUETBDTNGTCUSEHHCHITWELNEETEOIOFNLOAGEENSABFIUIN" },
    { "diagonal",  KT_ROUTE, {7, KT_ROUTE_DIAGONAL},       "BESTUHWBANETDDSELITELNENHNIESGECGSAAAEHTNQBOTHCLXFLEEUINOSUFIION" },
    { "colsuprtl", KT_ROUTE, {7, KT_ROUTE_COLUMNS_UP_RTL}, "NIUIFBASNOFNLOAGEEIOETEENLESEHHCHITWUCTGNTDBTLNSIEDAUEXQAELSNHSB" },
};

static void idx(const char *s, int out[]) { for (int i = 0; s[i]; i++) out[i] = s[i] - 'A'; }
static void str(const int v[], int n, char out[]) { for (int i = 0; i < n; i++) out[i] = 'A' + v[i]; out[n] = 0; }

static bool is_perm(const int perm[], int n) {
    static unsigned char seen[MAX_CIPHER_LENGTH];
    memset(seen, 0, (size_t) n);
    for (int j = 0; j < n; j++) { if (perm[j] < 0 || perm[j] >= n || seen[perm[j]]) return false; seen[perm[j]] = 1; }
    return true;
}

int main(void) {
    init_alphabet(NULL);
    rng_state = 4242u;
    int n = (int) strlen(PT), pt[128], ct[128], back[128], perm[MAX_CIPHER_LENGTH];
    idx(PT, pt);

    // 1. Generator KATs.
    for (size_t k = 0; k < sizeof KATS / sizeof KATS[0]; k++) {
        const Kat *t = &KATS[k];
        CHECK(kt_perm(t->v, n, t->p, NULL, 0, perm) == 0, "%s: perm rejected", t->name);
        kt_apply(pt, n, perm, ct);
        char got[128]; str(ct, n, got);
        CHECK(!strcmp(got, t->ct), "%s KAT\n  want %s\n  got  %s", t->name, t->ct, got);
        kt_invert(ct, n, perm, back);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "%s invert", t->name);
    }

    // 2. Word-aware variants: "THE QUICK BROWN FOX JUMPS".
    {
        const char *W = "THEQUICKBROWNFOXJUMPS";
        int wl[5] = { 3, 5, 5, 3, 5 }, wn = 21, wpt[32], wct[32];
        idx(W, wpt);
        int p[4] = {0};
        CHECK(kt_perm(KT_REVWORDS, wn, p, wl, 5, perm) == 0, "revwords perm");
        kt_apply(wpt, wn, perm, wct);
        char got[32]; str(wct, wn, got);
        CHECK(!strcmp(got, "EHTKCIUQNWORBXOFSPMUJ"), "revwords KAT (%s)", got);
        int q[4] = { 3, 2, 0, 0 };                  // CAT -> read order [1,0,2] = lex rank 2
        CHECK(kt_perm(KT_WORDCOL, wn, q, wl, 5, perm) == 0, "wordcol perm");
        kt_apply(wpt, wn, perm, wct);
        str(wct, wn, got);
        CHECK(!strcmp(got, "HTEUKQCIRNBWOOFXUSJPM"), "wordcol KAT (%s)", got);
    }

    // 3. Scytale (collection) == route 'columns' at width ceil(n/rows).
    {
        int p1[4] = { 5 }, p2[4] = { (n + 4) / 5, KT_ROUTE_COLUMNS }, perm2[128];
        kt_perm(KT_SCYTALE, n, p1, NULL, 0, perm);
        kt_perm(KT_ROUTE, n, p2, NULL, 0, perm2);
        CHECK(!memcmp(perm, perm2, sizeof(int) * (size_t) n), "scytale == route columns");
    }

    // 4. Every variant yields a permutation over random lengths / parameters.
    for (int trial = 0; trial < 3000; trial++) {
        int len = 2 + rand_int(0, 300), v = rand_int(0, KT_WORDCOL + 1), p[4] = {0};
        int wl[400], nw = 0;
        switch (v) {
        case KT_SKIP: p[0] = 1 + rand_int(0, len); break;
        case KT_FARO: p[0] = rand_int(0, 2); p[1] = 1 + rand_int(0, 20); break;
        case KT_JOSEPHUS: p[0] = 2 + rand_int(0, 39); break;
        case KT_ROUTE: p[0] = 2 + rand_int(0, 30); p[1] = rand_int(0, KT_N_ROUTES); break;
        case KT_SCYTALE: p[0] = 2 + rand_int(0, 20); break;
        case KT_SCYTALE_FACES: p[0] = 2 + rand_int(0, len < 20 ? len - 1 : 19); break;
        case KT_KNIGHT: p[0] = 2 + rand_int(0, 15); p[1] = 2 + rand_int(0, 20); p[2] = 1 + rand_int(0, 2); p[3] = 1 + rand_int(0, 3); break;
        case KT_INSCRIPTION: p[0] = 1 + rand_int(0, len); p[1] = rand_int(0, 3); p[2] = 1 + rand_int(0, len); p[3] = rand_int(0, 3); break;
        case KT_WORDCOL: p[0] = 2 + rand_int(0, 5); p[1] = rand_int(0, kt_factorial(p[0])); /* fallthrough */
        case KT_REVWORDS: { int left = len; while (left > 0) { int w = 1 + rand_int(0, 9); if (w > left) w = left; wl[nw++] = w; left -= w; } break; }
        default: break;
        }
        if (kt_perm(v, len, p, wl, nw, perm) != 0) continue;   // invalid params for this length
        CHECK(is_perm(perm, len), "%s(len=%d p=%d,%d,%d,%d) not a permutation", kt_variant_name(v), len, p[0], p[1], p[2], p[3]);
    }

    // 5. Null every n-th.
    {
        int out[128];
        int m = kt_null_nth(pt, n, 4, 2, out);
        CHECK(m == 16 && out[0] == pt[1] && out[1] == pt[5], "null nth n=4 pos=2");
    }

    printf("test_keyless_trans: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
