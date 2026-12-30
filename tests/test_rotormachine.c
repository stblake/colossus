//
//  Primitive tests for the rotor / pin-and-lug machines (rotormachine.c): byte-for-byte KATs
//  against the cipher generator (cg_oracle kat_rotor.js) for Typex, M-209 (two start settings) and
//  SIGABA (CSP-889 and CSP-2900), plus self-reciprocity / round trips.
//

#include "colossus.h"
#include "rotormachine.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHT";
static void str(const int *v, int n, char *o) { for (int i = 0; i < n; i++) o[i] = 'A' + v[i]; o[n] = 0; }
static void nospace(const char *s, char *o) { int w = 0; for (; *s; s++) if (*s != ' ') o[w++] = *s; o[w] = 0; }

int main(void) {
    init_alphabet(NULL);
    int n = (int) strlen(PT), pt[64], ct[64], back[64];
    for (int i = 0; i < n; i++) pt[i] = PT[i] - 'A';
    char got[64], want[64];
    {
        TypexKey k;
        CHECK(typex_parse(&k, "MCYLPQUVRXGSAOWNBJEZIDTFHK<SWZFHMQ,KHWENRCBISXJQGOFMAPVYZDLTU<CFJMPTXZ,"
            "SUFNTKVYJXQMRBWHGPEIZLAOCD<BDGJNQUX,DTIBUWGFMOZVAEYCSJNXLKRHQP<CEGJMQT,HAFTQPZEOGKUWYBNIDRSMXCLJV<AFIKPSVY",
            "NNYNY", "1-2-3-4-5", "QWERT", "AN BC FG IE KD LU MH OR TS VZ WQ XJ YP", "ZYXWVUTSRQPONMLKJIHGFEDCBA") == 0, "typex parse");
        typex_run(&k, pt, n, ct); str(ct, n, got);
        CHECK(!strcmp(got, "VOACKDAUDJPNLXTEWPQHTQQFVHYYOLYXPSPMXOIK"), "typex KAT (%s)", got);
        typex_run(&k, ct, n, back);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "typex self-reciprocal");
    }
    const char *PINS = "FGIKOPRSUVWYZ DFGKLMOTUY ADEFGIORTUVX ACFGHILMRSU BCDEFJKLPS EFGHIJLMNP";
    const char *LUGS = "0-4 0-5*4 0-6*6 1-0*5 1-2 1-5*4 3-0*3 3-4 3-6 5-6";
    struct { const char *pos, *ct; } M[] = { { "AAAAAA", "PHYVJ PCBLT AGLBG MTIGP JYFQX FQEDW IXWHV ISOHT" },
                                             { "MNOPQK", "ERBUR PWWOQ BQOBJ OQHZP XKRDH HSLIM WMGGE MECFG" } };
    for (int t = 0; t < 2; t++) {
        M209Key k;
        CHECK(m209_parse(&k, PINS, LUGS, M[t].pos) == 0, "m209 parse");
        m209_run(&k, pt, n, ct); str(ct, n, got); nospace(M[t].ct, want);
        CHECK(!strcmp(got, want), "m209 %s KAT (%s)", M[t].pos, got);
        m209_run(&k, ct, n, back);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "m209 self-reciprocal");
    }
    struct { const char *key; int model; const char *ct; } S[] = {
        { "0R1N2N3N4R5N6N7R8N9N01234ABCDEFGHIJ01234", 889, "VVCMXJZMYKWNIEDHMIQWDGBQCFKPWFKLFLAZFKSI" },
        { "3N7R1N9N2R0N4N8R5N6N24130QWERTYUIOP97531", 2900, "UHSBKADFWWFYHGIDKMMJVUQPTVLHZUOYURQKUDPI" } };
    for (int t = 0; t < 2; t++) {
        SigabaKey k;
        CHECK(sigaba_parse(&k, S[t].key, S[t].model) == 0, "sigaba parse");
        sigaba_run(&k, pt, n, ct, 0); str(ct, n, got);
        CHECK(!strcmp(got, S[t].ct), "sigaba %d KAT (%s)", S[t].model, got);
        sigaba_run(&k, ct, n, back, 1);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "sigaba %d decrypt", S[t].model);
    }
    printf("test_rotormachine: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
