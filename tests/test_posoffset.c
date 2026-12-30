//
//  Primitive tests for the position-offset polyalphabetic family (posoffset.c). Framework-free;
//  built by `make test`. Pins all 14 schemes byte-for-byte against David Oranchak's
//  cipher-generator (js/ciphers_offset.js, the `poff_*` types), checks the term-string parser,
//  the placement-equivalence folding, and encrypt/decrypt round-trips over random keys.
//

#include "colossus.h"
#include "posoffset.h"
#include "keyed_alpha.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static void to_idx(const char *s, int out[]) { for (int i = 0; s[i]; i++) out[i] = s[i] - 'A'; }
static void to_str(const int v[], int n, char out[]) { for (int i = 0; i < n; i++) out[i] = 'A' + v[i]; out[n] = 0; }

// Generator vectors: node gen.js <id> enc '<key>' <PT> (cg_oracle, outside the repo).
static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION";
typedef struct { const char *id; const char *kw1, *kw2, *ind, *offset; int origin; const char *ct; } Kat;
static const Kat KATS[] = {
    { "vigenere",     "", "", "PALIMPSEST", "+5-12", 1, "QEEELOARHKYNRCQMSJCRHFGFSSREJRWWJQGBBLAIWELWWNNUPRAANUKQBIFLXOY" },
    { "beaufort",     "", "", "PALIMPSEST", "+5-12", 1, "OWSMDGAHTIMRJSCMMTCFHFATEKRCZJWSBOWFLZMWAODMKZFUBRAWFSAAVMRBHMY" },
    { "porta",        "", "", "PALIMPSEST", "+5-12", 1, "VRBFUWHGBSEZXAYTXVGYQERAZYVPKXJZTASTRVQMQTUDFXVKKVHOVLUZLWCJPBI" },
    { "autokey",      "", "", "ABSCISSA",   "+3*7-4", 0, "BHPEYKVPYKTQXNSSDRQDWELWTXAWSTUBXGVJDPBEENHDHVVSXHSXGGWKKNLAYQI" },
    { "quagmire1",    "KRYPTOS", "", "ABSCISSA", "-7+9", 0, "BFPSMWEGVANKKPEFIOAEEHYAKIVXIXFDFAYUPXYWJICHLWTJLFIIQUSDPNIDSSG" },
    { "quagmire1_pt", "KRYPTOS", "", "ABSCISSA", "-7+9", 0, "BFPSMWESBTMLKFDFINBEYFYQTIVRFXQDFXYZPXYZTILXAWTTUFMIQRSDZNIQBFO" },
    { "quagmire2",    "KRYPTOS", "", "ABSCISSA", "-7+9", 0, "BFZONDNGYAXOLVLFIOJEEQFNKIVXBEODFWFYVEFJLIJXHDANOFRIRUZDYPMTYSP" },
    { "quagmire2_key","KRYPTOS", "", "ABSCISSA", "-7+9", 0, "BFZONDNSBAWMLVMFIUIEEVFPLICTBEQDFWFYVEFZLIJAHDALXFWIWXSDZUYPZVU" },
    { "quagmire3",    "KRYPTOS", "", "ABSCISSA", "-7+9", 0, "INDSKLZNFHBIIDVMQBVRRCMHXQJFVMAKNHNSSMPDWVROTNIHVMDQOIHQTBTKVGB" },
    { "quagmire3_pt", "KRYPTOS", "", "ABSCISSA", "-7+9", 0, "INDSKLZSIAAZXKXNVRVMFKNTAVJONMELNENGPMNGAVSEHLHABNAVTFGLGRPTIKC" },
    { "quagmire3_key","KRYPTOS", "", "ABSCISSA", "-7+9", 0, "INDSKLZQCHBXXDZNVYUMMYNHXVJEVMKLNHNBPMNDWVWUZLHWZNPVTIGLPRPLSGR" },
    { "quagmire4",    "KRYPTOS", "BERLINCLOCK", "PALIMPSEST", "+5-12", 1, "YUOEWZAJCUKDLFIUOMCUPJZOKDYZXCUMDUTPPKDTKUFZKZCXKZYQHYXGZLAZNJW" },
    { "quagmire4_pt", "KRYPTOS", "BERLINCLOCK", "PALIMPSEST", "+5-12", 1, "YUOEJMOUVUCRPZBJZHSVWVZRRBQKTVICNTDKKMOWIUDAMSJVPVOPGWQYKGFZNJW" },
    { "quagmire4_key","KRYPTOS", "BERLINCLOCK", "PALIMPSEST", "+5-12", 1, "YUOEVWCRKQDRPGBUZHKYMUNGRBYKXYLGKLPKKMOTLUDCDVUXPYOPGOUYNFCZNJW" },
};

int main(void) {
    init_alphabet(NULL);
    rng_state = 12345u;

    // 1. Parser.
    PosOffset o;
    CHECK(posoff_parse("+5-12", &o) == 0 && o.nterms == 2 && o.coef[0] == 1 && o.modulus[0] == 5
          && o.coef[1] == -1 && o.modulus[1] == 12, "parse +5-12");
    CHECK(posoff_parse("+2*7", &o) == 0 && o.nterms == 1 && o.coef[0] == 2 && o.modulus[0] == 7, "parse +2*7");
    CHECK(posoff_parse("i mod 5 - i mod 12", &o) == 0 && o.nterms == 2 && o.coef[1] == -1, "parse i mod form");
    CHECK(posoff_parse("5,-12", &o) == 0 && o.nterms == 2 && o.modulus[1] == 12, "parse comma form");
    CHECK(posoff_parse("+1", &o) != 0, "reject modulus 1");
    CHECK(posoff_parse("+26*5", &o) != 0, "reject coef multiple of 26");
    CHECK(posoff_parse("+5x", &o) != 0, "reject junk");
    char buf[64];
    posoff_parse("-3*7+4", &o); posoff_format(&o, buf);
    CHECK(!strcmp(buf, "-3*7+4"), "format round trip (%s)", buf);

    // 2. Placement folding: 14 distinct schemes; equivalent placements collapse.
    CHECK(posoff_scheme_index(POFF_BASE_VIG, POFF_PLACE_PT) == posoff_scheme_index(POFF_BASE_VIG, POFF_PLACE_CT), "vig folds");
    CHECK(posoff_scheme_index(POFF_BASE_Q1, POFF_PLACE_KEY) == posoff_scheme_index(POFF_BASE_Q1, POFF_PLACE_CT), "q1 key==ct");
    CHECK(posoff_scheme_index(POFF_BASE_Q2, POFF_PLACE_PT) == posoff_scheme_index(POFF_BASE_Q2, POFF_PLACE_KEY), "q2 pt==key");
    CHECK(posoff_scheme_index(POFF_BASE_Q3, POFF_PLACE_KEY) != posoff_scheme_index(POFF_BASE_Q3, POFF_PLACE_PT), "q3 distinct");

    // 3. Generator KATs (encrypt AND decrypt), all 14 schemes.
    int n = (int) strlen(PT);
    int pt[256], ct[256], back[256], O[256], AP[26], AC[26], sh[64];
    to_idx(PT, pt);
    for (size_t k = 0; k < sizeof(KATS) / sizeof(KATS[0]); k++) {
        const Kat *t = &KATS[k];
        int si = -1;
        for (int s = 0; s < POFF_N_SCHEMES; s++) if (!strcmp(POFF_SCHEMES[s].id, t->id)) si = s;
        CHECK(si >= 0, "scheme %s registered", t->id);
        if (si < 0) continue;
        int base = POFF_SCHEMES[si].base, place = POFF_SCHEMES[si].place;
        PosOffset off; posoff_parse(t->offset, &off); off.origin = t->origin;
        posoff_offsets(&off, n, O);
        int P = posoff_key_from_words(base, t->kw1, t->kw2, t->ind, AP, AC, sh);
        posoff_encrypt(ct, pt, n, base, place, AP, AC, sh, P, O);
        char got[256]; to_str(ct, n, got);
        CHECK(!strcmp(got, t->ct), "KAT encrypt %s\n  want %s\n  got  %s", t->id, t->ct, got);
        int cin[256]; to_idx(t->ct, cin);
        posoff_decrypt(back, cin, n, base, place, AP, AC, sh, P, O);
        int ok = 1; for (int i = 0; i < n; i++) if (back[i] != pt[i]) ok = 0;
        CHECK(ok, "KAT decrypt %s", t->id);
        // The report's indicator letters must invert the conversion.
        if (base != POFF_BASE_AUTO) {
            char ind[64]; posoff_indicator_string(base, AP, AC, sh, P, ind);
            CHECK(!strcmp(ind, t->ind), "indicator round trip %s (%s)", t->id, ind);
        }
    }

    // 4. Random round-trips: every scheme x random keyed alphabets / shifts / offsets / lengths.
    for (int trial = 0; trial < 400; trial++) {
        int si = trial % POFF_N_SCHEMES;
        int base = POFF_SCHEMES[si].base, place = POFF_SCHEMES[si].place;
        int len = 1 + rand_int(0, 200), P = 1 + rand_int(0, 15);
        for (int i = 0; i < len; i++) pt[i] = rand_int(0, 26);
        for (int i = 0; i < 26; i++) AP[i] = AC[i] = i;
        if (base >= POFF_BASE_Q1) {
            if (base != POFF_BASE_Q2) ka_random(AP, 26, 1 + rand_int(0, 10));
            if (base == POFF_BASE_Q3) memcpy(AC, AP, sizeof(AP));
            else if (base != POFF_BASE_Q1) ka_random(AC, 26, 1 + rand_int(0, 10));
        }
        for (int j = 0; j < P; j++) sh[j] = rand_int(0, 26);
        PosOffset off; off.nterms = 1 + rand_int(0, 3); off.origin = rand_int(0, 2);
        for (int t = 0; t < off.nterms; t++) { off.modulus[t] = 2 + rand_int(0, 19); off.coef[t] = rand_int(0, 2) ? 1 : -1; }
        posoff_offsets(&off, len, O);
        posoff_encrypt(ct, pt, len, base, place, AP, AC, sh, P, O);
        posoff_decrypt(back, ct, len, base, place, AP, AC, sh, P, O);
        int ok = 1; for (int i = 0; i < len; i++) if (back[i] != pt[i]) ok = 0;
        CHECK(ok, "round trip %s len=%d P=%d", POFF_SCHEMES[si].id, len, P);
    }

    // 5. A zero offset reduces each base to the plain cipher: vig decrypt == c - k.
    {
        PosOffset z; z.nterms = 1; z.coef[0] = 26 + 26; z.modulus[0] = 5; z.origin = 0; // 52 == 0 mod 26
        posoff_offsets(&z, 30, O);
        int ok = 1; for (int i = 0; i < 30; i++) if (O[i]) ok = 0;
        CHECK(ok, "coef multiple of 26 gives a zero offset");
    }

    printf("test_posoffset: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
