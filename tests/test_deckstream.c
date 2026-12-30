//
//  Primitive tests for the passphrase-keyed deck / state ciphers (deckstream.c): byte-for-byte KATs
//  against the cipher generator for all 22 variants (cg_oracle kat_deck.js), Schneier's published
//  SOLITAIREX / CRYPTONOMICON -> KIRAKSFJAN vector, and random round trips.
//

#include "colossus.h"
#include "deckstream.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHT";
static const struct { const char *v, *ct; } KAT[] = {
    { "solitaire", "TYZOVWKKQRKXBGOISJSVXNURXNLHYORAVKQUTLIU" },
    { "solitaire_beaufort", "RQNWNOKACPYBTWAIMTSJXNOFJFLFOGRWNIGYDZUI" },
    { "solitaire_variant_beaufort", "JKNENMQAYLCZHEASOHIRDNMVRVPVMUJENSUCXBGS" },
    { "solitaire_joker_moves_2_3", "HZROYFFXTTKNUUTHZOVZUUDJFCYACQIXHDOGZGBF" },
    { "solitaire_joker_moves_2_1", "ZQKZPSCRUHSRVYCXPONMCCRHCIOZUGTXBWWJRVZF" },
    { "solitaire_no_count_cut", "HBQMEKMNRSVMVVHMLLRDKPVFOJGZEMCRXOWRNTGJ" },
    { "solitaire_no_triple_cut", "MTMTHMZIOCYURJCZHQZVCJZRIHDGXLUIGQRZWWXL" },
    { "solitaire_double_count_cut", "MGRAOKRMNBDHIQDDVHCLIMRFTELEYIVKCSMVGROG" },
    { "solitaire_top_card_output", "VDVIRTKVSHRJKYRAZVVBBQRMSUAKNKKQJBHOLJPB" },
    { "solitaire_bottom_count_output", "FNPXKNCJVEDPQFQNRBNAZOKVXLWAKWZSUJKRNFUV" },
    { "solitaire_jokers_no_skip", "TYZOVWKKQRKXBGOISJSVXNURXNLHYORAVKQUTLIU" },
    { "solitaire_half_deck", "RDECCJXXHCUUIAKKGVKRXTOIPRUYJUJFQTEAYMTN" },
    { "solitaire_one_joker", "HWNSFCGWUPTSIAMKPENGYXBHJIMNSGPYAIBLYMKP" },
    { "solitaire_rank_only", "GLZBIJXXDEXXOTOIFJSIKAHEKNLHYORNIXQUTLIU" },
    { "solitaire_two_card_sum", "NCCLQHYHKVQADJXCQCDIIEIRLQOQTKBOVXHIHVAA" },
    { "solitaire_pt_autokey", "TYALATXVXURKFVHIRDCBMIVHOCDGLSFJGSNTEVIN" },
    { "solitaire_ct_autokey", "TYOLEXDFQYKLMOMTLRCAOLVLHYXTOWUQUDEHEZZS" },
    { "solitaire_deck_successor", "IPSMIIAQKDXZLQUCWGYVBYAGAKEDPLETKCNOMVFG" },
    { "mirdek_no_iv", "KALKZOZRNULEGCVGBHPMULPVVOKRDQDTLOMTSGFD" },
    { "rc4_26", "JXTCQWMSCMBQOOFPJNKKJCYHQQYXAZTLSNBCWEDX" },
};

static void str(const int *v, int n, char *o) { for (int i = 0; i < n; i++) o[i] = 'A' + v[i]; o[n] = 0; }

int main(void) {
    init_alphabet(NULL);
    rng_state = 4711u;
    int n = (int) strlen(PT), pt[128], ct[160], back[160];
    for (int i = 0; i < n; i++) pt[i] = PT[i] - 'A';
    CHECK(DK_N_VARIANTS == 22, "22 variants (%d)", DK_N_VARIANTS);
    for (size_t t = 0; t < sizeof KAT / sizeof KAT[0]; t++) {
        int v = dk_variant_parse(KAT[t].v);
        CHECK(v >= 0, "%s parses", KAT[t].v);
        if (v < 0) continue;
        int m = dk_encrypt(&DK_VARIANTS[v].spec, "CRYPTONOMICON", NULL, 0, pt, n, ct);
        char got[160]; str(ct, m, got);
        CHECK(!strcmp(got, KAT[t].ct), "%s KAT\n  want %s\n  got  %s", KAT[t].v, KAT[t].ct, got);
        int b = dk_decrypt(&DK_VARIANTS[v].spec, "CRYPTONOMICON", 0, ct, m, back);
        CHECK(b == n && !memcmp(back, pt, sizeof(int) * (size_t) n), "%s decrypt", KAT[t].v);
    }
    {   // Spritz w = 7
        int v = dk_variant_parse("spritz_26");
        int m = dk_encrypt(&DK_VARIANTS[v].spec, "CRYPTONOMICON", NULL, 7, pt, n, ct);
        char got[160]; str(ct, m, got);
        CHECK(!strcmp(got, "KVFTNEJKAHWAPLKUZOXDWUXGXJPSWHFRCZMDVTQK"), "spritz KAT (%s)", got);
    }
    {   // Mirdek with IV (ciphertext = IV + message)
        const char *IV = "IPDZOWKGSTVARMEQYBCFJNHUL";
        int iv[25]; for (int i = 0; i < 25; i++) iv[i] = IV[i] - 'A';
        int v = dk_variant_parse("mirdek");
        int m = dk_encrypt(&DK_VARIANTS[v].spec, "KEYPHRASE", iv, 0, pt, n, ct);
        char got[160]; str(ct, m, got);
        CHECK(!strcmp(got, "IPDZOWKGSTVARMEQYBCFJNHULNHYZLHWZBGGLCCMZHVJKRYCLUJXJQHORFKFASFKW"), "mirdek KAT (%s)", got);
        int b = dk_decrypt(&DK_VARIANTS[v].spec, "KEYPHRASE", 0, ct, m, back);
        CHECK(b == n && !memcmp(back, pt, sizeof(int) * (size_t) n), "mirdek decrypt");
    }
    {   // Schneier's published vector
        const char *P = "SOLITAIREX"; int p[16], c[16]; for (int i = 0; i < 10; i++) p[i] = P[i] - 'A';
        dk_encrypt(&DK_VARIANTS[0].spec, "CRYPTONOMICON", NULL, 0, p, 10, c);
        char got[16]; str(c, 10, got);
        CHECK(!strcmp(got, "KIRAKSFJAN"), "Schneier SOLITAIREX -> KIRAKSFJAN (%s)", got);
    }
    for (int trial = 0; trial < 120; trial++) {   // random round trips
        int v = trial % DK_N_VARIANTS, len = 1 + rand_int(0, 120), p[160], c[200], b[200];
        for (int i = 0; i < len; i++) p[i] = rand_int(0, 26);
        char pass[24]; int pl = 3 + rand_int(0, 15); for (int i = 0; i < pl; i++) pass[i] = 'A' + rand_int(0, 26); pass[pl] = 0;
        int iv[25], perm[26]; for (int i = 0; i < 26; i++) perm[i] = i;
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
        for (int i = 0; i < 25; i++) iv[i] = perm[i];
        int w = 1 + 2 * rand_int(0, 12); if (w == 13) w = 15;
        int m = dk_encrypt(&DK_VARIANTS[v].spec, pass, iv, w, p, len, c);
        int bb = dk_decrypt(&DK_VARIANTS[v].spec, pass, w, c, m, b);
        CHECK(bb == len && !memcmp(b, p, sizeof(int) * (size_t) len), "%s round trip", DK_VARIANTS[v].name);
    }
    printf("test_deckstream: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
