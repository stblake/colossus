//
//  Primitive tests for the additive keystream family (keystream.c): pi / e digits (spigot) match
//  the cipher generator's digit strings (head + tail), and byte-for-byte KATs against the generator
//  for transcendental / LCG / lagged-Fibonacci / Rule-30 (cg_oracle kat_keystream.js).
//

#include "colossus.h"
#include "keystream.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION";
static int pt[128], n;

static void kat(const char *name, const int K[], const char *want) {
    int ct[128], back[128];
    ks_apply(pt, n, K, KS_VIG, ct);
    char got[128]; for (int i = 0; i < n; i++) got[i] = 'A' + ct[i]; got[n] = 0;
    CHECK(!strcmp(got, want), "%s KAT\n  want %s\n  got  %s", name, want, got);
    ks_remove(ct, n, K, KS_VIG, back);
    CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "%s remove", name);
}

int main(void) {
    init_alphabet(NULL);
    n = (int) strlen(PT);
    for (int i = 0; i < n; i++) pt[i] = PT[i] - 'A';
    const char *pi = ks_digits(0), *e = ks_digits(1);
    CHECK((int) strlen(pi) == KS_DIGITS && (int) strlen(e) == KS_DIGITS, "digit string lengths");
    CHECK(!strncmp(pi, "31415926535897932384", 20), "pi head");
    CHECK(!strncmp(e, "27182818284590452353", 20), "e head");
    CHECK(!strcmp(pi + KS_DIGITS - 40, "8369998922569596881592056001016552563756"), "pi tail (digit 9999)");
    // NOTE: the generator's embedded e string is CORRUPT from digit 158 on (its tail is neither e
    // nor pi; checked against Python Decimal), so the e tail is pinned to the TRUE digits of e here
    // and the generator-matching e KAT stays inside the first 158 digits. Use -transdigits to load
    // the generator's own strings when attacking its e ciphertexts at larger offsets.
    CHECK(!strcmp(e + KS_DIGITS - 10, "1794655367"), "e tail (true digits, Decimal-verified)");

    int K[128];
    ks_trans_stream(0, 0, n, K);    kat("pi offset 0", K, "GTAWFKGHRHDXLXIRFSCZQCYEGJEKOUGQIOVZSOBEFSGAXIUYMPHXAWSVSIAEADT");
    ks_trans_stream(0, 9800, n, K); kat("pi offset 9800", K, "KGULGKHBBDTFXOLGQVCLHLEFIUQZYRBFLIWUVZTJZAYFNUSCDAZOIOVFMNWNRPZ");
    ks_trans_stream(1, 20, n, K);   kat("e offset 20", K, "JGPPNEXPTGRDTJCHIFBYYOXHFPDCUBDHRSWSHWTUBESFMNERBOFTTXXSCCZVIVD");
    ks_lcg_stream(4821, 7919, 10000, 1234, n, K); kat("lcg m=1e4", K, "OMOGZMUSHJQLDCWGGQOMZXYPIALTTKAYXOKZTKABESNOOPRFXCOCPSIMHJTQJGS");
    ks_lcg_stream(123461, 987653, 1000000, 424242, n, K); kat("lcg m=1e6", K, "EAAYFSMEDTMTVWOAIKIGDJSVAADZLWMUNCWRFKORKIHYMFZNLKWCHKWWPPVAPMM");
    ks_rule30_stream("WOLFRAM", 37, n, K); kat("rule30", K, "NVUYZCVAHGRBRWHVITZLQUKKPPIPPAVZNOKOYQUTVYFCZFSATSPPQQKETUHPWLM");

    struct { int l1, l2; const char *primer, *ct; } LF[] = {
        { 3, 5, "HAWKS", "EOHHAYNPUSPSXFTXGTFQIDRGAHGLPLSUJTLCYPGGCXDKUWEKTXHARVHZGUQNBYQ" },
        { 8, 13, "KRYPTOSABCDEF", "ZNRMZVJXWHPLNXYLTNKEWZLMVQFOSUYIRSSPTRYVQONQDRZLQQXBQGRZCEOYZWS" } };
    for (int t = 0; t < 2; t++) {
        int pr[16], ct[128], back[128];
        for (int i = 0; LF[t].primer[i]; i++) pr[i] = LF[t].primer[i] - 'A';
        ks_lagfib_encrypt(pt, n, LF[t].l1, LF[t].l2, pr, ct);
        char got[128]; for (int i = 0; i < n; i++) got[i] = 'A' + ct[i]; got[n] = 0;
        CHECK(!strcmp(got, LF[t].ct), "lagfib %d,%d KAT\n  want %s\n  got  %s", LF[t].l1, LF[t].l2, LF[t].ct, got);
        ks_lagfib_decrypt(ct, n, LF[t].l1, LF[t].l2, pr, back);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "lagfib decrypt");
    }
    printf("test_keystream: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
