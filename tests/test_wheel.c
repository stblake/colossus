//
//  Primitive tests for the small stepping machines (wheel.c): Kaminsky's published LC4 vector,
//  generator KATs for Kryha and the single rotor (incl. the generator's "rotor I wiring from 0
//  enciphers AAA as EJK" hand vector), the start-absorption identity, and round trips.
//

#include "colossus.h"
#include "wheel.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static void idx(const char *s, int *o) { for (int i = 0; s[i]; i++) o[i] = s[i] - 'A'; }
static void str(const int *v, int n, char *o) { for (int i = 0; i < n; i++) o[i] = 'A' + v[i]; o[n] = 0; }

int main(void) {
    init_alphabet(NULL);
    rng_state = 555u;
    const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHT";
    int n = (int) strlen(PT), pt[64], ct[64], back[64];
    idx(PT, pt);
    {   // LC4: Kaminsky Appendix A
        const char *ST = "XV7YDQ#OPAJ_39RZUT8B45WCSGEHMIKNF26L", *NO = "SOLWBF", *M = "IM_ABOUT_TO_PUT_THE_HAMMER_DOWN#RUBBERDUCK";
        int st[36], no[6], m[64], c[64], b[64], k = (int) strlen(M);
        for (int i = 0; i < 36; i++) st[i] = wh_lc4_index(ST[i]);
        for (int i = 0; i < 6; i++) no[i] = wh_lc4_index(NO[i]);
        for (int i = 0; i < k; i++) m[i] = wh_lc4_index(M[i]);
        wh_lc4_run(st, no, 6, m, k, c, 0);
        char got[64]; for (int i = 0; i < k; i++) got[i] = LC4_ALPHA[c[i]]; got[k] = 0;
        CHECK(!strcmp(got, "I2ZQPILR2YQGPTLTRZX2_9FZLMBO3Y8_9PYSSX8NF2"), "LC4 Kaminsky vector (%s)", got);
        wh_lc4_run(st, no, 6, c, k, b, 1);
        CHECK(!memcmp(b, m, sizeof(int) * (size_t) k), "LC4 decrypt");
    }
    {   // Kryha
        int outer[26], inner[26], steps[11] = { 3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5 };
        idx("KRYPTOSABCDEFGHIJLMNQUVWXZ", outer); idx("HXUCZVAMDSLKPEFJRIGTWOBNYQ", inner);
        wh_kryha_encrypt(outer, inner, steps, 11, 7, pt, n, ct);
        char got[64]; str(ct, n, got);
        CHECK(!strcmp(got, "JOJPXANPMQYRESOJNKIIRVXYSLMEWXJLJFYZAVKL"), "Kryha KAT (%s)", got);
        wh_kryha_decrypt(outer, inner, steps, 11, 7, ct, n, back);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "Kryha decrypt");
    }
    {   // Single rotor (Enigma rotor I wiring)
        int W[26]; idx("EKMFLGDQVZNTOWYHXUSPAIBRCJ", W);
        wh_rotor_encrypt(W, 4, pt, n, ct);
        char got[64]; str(ct, n, got);
        CHECK(!strcmp(got, "CUDYGNHURLCPKIRWXKDIEPFZXNHYWMAKOYIPNTBW"), "rotor KAT (%s)", got);
        wh_rotor_decrypt(W, 4, ct, n, back);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "rotor decrypt");
        int a[3] = { 0, 0, 0 }, c3[3]; wh_rotor_encrypt(W, 0, a, 3, c3); str(c3, 3, got);
        CHECK(!strcmp(got, "EJK"), "rotor I from 0: AAA -> EJK (%s)", got);
        // Start absorption: W'[x] = W[x + s] - s with start 0 is the same cipher.
        int W2[26]; for (int x = 0; x < 26; x++) W2[x] = ((W[(x + 4) % 26] - 4) % 26 + 26) % 26;
        int c2[64]; wh_rotor_encrypt(W2, 0, pt, n, c2);
        CHECK(!memcmp(c2, ct, sizeof(int) * (size_t) n), "rotor start absorbed into the wiring");
    }
    printf("test_wheel: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
