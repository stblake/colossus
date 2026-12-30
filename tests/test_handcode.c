//
//  Primitive tests for the hand systems (handcode.c): generator KATs (js/ciphers_collection.js
//  alberti / two_line_pair / dummy_groups; the generator picks the Alberti capitals and the
//  Two-Line instruction letters at random, so the KATs DECRYPT its output), the one-permutation
//  Alberti form + inner-ring recovery, a book-cipher decode, and Two-Line Pair round trips.
//

#include "colossus.h"
#include "handcode.h"
#include "keyed_alpha.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION";

static void str_of(const int *x, int n, char *s) { for (int i = 0; i < n; i++) s[i] = (char) (x[i] >= 0 ? 'A' + x[i] : '?'); s[n] = 0; }

static void alberti_kat(const char *kw, char index, const char *ct) {
    int inner[26], c[256], cap[256], pt[256];
    ka_from_string(kw, inner, 26);
    int ix = 0; while (inner[ix] != index - 'a') ix++;
    int n = alberti_parse(ct, c, cap, 256);
    alberti_decrypt(c, cap, n, inner, ix, pt);
    char got[256]; str_of(pt, n, got);
    CHECK(!strcmp(got, PT), "alberti %s KAT\n  want %s\n  got  %s", kw, PT, got);
    // one-permutation form and inner-ring recovery
    int sig[26], pos[26];
    for (int i = 0; i < 26; i++) pos[inner[i]] = i;
    for (int x = 0; x < 26; x++) sig[x] = ((pos[x] - ix) % 26 + 26) % 26;
    alberti_decrypt_sig(c, cap, n, sig, pt);
    str_of(pt, n, got);
    CHECK(!strcmp(got, PT), "alberti %s sig form", kw);
    int rin[26], rix = alberti_inner_from_sig(sig, rin);
    CHECK(rix == ix && !memcmp(rin, inner, sizeof rin), "alberti %s inner recovery (ix %d vs %d)", kw, rix, ix);
}

int main(void) {
    init_alphabet(NULL);
    rng_state = 31337u;
    alberti_kat("SCULPTOR", 'k', "EhkobkksZdfnelwdzmvstTpyecOwdrlpQnthltiRteaorneapmGpmiHxpdxfhyimsvJusjwv");
    alberti_kat("PALIMPSEST", 'q', "GhnsbnnFpstjeyYygauxlMrgerczCxunobuYtwybzsMjghzojCubcxuiRvajiskZyacmhfEwla");

    {   // Two-Line Pair (keyless)
        const char *A = "PUSQIONZOZNKOZMANEBRURBHCEUVXOVROAJHECYJFUOJSBALEUCWAASEQNIVUEV";
        const char *B = "NOACAUULFAEMWLCJTZZVZKGGMJPHNUGIRCBPPKQIECRCVEFQCKYJFMRKQJVQCGO";
        int n = (int) strlen(A), a[128], b[128], pt[128];
        for (int i = 0; i < n; i++) { a[i] = A[i] - 'A'; b[i] = B[i] - 'A'; }
        twoline_decode(a, b, n, pt);
        char got[128]; str_of(pt, n, got);
        CHECK(!strcmp(got, PT), "two-line pair KAT\n  want %s\n  got  %s", PT, got);
        // round trips: every (plaintext, instruction) pair has a unique source letter
        static const char *CONS = "BCDFGHJKLMNPQRSTVWXYZ", *VOW = "AEIOU";
        int ok = 1;
        for (int p = 0; p < 26 && ok; p++) for (int k = 0; k < 26 && ok; k++) {
            int hits = 0;
            for (int s = 0; s < 26; s++) {
                bool sv = strchr(VOW, 'A' + s) != NULL, pv = strchr(VOW, 'A' + p) != NULL;
                if (sv != pv) continue;                              // the source stays on p's ring
                int out; twoline_decode(&s, &k, 1, &out);
                if (out == p) hits++;
            }
            if (hits != 1) ok = 0;
        }
        (void) CONS;
        CHECK(ok, "two-line pair: each (plaintext, instruction) has exactly one source");
    }

    {   // Dummy groups: generator output with dummies at group numbers 3, 8
        const char *S = "BETWE ENSUB TROBA TLESH ADING ANDTH EABSE OSRAO NCEOF LIGHT LIEST HENUA NCEOF IQLUS ION";
        int let[256], gs[64], gl[64], ng = 0, n = 0, out[256];
        for (const char *p = S; *p; ) {
            while (*p == ' ') p++;
            if (!*p) break;
            gs[ng] = n; gl[ng] = 0;
            while (*p && *p != ' ') { let[n++] = *p++ - 'A'; gl[ng]++; }
            ng++;
        }
        int pos[2] = { 3, 8 };
        int m = dummy_strip(let, gs, gl, ng, pos, 2, out);
        char got[256]; str_of(out, m, got);
        CHECK(!strcmp(got, PT), "dummy groups KAT\n  want %s\n  got  %s", PT, got);
    }

    {   // Book cipher: word initials and w.p letters
        char *words[] = { (char *) "THE", (char *) "QUICK", (char *) "BROWN", (char *) "FOX", (char *) "JUMPS" };
        int out[16];
        int n = book_decode("4, 2.3, 5.5, 99, 1.2", words, 5, out, 16);
        CHECK(n == 5 && out[0] == 'F' - 'A' && out[1] == 'I' - 'A' && out[2] == 'S' - 'A' && out[3] == -1 && out[4] == 'H' - 'A',
              "book cipher decode");
    }

    printf("%d checks, %d failures\n", checks, failures);
    if (failures == 0) printf("ALL TESTS PASSED\n");
    return failures ? 1 : 0;
}
