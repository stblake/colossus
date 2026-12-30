//
//  In-process solver tests for the hand systems (TYPE handcode): Alberti BLIND at 160 letters
//  (asserted; the disk's capitals give known per-letter shifts, so one free permutation remains),
//  the generator's Alberti vector, Two-Line Pair (keyless, exact), dummy groups found blind by the
//  exhaustive removal search, and a known-book book cipher.
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "handcode.h"
#include "handcode_solver.h"
#include "keyed_alpha.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static SharedData shared;
static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";

static double run(int variant, const char *filetext, const char *bookfile, const char *want) {
    char path[64] = "/tmp/handcode_testXXXXXX";
    int fd = mkstemp(path);
    if (fd < 0) return 0;
    if (write(fd, filetext, strlen(filetext)) < 0) { }
    close(fd);
    ColossusConfig cfg; init_config(&cfg);
    cfg.cipher_type = HANDCODE; cfg.ngram_size = 4;
    apply_cipher_defaults(&cfg, false);
    cfg.hc_variant = variant;
    snprintf(cfg.ciphertext_file, sizeof cfg.ciphertext_file, "%s", path);
    if (bookfile) snprintf(cfg.hc_bookfile, sizeof cfg.hc_bookfile, "%s", bookfile);
    SolveResult res; memset(&res, 0, sizeof res);
    fflush(stdout); int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    seed_rand(5);
    char line[4 * MAX_CIPHER_LENGTH];
    snprintf(line, sizeof line, "%s", filetext);
    char *nl = strchr(line, '\n'); if (nl) *nl = 0;
    solve_cipher(line, (char *) "", &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    unlink(path);
    int n = (int) strlen(want);
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == want[i] - 'A') ok++;
    return (double) ok / n;
}

int main(void) {
    init_alphabet(NULL);
    g_ngram_logprob = true;
    shared.ngram_data = load_ngrams("ngram_data/english/english_quadgrams.txt", 4, false);
    if (!shared.ngram_data) { printf("cannot load quadgrams\n"); return 1; }
    ColossusConfig rc; init_config(&rc); rc.cipher_type = HANDCODE;
    CHECK(apply_cipher_defaults(&rc, false), "handcode registry");
    double f;

    {   // Alberti blind: our own encryption (irregular turns), 160 letters
        int inner[26]; ka_from_string("LANTERN", inner, 26);
        int ix = 0; while (inner[ix] != 'M' - 'A') ix++;
        char ct[512]; int o = 0, left = 0, shift = 0, n = 160;
        rng_state = 99u;
        for (int i = 0; i < n; i++) {
            if (left == 0) { int cap = rand_int(0, 26); shift = cap - ix; ct[o++] = (char) ('A' + cap); left = 3 + rand_int(0, 10); }
            int p = PLAINTEXT[i] - 'A';
            ct[o++] = (char) ('a' + inner[((p - shift) % 26 + 26) % 26]);
            left--;
        }
        ct[o] = 0;
        char want[200]; memcpy(want, PLAINTEXT, (size_t) n); want[n] = 0;
        f = run(HC_ALBERTI, ct, NULL, want);
        printf("  alberti blind @160          : %.1f%%\n", 100 * f);
        CHECK(f > 0.97, "alberti blind %.1f%%", 100 * f);
    }
    {   // Two-Line Pair: the generator's vector (two lines)
        f = run(HC_TWOLINE, "PUSQIONZOZNKOZMANEBRURBHCEUVXOVROAJHECYJFUOJSBALEUCWAASEQNIVUEV\n"
                            "NOACAUULFAEMWLCJTZZVZKGGMJPHNUGIRCBPPKQIECRCVEFQCKYJFMRKQJVQCGO\n",
                NULL, "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION");
        printf("  two-line pair (keyless)     : %.1f%%\n", 100 * f);
        CHECK(f > 0.999, "two-line pair %.1f%%", 100 * f);
    }
    {   // Dummy groups found blind: 160 letters in fives, two filler groups
        char s[512]; int o = 0, g = 0;
        const char *fill[2] = { "QXJZK", "VWPZQ" };
        for (int i = 0; i < 160; i += 5, g++) {
            if (g == 4 || g == 10) { o += snprintf(s + o, sizeof s - (size_t) o, "%s ", fill[g == 10]); g++; }
            o += snprintf(s + o, sizeof s - (size_t) o, "%.5s ", PLAINTEXT + i);
        }
        char want[200]; memcpy(want, PLAINTEXT, 160); want[160] = 0;
        f = run(HC_DUMMY, s, NULL, want);
        printf("  dummy groups blind          : %.1f%%\n", 100 * f);
        CHECK(f > 0.999, "dummy groups %.1f%%", 100 * f);
    }
    {   // Book cipher with a known book
        char bpath[64] = "/tmp/handcode_bookXXXXXX";
        int fd = mkstemp(bpath);
        const char *book = "The quick brown fox jumps over the lazy dog. Pack my box with five dozen liquor jugs.";
        if (fd >= 0) { if (write(fd, book, strlen(book)) < 0) { } close(fd); }
        // H(1.2) E(1.3) L(8 = Lazy) L(8) O(6 = Over) -> "HELLO"
        f = run(HC_BOOK, "1.2, 1.3, 8, 8, 6\n", bpath, "HELLO");
        unlink(bpath);
        printf("  book cipher (known book)    : %.1f%%\n", 100 * f);
        CHECK(f > 0.999, "book cipher %.1f%%", 100 * f);
    }
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
