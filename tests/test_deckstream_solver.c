//
//  In-process solver tests for the passphrase-keyed deck / state ciphers (TYPE deckstream): the
//  dictionary attack over a small keyword list (-keywordfile), single words blind and two-word
//  passphrases (-deckpairs) with a crib, across Solitaire variants, the deck successor, Mirdek (with
//  and without IV), RC4-26 and Spritz-26. Planted with dk_encrypt (pinned by test_deckstream.c).
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "deckstream.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static SharedData shared;
static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE";
static char kwfile[64];

static double solve(const char *variant, const char *pass, bool pairs, int cribm, double *secs) {
    int v = dk_variant_parse(variant), n = 150, pt[200], ct[260];
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    int iv[25]; const char *IV = "IPDZOWKGSTVARMEQYBCFJNHUL"; for (int i = 0; i < 25; i++) iv[i] = IV[i] - 'A';
    int m = dk_encrypt(&DK_VARIANTS[v].spec, pass, iv, 11, pt, n, ct);
    int off = m - n;
    char cs[300], crib[300];
    for (int i = 0; i < m; i++) { cs[i] = 'A' + ct[i]; crib[i] = (i >= off && i - off < cribm) ? PLAINTEXT[i - off] : '_'; }
    cs[m] = crib[m] = 0;
    ColossusConfig cfg; init_config(&cfg);
    cfg.cipher_type = DECKSTREAM; cfg.ngram_size = 4;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.dk_variant = v; cfg.dk_pairs = pairs; cfg.n_threads = 4;
    snprintf(cfg.ks_keywordfile, sizeof cfg.ks_keywordfile, "%s", kwfile);
    SolveResult res; memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout); int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    solve_cipher(cs, cribm ? crib : (char *) "", &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    *secs = wall_time_sec() - t0;
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

int main(void) {
    init_alphabet(NULL);
    shared.ngram_data = load_ngrams("ngram_data/english/english_quadgrams.txt", 4, false);
    if (!shared.ngram_data) { printf("cannot load quadgrams\n"); return 1; }
    snprintf(kwfile, sizeof kwfile, "/tmp/colossus_deckkw_XXXXXX");
    int fd = mkstemp(kwfile);
    const char *words = "APPLES\nHARBOUR\nLANTERN\nGARDEN\nWINDOW\nKRYPTOS\nMIRROR\nPALIMPSEST\nSHADOWS\nABSCISSA\nTHUNDER\nVIOLET\n";
    if (fd < 0 || write(fd, words, strlen(words)) < 0) { printf("kw file\n"); return 1; }
    close(fd);
    struct { const char *v, *pass; bool pairs; int crib; } T[] = {
        { "solitaire", "LANTERN", false, 0 },
        { "solitaire_rank_only", "THUNDER", false, 0 },
        { "solitaire_two_card_sum", "MIRROR", false, 0 },
        { "solitaire_pt_autokey", "VIOLET", false, 0 },
        { "solitaire_deck_successor", "HARBOUR", false, 0 },
        { "solitaire", "GARDENWINDOW", true, 12 },
        { "mirdek", "SHADOWSTHUNDER", true, 12 },
        { "mirdek_no_iv", "LANTERN", false, 0 },
        { "rc4_26", "PALIMPSEST", false, 0 },
        { "spritz_26", "KRYPTOS", false, 0 },
    };
    printf("\n[deckstream dictionary attack, 150 letters, 12-word list]\n");
    for (size_t t = 0; t < sizeof T / sizeof T[0]; t++) {
        double secs, f = solve(T[t].v, T[t].pass, T[t].pairs, T[t].crib, &secs);
        printf("  %-26s %-15s %s: %.1f%%  [%.1fs]\n", T[t].v, T[t].pass, T[t].pairs ? "pairs+crib" : "blind     ", 100 * f, secs);
        CHECK(f > 0.999, "%s %s %.1f%%", T[t].v, T[t].pass, 100 * f);
    }
    unlink(kwfile);
    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
