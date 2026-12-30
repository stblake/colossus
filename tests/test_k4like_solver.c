//
//  In-process solver tests for the K4-like layered schemes (TYPE k4like): the registry entry,
//  known-key decrypts through -machinekey (asserted, several schemes), and blind recovery at 200
//  letters -- a single grid autokey with a keyed alphabet, grid autokey / plaintext autokey + a
//  repeating key with -k4alphs candidates (the per-column key derivation), a repeating key read
//  down the columns, an MTB pipeline (the two-stage solve) -- asserted; a free (no candidate list)
//  two-alphabet pipeline characterised.
//

#include "colossus.h"
#include "engine.h"
#include "scoring.h"
#include "k4like.h"
#include <unistd.h>

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static SharedData shared;
static const char *PLAINTEXT =
    "WHENINTHECOURSEOFHUMANEVENTSITBECOMESNECESSARYFORONEPEOPLETODISSOLVETHEPOLITICAL"
    "BANDSWHICHHAVECONNECTEDTHEMWITHANOTHERANDTOASSUMEAMONGTHEPOWERSOFTHEEARTHTHESEPARATE"
    "ANDEQUALSTATIONTOWHICHTHELAWSOFNATUREANDOFNATURESGODENTITLETHEM";

// key: whitespace-separated "sN_field=value" tokens (the generator's field names)
typedef struct { char tok[32][96]; int n; } Key;
static void key_split(const char *s, Key *k) {
    k->n = 0;
    const char *p = s;
    while (*p && k->n < 32) {
        while (*p == ' ') p++;
        int w = 0;
        while (*p && *p != ' ' && w < 95) k->tok[k->n][w++] = *p++;
        k->tok[k->n][w] = 0;
        if (w) k->n++;
    }
}
static const char *key_get(void *ctx, int layer, const char *field) {
    const Key *k = ctx;
    char pre[64]; snprintf(pre, sizeof pre, "s%d_%s=", layer + 1, field);
    size_t lp = strlen(pre);
    for (int i = 0; i < k->n; i++) if (!strncmp(k->tok[i], pre, lp)) return k->tok[i] + lp;
    return NULL;
}

static void k4enc(const char *scheme, const char *key, const int *pt, int n, char *cs) {
    Key k; key_split(key, &k);
    const K4Scheme *S = &K4L_SCHEMES[k4l_scheme_parse(scheme)];
    K4Layer L[K4L_MAXLAYERS];
    for (int j = 0; j < S->nlayers; j++) k4l_parse_layer(&L[j], S->kinds[j], S->fb_ct[j], S->left[j], key_get, &k, j);
    int ct[MAX_CIPHER_LENGTH];
    k4l_encrypt(L, S->nlayers, pt, n, ct);
    for (int i = 0; i < n; i++) cs[i] = (char) ('A' + ct[i]);
    cs[n] = 0;
}

static double run(const char *scheme, const char *cs, const char *pinkey, const char *alphs, int width,
                  const int *pt, int n, double *secs) {
    ColossusConfig cfg; init_config(&cfg);
    cfg.cipher_type = K4LIKE; cfg.ngram_size = 4;
    strcpy(cfg.ciphertext_file, "in-process-test");
    apply_cipher_defaults(&cfg, false);
    cfg.k4_variant = k4l_scheme_parse(scheme);
    cfg.k4_width = width;
    cfg.n_threads = 4;
    if (alphs) snprintf(cfg.k4_alphs, sizeof cfg.k4_alphs, "%s", alphs);
    char path[64] = "";
    if (pinkey) {
        strcpy(path, "/tmp/k4like_test_keyXXXXXX");
        int fd = mkstemp(path);
        if (fd >= 0) { if (write(fd, pinkey, strlen(pinkey)) < 0) { } close(fd); }
        snprintf(cfg.rm_keyfile, sizeof cfg.rm_keyfile, "%s", path);
    }
    SolveResult res; memset(&res, 0, sizeof res);
    double t0 = wall_time_sec();
    fflush(stdout); int saved = dup(fileno(stdout));
    if (freopen("/dev/null", "w", stdout) == NULL) { }
    seed_rand(11);
    solve_cipher((char *) cs, (char *) "", &cfg, &shared, &res);
    fflush(stdout); dup2(saved, fileno(stdout)); close(saved); clearerr(stdout);
    *secs = wall_time_sec() - t0;
    if (path[0]) unlink(path);
    if (!res.solved || res.decrypted_len != n) return 0;
    int ok = 0; for (int i = 0; i < n; i++) if (res.decrypted[i] == pt[i]) ok++;
    return (double) ok / n;
}

#define THEME "KRYPTOS,BERLINCLOCK,PALIMPSEST,ABSCISSA,EASTNORTHEAST"

int main(void) {
    init_alphabet(NULL);
    g_ngram_logprob = true;
    shared.ngram_data = load_ngrams("ngram_data/english/english_quadgrams.txt", 4, false);
    if (!shared.ngram_data) { printf("cannot load quadgrams\n"); return 1; }
    ColossusConfig rc; init_config(&rc); rc.cipher_type = K4LIKE;
    CHECK(apply_cipher_defaults(&rc, false), "k4like registry");
    int n = 200, pt[256]; char cs[256];
    for (int i = 0; i < n; i++) pt[i] = PLAINTEXT[i] - 'A';
    double secs, f;

    // ---- known key (every field pinned -> one deterministic decrypt)
    static const char *KNOWN[][2] = {
        { "k4l_chain_route_vig", "s1_primer=K s1_alph=PALIMPSEST s1_mode=beau s2_width=7 s2_offset=0 s2_route=cols_down s2_direction=write s3_keyword=SHADING s3_alph=KRYPTOS s3_mode=var" },
        { "k4l_frac_ct_autokey", "s1_alph=ABSCISSA s1_shape=13x2 s1_width=7 s1_shift=2 s2_primer=PASSAGE s2_alph=KRYPTOS s2_mode=vig" },
        { "k4l_columns_vhill", "s1_width=8 s1_offset=0 s1_route=cols_down s1_direction=write s2_width=8 s2_matrix=3,7,2,5 s2_tail=11" },
        { "k4l_colmtf_vig_cols_read", "s1_width=6 s1_keyword=SCULPTOR s2_keyword=ORIGIN s2_alph= s2_mode=beau s3_width=6 s3_offset=0 s3_route=cols_down s3_direction=read" },
        { "k4l_interrupted_key", "s1_keyword=LANGLEY s1_letter=E s1_on=pt s1_alph=KRYPTOS s1_mode=vig" },
    };
    for (size_t t = 0; t < sizeof KNOWN / sizeof KNOWN[0]; t++) {
        k4enc(KNOWN[t][0], KNOWN[t][1], pt, n, cs);
        f = run(KNOWN[t][0], cs, KNOWN[t][1], NULL, 0, pt, n, &secs);
        printf("  known key %-26s: %.1f%%\n", KNOWN[t][0], 100 * f);
        CHECK(f > 0.999, "known key %s %.1f%%", KNOWN[t][0], 100 * f);
    }

    // ---- blind, asserted
    k4enc("k4l_ct_autokey", "s1_primer=SANBORN s1_alph=KRYPTOS s1_mode=beau", pt, n, cs);
    f = run("k4l_ct_autokey", cs, NULL, NULL, 0, pt, n, &secs);
    printf("  blind ct_autokey (free alphabet)          : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "ct_autokey blind %.1f%%", 100 * f);

    k4enc("k4l_ct_autokey_vig", "s1_primer=WEBSTER s1_alph=PALIMPSEST s1_mode=vig s2_keyword=SHADOWS s2_alph=KRYPTOS s2_mode=beau", pt, n, cs);
    f = run("k4l_ct_autokey_vig", cs, NULL, THEME, 0, pt, n, &secs);
    printf("  blind ct_autokey_vig (-k4alphs)           : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "ct_autokey_vig blind %.1f%%", 100 * f);

    k4enc("k4l_pt_autokey_vig", "s1_primer=CLOCKS s1_alph=ABSCISSA s1_mode=var s2_keyword=BERLIN s2_alph= s2_mode=vig", pt, n, cs);
    f = run("k4l_pt_autokey_vig", cs, NULL, THEME, 0, pt, n, &secs);
    printf("  blind pt_autokey_vig (-k4alphs)           : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "pt_autokey_vig blind %.1f%%", 100 * f);

    k4enc("k4l_vig_columns_read", "s1_keyword=PASSAGE s1_alph=KRYPTOS s1_mode=vig s2_width=7 s2_offset=0 s2_route=cols_down s2_direction=read", pt, n, cs);
    f = run("k4l_vig_columns_read", cs, NULL, THEME, 0, pt, n, &secs);
    printf("  blind vig_columns_read (-k4alphs)         : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "vig_columns_read blind %.1f%%", 100 * f);

    // MTF innermost: the two-stage solve (index likelihood + image IoC, then a Patristocrat).
    k4enc("k4l_mtb_row_step_columns", "s1_keyword=LANGLEY s2_width=7 s2_start=0 s2_across=0 s2_down=9 s2_alph=KRYPTOS s2_mode=vig s3_width=7 s3_offset=0 s3_route=cols_down s3_direction=write", pt, n, cs);
    f = run("k4l_mtb_row_step_columns", cs, NULL, THEME, 0, pt, n, &secs);
    printf("  blind mtb_row_step_columns (two-stage)    : %.1f%%  [%.1fs]\n", 100 * f, secs);
    CHECK(f > 0.95, "mtb_row_step_columns blind %.1f%%", 100 * f);

    // ---- characterised: two free keyed alphabets, no candidate list
    k4enc("k4l_ct_autokey_vig", "s1_primer=WEBSTER s1_alph=GARDEN s1_mode=vig s2_keyword=SHADOWS s2_alph=WINDOW s2_mode=beau", pt, n, cs);
    f = run("k4l_ct_autokey_vig", cs, NULL, NULL, 7, pt, n, &secs);
    printf("  blind ct_autokey_vig, 2 free alphabets    : %.1f%%  [%.1fs]  (characterised)\n", 100 * f, secs);

    printf("\n%d checks, %d failures\n", checks, failures);
    if (failures) { printf("TESTS FAILED\n"); return 1; }
    printf("ALL TESTS PASSED\n");
    return 0;
}
