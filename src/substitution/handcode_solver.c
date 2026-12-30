#include "handcode_solver.h"
#include "handcode.h"
#include "engine.h"
#include "scoring.h"

// =====================================================================
//  Hand systems (TYPE handcode, -hcvariant)
// =====================================================================
//
// The cipher generator's collection hand systems that are not already a colossus type. The
// ciphertext is read from the -cipher FILE itself: Alberti is CASE-significant (capitals are the
// disk settings), Two-Line Pair uses the file's two lines, dummy groups its group spacing.
//
//  alberti      p = inner.indexOf(c) + cap - index. Folding the index into the inner ring leaves ONE
//               free 26-permutation sig with p = sig[c] + cap -- an Aristocrat over KNOWN per-letter
//               shifts (the capitals). Anneal sig by n-gram (swap moves); the report recovers the
//               keyed inner ring + index letter as the rotation of sig that looks most like a keyword
//               + ascending tail.
//  twolinepair  KEYLESS: exact decode (two lines, or one line with the two interleaved).
//  dummygroups  exhaustive: remove every set of up to -dummymax (default 3) groups, rank by mean
//               n-gram minus a per-group parsimony penalty; -dummypositions 3,8 pins (a plain decode).
//               LIMITATION: the generator's filler is English-FREQUENCY letters (TROBA, OSRAO), so
//               short texts (~60 letters) are not identifiable; ~160 letters are.
//  bookcipher   known book only (-bookfile): an unknown book is a homophonic substitution over
//               word numbers -- run -type homophonic -delimiter ',' on the numbers instead.

// Parsimony per removed group: removing a REAL group that scores poorly also lifts the mean
// n-gram (+~0.02 @160 letters), a filler group lifts it ~+0.2-0.3 -- 0.05 separates them.
#define HC_DUMMY_PENALTY 0.05

const char *const HC_VARIANT_NAMES[HC_N_VARIANTS] = { "alberti", "twolinepair", "dummygroups", "bookcipher" };

int hc_variant_parse(const char *s) {
    for (int v = 0; v < HC_N_VARIANTS; v++) if (!strcmp(s, HC_VARIANT_NAMES[v])) return v;
    if (!strcmp(s, "two_line_pair") || !strcmp(s, "twoline")) return HC_TWOLINE;
    if (!strcmp(s, "dummy_groups") || !strcmp(s, "dummy")) return HC_DUMMY;
    if (!strcmp(s, "book") || !strcmp(s, "book_cipher")) return HC_BOOK;
    return -1;
}

static char *read_file(const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) return NULL;
    static char buf[4 * MAX_CIPHER_LENGTH + 16];
    size_t n = fread(buf, 1, sizeof buf - 1, fp);
    fclose(fp);
    buf[n] = 0;
    return buf;
}

static void emit(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *ct, int nct,
                 const int *pt, int n, double score, const char *keystr, SolveResult *result) {
    static char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = pt[i] >= 0 ? index_to_char(pt[i]) : '?';
    pts[n] = 0;
    int n_words = 0;
    if (cfg->dictionary_present && shared->dict != NULL)
        n_words = find_dictionary_words(pts, shared->dict, shared->n_dict_words, shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | %s\n", score, n_words, keystr);
    print_text((int *) ct, nct);
    printf("\n%s\n", pts);
    print_solution_check((int *) pt, n);
    printf("%s\n", cribtext ? cribtext : "");
    if (result) {
        result->solved = true; result->cipher_type = cfg->cipher_type; result->score = score;
        result->n_words = n_words;
        vec_copy((int *) pt, result->decrypted, n);
        result->decrypted_len = n;
    }
    if (cfg->dictionary_present) printf(">>> %.2f, %d, %d, %s, ", score, n_words, cfg->cipher_type, keystr);
    else printf(">>> %.2f, %d, %s, ", score, cfg->cipher_type, keystr);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text((int *) ct, nct);
    printf(", %s\n", pts);
}

// ---------------------------------------------------------------- Alberti model
typedef struct { int n; int c[MAX_CIPHER_LENGTH], cap[MAX_CIPHER_LENGTH]; } AlbScratch;

static int alb_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    (void) ctx;
    if (cap < 1) return 0;
    memset(&out[0], 0, sizeof out[0]);
    return 1;
}
static int alb_key_len(const SolverCtx *ctx, const SolverConfig *cc) { (void) ctx; (void) cc; return 1; }
static void alb_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    (void) ctx; (void) cc;
    for (int i = 0; i < 26; i++) st->ct_keyword[i] = i;
    for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), t = st->ct_keyword[i]; st->ct_keyword[i] = st->ct_keyword[j]; st->ct_keyword[j] = t; }
    st->key_len = 0;
}
static void alb_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) ctx; (void) cc; (void) fp;
    int i = rand_int(0, 26), j;
    do { j = rand_int(0, 26); } while (j == i);
    int t = st->ct_keyword[i]; st->ct_keyword[i] = st->ct_keyword[j]; st->ct_keyword[j] = t;
}
static void alb_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    memcpy(dst->ct_keyword, src->ct_keyword, sizeof src->ct_keyword);
    dst->key_len = 0;
}
static void alb_decrypt(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, int *out, double *adj) {
    (void) cc;
    const AlbScratch *a = (const AlbScratch *) ctx->model_scratch;
    alberti_decrypt_sig(a->c, a->cap, a->n, st->ct_keyword, out);
    *adj = 0;
}
static void alb_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st, double score, int *decrypted) {
    (void) cc;
    const AlbScratch *a = (const AlbScratch *) ctx->model_scratch;
    int inner[26], ix = alberti_inner_from_sig(st->ct_keyword, inner);
    char ring[27], key[128];
    for (int i = 0; i < 26; i++) ring[i] = (char) ('a' + inner[i]);
    ring[26] = 0;
    snprintf(key, sizeof key, "variant=alberti inner=%s index=%c", ring, ring[ix]);
    emit(ctx->cfg, ctx->shared, ctx->cribtext, a->c, a->n, decrypted, a->n, score, key, ctx->result);
}
static const CipherModel ALBERTI_MODEL = {
    .name = "alberti", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = alb_enumerate, .key_len = alb_key_len,
    .seed = alb_seed, .perturb = alb_perturb, .copy_state = alb_copy,
    .decrypt = alb_decrypt, .report = alb_report,
};

// ---------------------------------------------------------------- entry point
void solve_handcode(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str; (void) cipher_indices; (void) cipher_len;
    if (cfg->hc_variant < 0) {
        printf("\n\nERROR: -type handcode needs -hcvariant alberti|twolinepair|dummygroups|bookcipher.\n\n");
        return;
    }
    char *raw = read_file(cfg->ciphertext_file);
    if (!raw) { printf("\n\nERROR: handcode reads the -cipher file directly (cannot open %s).\n\n", cfg->ciphertext_file); return; }
    // The generator-format test files may carry trailing metadata: keep only the cipher's lines.
    static int pt[MAX_CIPHER_LENGTH];

    if (cfg->hc_variant == HC_ALBERTI) {
        static AlbScratch a;
        char *nl = strchr(raw, '\n'); if (nl) *nl = 0;
        a.n = alberti_parse(raw, a.c, a.cap, MAX_CIPHER_LENGTH);
        if (a.n < 10) { printf("\n\nERROR: alberti needs mixed-case ciphertext (capitals = settings, small = text).\n\n"); return; }
        printf("alberti: %d cipher letters; one free 26-permutation over the known per-letter shifts\n", a.n);
        SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str, a.c, a.n, crib_indices, crib_positions, n_cribs);
        ctx.model_scratch = &a;
        ctx.result = result;
        run_solver(&ALBERTI_MODEL, &ctx);
        return;
    }
    if (cfg->hc_variant == HC_TWOLINE) {
        static int A[MAX_CIPHER_LENGTH], B[MAX_CIPHER_LENGTH], both[2 * MAX_CIPHER_LENGTH];
        int na = 0, nb = 0, line = 0, nboth = 0;
        for (char *p = raw; *p; p++) {
            if (*p == '\n') { if (na > 0 || nb > 0) line++; if (line >= 2) break; continue; }
            if (!isalpha((unsigned char) *p)) continue;
            int v = toupper((unsigned char) *p) - 'A';
            both[nboth++] = v;
            if (line == 0) A[na++] = v; else B[nb++] = v;
        }
        if (nb == 0) {                                   // one line: sources and instructions interleaved
            na = nb = 0;
            for (int i = 0; i + 1 < nboth; i += 2) { A[na++] = both[i]; B[nb++] = both[i + 1]; }
        }
        int n = na < nb ? na : nb;
        twoline_decode(A, B, n, pt);
        double sc = n >= cfg->ngram_size ? ngram_score(pt, n, shared->ngram_data, cfg->ngram_size) : 0;
        emit(cfg, shared, cribtext_str, A, n, pt, n, sc, "variant=twolinepair (keyless)", result);
        return;
    }
    if (cfg->hc_variant == HC_DUMMY) {
        static int let[MAX_CIPHER_LENGTH], gs[MAX_CIPHER_LENGTH], gl[MAX_CIPHER_LENGTH], out[MAX_CIPHER_LENGTH];
        char *nl = strchr(raw, '\n'); if (nl) *nl = 0;
        int ng = 0, n = 0;
        for (char *p = raw; *p; ) {
            while (*p && !isalpha((unsigned char) *p)) p++;
            if (!*p) break;
            gs[ng] = n; gl[ng] = 0;
            while (*p && isalpha((unsigned char) *p)) { let[n++] = toupper((unsigned char) *p++) - 'A'; gl[ng]++; }
            ng++;
        }
        int best_pos[8] = {0}, best_np = 0, np_max = cfg->hc_dummymax > 0 ? cfg->hc_dummymax : 3;
        if (np_max > 3) np_max = 3;
        double best = -1e300;
        if (cfg->hc_dummypos[0]) {
            for (char *tok = strtok(cfg->hc_dummypos, ","); tok && best_np < 8; tok = strtok(NULL, ",")) best_pos[best_np++] = atoi(tok);
            int m = dummy_strip(let, gs, gl, ng, best_pos, best_np, out);
            best = ngram_score(out, m, shared->ngram_data, cfg->ngram_size);
        } else {
            // every set of 1..np_max groups (mean n-gram is length-fair)
            int pos[3];
            long tried = 0;
            for (int k = 1; k <= np_max; k++) {
                int idx[3] = { 0, 1, 2 };
                if (k > ng) break;
                for (;;) {
                    for (int q = 0; q < k; q++) pos[q] = idx[q] + 1;
                    int m = dummy_strip(let, gs, gl, ng, pos, k, out);
                    double sc = ngram_score(out, m, shared->ngram_data, cfg->ngram_size) - HC_DUMMY_PENALTY * k;
                    tried++;
                    if (sc > best) { best = sc; best_np = k; for (int q = 0; q < k; q++) best_pos[q] = pos[q]; }
                    int q = k - 1;
                    while (q >= 0 && idx[q] == ng - k + q) q--;
                    if (q < 0) break;
                    idx[q]++;
                    for (int r = q + 1; r < k; r++) idx[r] = idx[r - 1] + 1;
                }
            }
            printf("dummygroups: %d groups, %ld removal sets (up to %d dummies) ranked by mean n-gram\n", ng, tried, np_max);
        }
        int m = dummy_strip(let, gs, gl, ng, best_pos, best_np, out);
        char key[128]; int o = snprintf(key, sizeof key, "variant=dummygroups dummies=");
        for (int q = 0; q < best_np && o < (int) sizeof key; q++) o += snprintf(key + o, sizeof key - (size_t) o, q ? "/%d" : "%d", best_pos[q]);
        emit(cfg, shared, cribtext_str, let, n, out, m, best, key, result);
        return;
    }
    if (cfg->hc_variant == HC_BOOK) {
        if (!cfg->hc_bookfile[0]) {
            printf("\n\nERROR: bookcipher needs -bookfile <key text>. An unknown book is a homophonic substitution over\n"
                   "the word numbers: run -type homophonic -delimiter ',' on the numbers instead.\n\n");
            return;
        }
        FILE *fp = fopen(cfg->hc_bookfile, "r");
        if (!fp) { printf("\n\nERROR: cannot open -bookfile %s\n\n", cfg->hc_bookfile); return; }
        static char store[1 << 22];
        static char *words[1 << 18];
        int nw = 0; size_t used = 0; char tok[512];
        while (fscanf(fp, "%511s", tok) == 1 && nw < (1 << 18)) {
            int w = 0; char clean[512];
            for (char *p = tok; *p; p++) if (isalpha((unsigned char) *p)) clean[w++] = (char) toupper((unsigned char) *p);
            if (w == 0 || used + (size_t) w + 1 > sizeof store) continue;
            clean[w] = 0;
            memcpy(store + used, clean, (size_t) w + 1);
            words[nw++] = store + used;
            used += (size_t) w + 1;
        }
        fclose(fp);
        char *nl = strchr(raw, '\n'); if (nl) *nl = 0;
        int n = book_decode(raw, words, nw, pt, MAX_CIPHER_LENGTH);
        int bad = 0; for (int i = 0; i < n; i++) if (pt[i] < 0) bad++;
        printf("bookcipher: %d words in the book, %d tokens, %d unresolved\n", nw, n, bad);
        static int clean[MAX_CIPHER_LENGTH]; int m = 0;
        for (int i = 0; i < n; i++) if (pt[i] >= 0) clean[m++] = pt[i];
        double sc = m >= cfg->ngram_size ? ngram_score(clean, m, shared->ngram_data, cfg->ngram_size) : 0;
        emit(cfg, shared, cribtext_str, pt, n, pt, n, sc, "variant=bookcipher (known book)", result);
        return;
    }
}
