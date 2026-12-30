//
// Pair-merge (two-stream unit) transposition solver -- see pair_merge_solver.h.
//

#include "pair_merge_solver.h"
#include "trans_common.h"
#include <math.h>
#include <stdint.h>
#include <pthread.h>

#define PM_MAXW 32          // partial-word buffer; longer words are counted as non-words
#define PM_WORD_OVERFLOW 255
#define PM_K 4              // hypotheses kept per Viterbi state (distinct partial words)
#define PM_SCREEN 8         // row splits per grid/unit/order passed from the cheap screen to the full model
#define PM_MAX_STATES 64    // cap on Viterbi states (distinct n-gram contexts) per cell
#define PM_MAX_SLOTS (6LL * 1024 * 1024)    // cap on cells * states * K hypotheses (~300 MB)

// ---------------------------------------------------------------- exact merge Viterbi

typedef struct {
    double score;
    int prev;               // slot index of the predecessor hypothesis, -1 at the root
    unsigned char src;      // 1 if the unit into this hypothesis came from stream A
    unsigned char wlen;     // partial-word length, PM_WORD_OVERFLOW once too long
    char word[PM_MAXW];
} PMHyp;

// Apply the word penalty for a completed word (wlen > 0).
static double pm_word_cost(const WordSet *ws, PMHyp *h, double pen) {
    if (!ws || h->wlen == 0) return 0.0;
    if (h->wlen == PM_WORD_OVERFLOW) return -pen;
    h->word[h->wlen] = '\0';
    return word_set_contains(ws, h->word) ? 0.0 : -pen;
}

// Insert `h` into the K-slot hypothesis list of one state. Two hypotheses with the same
// partial word have identical futures (same context too), so only the better is kept.
static void pm_insert(PMHyp *list, int *nh, const PMHyp *h, int K) {
    for (int k = 0; k < *nh; k++) {
        if (list[k].wlen == h->wlen &&
            (h->wlen == PM_WORD_OVERFLOW || memcmp(list[k].word, h->word, h->wlen) == 0)) {
            if (h->score > list[k].score) list[k] = *h;
            return;
        }
    }
    if (*nh < K) { list[(*nh)++] = *h; return; }
    int worst = 0;
    for (int k = 1; k < K; k++) if (list[k].score < list[worst].score) worst = k;
    if (h->score > list[worst].score) list[worst] = *h;
}

// Emit one unit onto hypothesis h. *key packs the n-gram context (the last order-1 table
// symbols, base 27) and a flag for "the last character was punctuation": key = ctx*2+flag.
// Adds the window scores and the word penalty for each word the unit completes.
//
// Punctuation (PM_SYM_PUNCT) scores as a word break (the table has none), and a space
// straight after it is NOT scored again, so a sentence end ". " costs one break, as in the
// table's text. Any other space is scored by the table, so a genuine double space -- almost
// absent from English -- stays expensive (else it becomes a free filler the merge abuses).
static void pm_emit(const SpacesNgramTable *tbl, const WordSet *ws, double pen,
                    long long ctx_mod, const int u[], int unit, PMHyp *h, long long *key) {
    long long ctx = *key >> 1;
    int after_punct = (int) (*key & 1);
    for (int q = 0; q < unit; q++) {
        int sym = u[q];
        if (sym == SPACES_SYM_SPACE && after_punct) { after_punct = 0; continue; }
        int t = sym < SPACES_SYM_SPACE ? sym : SPACES_SYM_SPACE;
        long long idx = ctx * SPACES_SYM_COUNT + t;
        h->score += spaces_window_logp_idx(tbl, idx);
        ctx = (ctx_mod > 1) ? idx % ctx_mod : 0;
        after_punct = (sym == PM_SYM_PUNCT);
        if (sym < SPACES_SYM_SPACE) {
            if (h->wlen != PM_WORD_OVERFLOW) {
                if (h->wlen < PM_MAXW - 1) h->word[h->wlen++] = (char) ('A' + sym);
                else h->wlen = PM_WORD_OVERFLOW;
            }
        } else if (h->wlen) {
            h->score += pm_word_cost(ws, h, pen);
            h->wlen = 0;
        }
    }
    *key = ctx * 2 + after_punct;
}

static long long pm_ctx_setup(int N, long long *ctx_mod) {
    long long ctx0 = 0;
    *ctx_mod = 1;
    for (int k = 0; k < N - 1; k++) {
        *ctx_mod *= SPACES_SYM_COUNT;
        ctx0 = ctx0 * SPACES_SYM_COUNT + SPACES_SYM_SPACE;   // start of text = after a break
    }
    return ctx0 * 2;                                          // packed key, no punctuation flag
}

double pair_merge_score_pattern(const int symA[], int na, const int symB[], int nb, int unit,
                                const SpacesNgramTable *tbl, const WordSet *ws,
                                double word_penalty, const unsigned char pattern[]) {
    int N = spaces_table_order(tbl);
    if (N < 1 || unit < 1) return -INFINITY;
    long long ctx_mod, ctx = pm_ctx_setup(N, &ctx_mod);
    PMHyp h; h.score = 0.0; h.wlen = 0;
    int i = 0, j = 0;
    for (int k = 0; k < na + nb; k++) {
        if (pattern[k] ? i >= na : j >= nb) return -INFINITY;   // overdraws a stream
        const int *u = pattern[k] ? &symA[(i++) * unit] : &symB[(j++) * unit];
        pm_emit(tbl, ws, word_penalty, ctx_mod, u, unit, &h, &ctx);
    }
    return h.score + pm_word_cost(ws, &h, word_penalty);
}

static double pm_viterbi_k(const int symA[], int na, const int symB[], int nb, int unit,
                           const SpacesNgramTable *tbl, const WordSet *ws,
                           double word_penalty, int K, unsigned char pattern_out[]);

double pair_merge_viterbi(const int symA[], int na, const int symB[], int nb, int unit,
                          const SpacesNgramTable *tbl, const WordSet *ws,
                          double word_penalty, unsigned char pattern_out[]) {
    return pm_viterbi_k(symA, na, symB, nb, unit, tbl, ws, word_penalty, PM_K, pattern_out);
}

static double pm_viterbi_k(const int symA[], int na, const int symB[], int nb, int unit,
                           const SpacesNgramTable *tbl, const WordSet *ws,
                           double word_penalty, int K, unsigned char pattern_out[]) {
    int N = spaces_table_order(tbl);
    if (N < 1 || unit < 1) return -INFINITY;

    // States per cell. A context is the last N-1 emitted symbols; every unit emits at
    // least one symbol except one that continues a word break (its spaces are not
    // re-scored), so in practice a context spans at most N-1 units and is fixed by their
    // sources: 2^(N-1) states (32 for sixgrams), capped at PM_MAX_STATES. If a cell ever
    // overflows (long runs of blank units), the worst state is evicted, not the newcomer.
    // (One more doubling for the punctuation flag in the state key.)
    int S = 1;
    for (int k = 0; k < N && S < PM_MAX_STATES; k++) S <<= 1;
    long long n_cells = (long long) (na + 1) * (nb + 1);
    if (n_cells * S * K > PM_MAX_SLOTS) return -INFINITY;

    long long ctx_mod, ctx0 = pm_ctx_setup(N, &ctx_mod);

    long long *sctx = malloc((size_t) (n_cells * S) * sizeof *sctx);
    int *snh = calloc((size_t) (n_cells * S), sizeof *snh);
    int *cns = calloc((size_t) n_cells, sizeof *cns);
    PMHyp *pool = malloc((size_t) (n_cells * S * K) * sizeof *pool);
    if (!sctx || !snh || !cns || !pool) {
        free(sctx); free(snh); free(cns); free(pool);
        return -INFINITY;
    }

    cns[0] = 1; sctx[0] = ctx0; snh[0] = 1;
    pool[0].score = 0.0; pool[0].prev = -1; pool[0].src = 0; pool[0].wlen = 0;

    for (int i = 0; i <= na; i++) {
        for (int j = 0; j <= nb; j++) {
            long long c = (long long) i * (nb + 1) + j;
            for (int s = 0; s < cns[c]; s++) {
                long long st = c * S + s;
                for (int h = 0; h < snh[st]; h++) {
                    int slot = (int) (st * K + h);
                    for (int from_a = 1; from_a >= 0; from_a--) {
                        if (from_a ? i >= na : j >= nb) continue;
                        const int *u = from_a ? &symA[i * unit] : &symB[j * unit];
                        PMHyp nh = pool[slot];
                        nh.prev = slot; nh.src = (unsigned char) from_a;
                        long long ctx = sctx[st];
                        pm_emit(tbl, ws, word_penalty, ctx_mod, u, unit, &nh, &ctx);
                        long long t = from_a ? c + (nb + 1) : c + 1;
                        int ts = -1;
                        for (int k = 0; k < cns[t]; k++) if (sctx[t * S + k] == ctx) { ts = k; break; }
                        if (ts < 0) {
                            if (cns[t] < S) {
                                ts = cns[t]++;
                            } else {
                                // Overflow: replace the state whose best hypothesis is worst,
                                // if the newcomer beats it. (The target cell has not been
                                // expanded yet, so nothing points into the evicted state.)
                                double worst = INFINITY;
                                for (int k = 0; k < S; k++) {
                                    double b = -INFINITY;
                                    const PMHyp *L = &pool[(t * S + k) * K];
                                    for (int q = 0; q < snh[t * S + k]; q++) if (L[q].score > b) b = L[q].score;
                                    if (b < worst) { worst = b; ts = k; }
                                }
                                if (nh.score <= worst) continue;
                            }
                            sctx[t * S + ts] = ctx; snh[t * S + ts] = 0;
                        }
                        pm_insert(&pool[(t * S + ts) * K], &snh[t * S + ts], &nh, K);
                    }
                }
            }
        }
    }

    // Close the final word and take the best complete merge.
    long long fc = n_cells - 1;
    double best = -INFINITY; int best_slot = -1;
    for (int s = 0; s < cns[fc]; s++) {
        long long st = fc * S + s;
        for (int h = 0; h < snh[st]; h++) {
            PMHyp hh = pool[st * K + h];
            double sc = hh.score + pm_word_cost(ws, &hh, word_penalty);
            if (sc > best) { best = sc; best_slot = (int) (st * K + h); }
        }
    }
    if (best_slot >= 0) {
        int k = na + nb;
        for (int slot = best_slot; slot >= 0 && pool[slot].prev >= 0; slot = pool[slot].prev)
            pattern_out[--k] = pool[slot].src;
    }
    free(sctx); free(snh); free(cns); free(pool);
    return best;
}

// ---------------------------------------------------------------- solver driver


// Read the cipher file keeping its line layout. Whitespace-only lines are dropped.
// Returns the concatenated text length; *width is the common line length when there are
// at least two lines and they are all equally long (a laid-out grid), else 0.
static int pm_read_grid(const char *path, char *out, int cap, int *width) {
    FILE *fp = fopen(path, "r");
    *width = 0;
    if (!fp) return -1;
    char line[MAX_CIPHER_LENGTH + 2];
    int n = 0, n_lines = 0, common = -1;
    while (fgets(line, sizeof line, fp)) {
        int L = (int) strcspn(line, "\r\n");
        line[L] = '\0';
        int blank = 1;
        for (int k = 0; k < L; k++) if (!isspace((unsigned char) line[k])) blank = 0;
        if (blank) continue;
        if (n + L >= cap) { L = cap - 1 - n; if (L <= 0) break; }
        memcpy(out + n, line, (size_t) L);
        n += L; n_lines++;
        if (common == -1) common = L; else if (common != L) common = -2;
    }
    fclose(fp);
    out[n] = '\0';
    if (n_lines >= 2 && common > 0) *width = common;
    return n;
}

int pair_merge_sym(char ch) {
    if (ch == ' ') return SPACES_SYM_SPACE;
    unsigned char u = (unsigned char) toupper((unsigned char) ch);
    return (u >= 'A' && u <= 'Z') ? u - 'A' : PM_SYM_PUNCT;
}

// Symbol streams A and B for one configuration (mask bit r = grid row r is in A).
static void pm_build_streams(const char *grid, int W, int u, int R, int order, int mask,
                             int symA[], int *na, int symB[], int *nb, int pos_a[], int pos_b[]) {
    int rows_a[PM_MAX_ROWS], rows_b[PM_MAX_ROWS], n_a = 0, n_b = 0;
    for (int r = 0; r < R; r++) { if (mask >> r & 1) rows_a[n_a++] = r; else rows_b[n_b++] = r; }
    *na = pair_merge_stream(W, u, rows_a, n_a, order, pos_a);
    *nb = pair_merge_stream(W, u, rows_b, n_b, order, pos_b);
    for (int k = 0; k < *na; k++) for (int q = 0; q < u; q++) symA[k * u + q] = pair_merge_sym(grid[pos_a[k] + q]);
    for (int k = 0; k < *nb; k++) for (int q = 0; q < u; q++) symB[k * u + q] = pair_merge_sym(grid[pos_b[k] + q]);
}

// log10 C(n, k): the description length of a merge pattern of k A-units among n units.
static double pm_log10_binom(int n, int k) {
    return (lgamma(n + 1.0) - lgamma(k + 1.0) - lgamma(n - k + 1.0)) / log(10.0);
}

// Phase-1 screen of every row split of one grid/unit/order, optionally threaded. Each
// worker claims masks from a shared counter and has its own stream buffers; the cheap
// model (K = 1, no dictionary) needs no shared mutable state. scores[mask] receives the
// MDL-adjusted screen score (-INFINITY if too large); even masks are not used.
typedef struct {
    const char *grid; int W, u, R, order;
    const SpacesNgramTable *tbl;
    int next;                 // next odd mask to claim (atomic)
    double *scores;
} PMScreenJob;

static void *pm_screen_worker(void *arg) {
    PMScreenJob *J = arg;
    int *symA = malloc(MAX_CIPHER_LENGTH * sizeof *symA), *symB = malloc(MAX_CIPHER_LENGTH * sizeof *symB);
    int *pos_a = malloc(MAX_CIPHER_LENGTH * sizeof *pos_a), *pos_b = malloc(MAX_CIPHER_LENGTH * sizeof *pos_b);
    unsigned char *pat = malloc(MAX_CIPHER_LENGTH);
    for (;;) {
        int mask = __atomic_fetch_add(&J->next, 2, __ATOMIC_RELAXED);
        if (mask >= (1 << J->R) - 1) break;
        int na, nb;
        pm_build_streams(J->grid, J->W, J->u, J->R, J->order, mask, symA, &na, symB, &nb, pos_a, pos_b);
        double sc = pm_viterbi_k(symA, na, symB, nb, J->u, J->tbl, NULL, 0.0, 1, pat);
        J->scores[mask] = (sc == -INFINITY) ? sc : sc - pm_log10_binom(na + nb, na);
    }
    free(symA); free(symB); free(pos_a); free(pos_b); free(pat);
    return NULL;
}

static void pm_screen_all(PMScreenJob *J, int n_threads) {
    int n_masks = 1 << (J->R - 1);
    if (n_threads > n_masks) n_threads = n_masks;
    if (n_threads <= 1) { pm_screen_worker(J); return; }
    pthread_t tids[256];
    if (n_threads > 256) n_threads = 256;
    for (int t = 0; t < n_threads; t++) pthread_create(&tids[t], NULL, pm_screen_worker, J);
    for (int t = 0; t < n_threads; t++) pthread_join(tids[t], NULL);
}

double pair_merge_search(const char *grid, int len, int wmin, int wmax,
                         const int units[], int n_units, const int orders[], int n_orders,
                         const SpacesNgramTable *tbl, const WordSet *ws, double pen,
                         int n_threads, PMResult *best, bool verbose) {
    static double scr[1 << PM_MAX_ROWS];
    static unsigned char pattern[MAX_CIPHER_LENGTH];
    static int symA[MAX_CIPHER_LENGTH], symB[MAX_CIPHER_LENGTH];
    static int pos_a[MAX_CIPHER_LENGTH], pos_b[MAX_CIPHER_LENGTH];
    best->score = -INFINITY;
    best->n_tried = best->n_skipped = 0;

    for (int W = wmin; W <= wmax; W++) {
        if (W < 1 || len % W) continue;
        int R = len / W;
        if (R < 2 || R > PM_MAX_ROWS) continue;
        for (int ui = 0; ui < n_units; ui++) {
            int u = units[ui];
            if (u < 1 || W % u) continue;
            for (int oi = 0; oi < n_orders; oi++) {
                int order = orders[oi];
                double cfg_best = -INFINITY; int cfg_mask = 0;
                // Phase 1 (screen): every two-way row split (row 0 always in stream A --
                // swapping A and B gives the same merges) by the cheap model, one
                // hypothesis per state and no dictionary. Keep the PM_SCREEN best.
                int top_mask[PM_SCREEN]; double top_s[PM_SCREEN]; int n_top = 0;
                PMScreenJob job = { grid, W, u, R, order, tbl, 1, scr };
                pm_screen_all(&job, n_threads);
                for (int mask = 1; mask < (1 << R) - 1; mask += 2) {
                    double sc = scr[mask];
                    if (sc == -INFINITY) { best->n_skipped++; continue; }
                    int at;
                    if (n_top < PM_SCREEN) at = n_top++;
                    else if (sc > top_s[PM_SCREEN - 1]) at = PM_SCREEN - 1;
                    else continue;
                    while (at > 0 && top_s[at - 1] < sc) { top_s[at] = top_s[at - 1]; top_mask[at] = top_mask[at - 1]; at--; }
                    top_s[at] = sc; top_mask[at] = mask;
                }
                // Phase 2: the full model (K hypotheses per state + dictionary penalty) on
                // the survivors.
                for (int t = 0; t < n_top; t++) {
                    int mask = top_mask[t], na, nb;
                    pm_build_streams(grid, W, u, R, order, mask, symA, &na, symB, &nb, pos_a, pos_b);
                    double sc = pair_merge_viterbi(symA, na, symB, nb, u, tbl, ws, pen, pattern);
                    if (sc == -INFINITY) { best->n_skipped++; continue; }
                    sc -= pm_log10_binom(na + nb, na);
                    best->n_tried++;
                    if (sc > cfg_best) { cfg_best = sc; cfg_mask = mask; }
                    if (sc > best->score) {
                        best->score = sc; best->width = W; best->unit = u; best->order = order;
                        best->mask = mask;
                        memcpy(best->pattern, pattern, (size_t) (na + nb));
                    }
                }
                if (verbose && cfg_best > -INFINITY)
                    printf("  grid %2d x %-3d unit %d %s order: best %.2f (A rows mask 0x%x)\n",
                           R, W, u, order == PM_ORDER_COL ? "column" : "row", cfg_best, cfg_mask);
            }
        }
    }
    return best->score;
}

void solve_pair_merge(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs) {

    (void) ciphertext_str; (void) cribtext_str; (void) cipher_indices; (void) cipher_len;
    (void) crib_indices; (void) crib_positions;

    if (n_cribs > 0) printf("\nNote: pairmerge ignores cribs.\n");

    // The grid layout matters, so read the cipher file directly (main keeps one line).
    static char grid[MAX_CIPHER_LENGTH];
    int fixed_width = 0;
    int len = pm_read_grid(cfg->ciphertext_file, grid, MAX_CIPHER_LENGTH, &fixed_width);
    if (len < 4) { printf("\n\nERROR: pairmerge could not read a ciphertext grid.\n\n"); return; }

    // Space-inclusive n-gram table: the -spaces table if loaded, else -spacesngramfile,
    // else the bundled sixgram table.
    SpacesNgramTable *tbl = g_spaces_table, *own_tbl = NULL;
    if (!tbl) {
        char path[MAX_FILENAME_LEN];
        int order = cfg->spaces_ngram_size > 0 ? cfg->spaces_ngram_size : 6;
        if (cfg->spaces_ngram_file[0]) snprintf(path, sizeof path, "%s", cfg->spaces_ngram_file);
        else {
            snprintf(path, sizeof path, "ngram_data/english/english_spaces_sixgrams.ngbin");
            order = 6;
            resolve_data_path(path, sizeof path);
        }
        own_tbl = tbl = load_spaces_ngrams(path, order, cfg->verbose);
        if (!tbl) {
            printf("\n\nERROR: pairmerge needs a space-inclusive n-gram table "
                   "(-spacesngramfile <file> -spacesngramsize <n>); could not load '%s'.\n\n", path);
            return;
        }
    }

    // Dictionary for the non-word penalty: -dictionary if given, else the bundled list.
    WordSet *ws = NULL;
    char **own_dict = NULL; int own_n = 0, own_max = 0;
    double pen = cfg->word_penalty;
    if (pen > 0.0) {
        if (cfg->dictionary_present && shared->dict) {
            ws = word_set_build(shared->dict, shared->n_dict_words);
        } else {
            char dpath[MAX_FILENAME_LEN];
            snprintf(dpath, sizeof dpath, "OxfordEnglishWords.txt");
            resolve_data_path(dpath, sizeof dpath);
            if (file_exists(dpath)) {
                load_dictionary(dpath, &own_dict, &own_n, &own_max, false);
                if (own_dict) ws = word_set_build(own_dict, own_n);
            }
        }
        if (!ws) printf("\nNote: no dictionary found; pairmerge runs without the word penalty "
                        "(pass -dictionary <file>).\n");
    }

    int units[3], n_units = 0;
    if (cfg->unit_size > 0) units[n_units++] = cfg->unit_size;
    else for (int u = 1; u <= 3; u++) units[n_units++] = u;
    int orders[2], n_orders = 0;
    if (cfg->stream_order == PM_ORDER_BOTH) { orders[n_orders++] = PM_ORDER_COL; orders[n_orders++] = PM_ORDER_ROW; }
    else orders[n_orders++] = cfg->stream_order;

    printf("\npairmerge: %d cells, %s; units %s; reading order %s; %d-gram spaces table%s\n",
           len, fixed_width ? "grid width from the file layout" : "sweeping grid widths",
           cfg->unit_size > 0 ? "fixed" : "1..3",
           n_orders == 2 ? "column and row" : (orders[0] == PM_ORDER_COL ? "column" : "row"),
           spaces_table_order(tbl), ws ? ", dictionary word penalty" : "");

    static PMResult best;
    int wmin = fixed_width ? fixed_width : cfg->min_cols;
    int wmax = fixed_width ? fixed_width : cfg->max_cols;
    pair_merge_search(grid, len, wmin, wmax, units, n_units, orders, n_orders,
                      tbl, ws, pen, cfg->n_threads, &best, cfg->verbose);
    long long n_tried = best.n_tried, n_skipped = best.n_skipped;

    if (best.score == -INFINITY) {
        printf("\n\nERROR: pairmerge found no usable grid (%lld configuration(s) skipped as too "
               "large). Check -mincols/-maxcols and -unitsize.\n\n", n_skipped);
        goto done;
    }

    // Rebuild the winning plaintext and report it like the other transposition solvers.
    {
        int W = best.width, u = best.unit, R = len / W;
        int rows_a[PM_MAX_ROWS] = {0}, n_a = 0;
        for (int r = 0; r < R; r++) if (best.mask >> r & 1) rows_a[n_a++] = r;
        static char pt[MAX_CIPHER_LENGTH];
        pair_merge_decrypt(grid, len, W, u, rows_a, n_a, best.order, best.pattern, pt);

        static int ct_idx[MAX_CIPHER_LENGTH], pt_idx[MAX_CIPHER_LENGTH];
        decode_cipher(grid, cfg, ct_idx, NULL);
        decode_cipher(pt, cfg, pt_idx, NULL);

        char rows_str[64]; int off = 0;
        for (int k = 0; k < n_a && off < (int) sizeof rows_str - 4; k++)
            off += snprintf(rows_str + off, sizeof rows_str - off, "%s%d", k ? "," : "", rows_a[k] + 1);
        printf("\npairmerge: %lld configuration(s) scored; best grid %d x %d, unit %d, %s order, "
               "stream A = row(s) %s\n", n_tried, R, W, u,
               best.order == PM_ORDER_COL ? "column" : "row", rows_str);
        printf("merge (A/B per plaintext unit): ");
        for (int k = 0; k < len / u; k++) putchar(best.pattern[k] ? 'A' : 'B');
        printf("\n");

        char params[160];
        snprintf(params, sizeof params, "grid=%dx%d unit=%d order=%s A=rows{%s}",
                 R, W, u, best.order == PM_ORDER_COL ? "col" : "row", rows_str);
        static char cribM[MAX_CIPHER_LENGTH];
        for (int i = 0; i < len; i++) cribM[i] = '_';
        cribM[len] = '\0';
        report_transposition(cfg, shared, ct_idx, len, pt_idx, best.score, cribM, 0, params);
    }

done:
    if (ws) word_set_free(ws);
    if (own_dict) free_dictionary(own_dict, own_n);
    if (own_tbl) free_spaces_ngrams(own_tbl);
}
