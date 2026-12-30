#include "posoffset_solver.h"
#include "posoffset.h"
#include "keyed_alpha.h"
#include "engine.h"
#include "scoring.h"

// =====================================================================
//  Position-offset polyalphabetic solver (TYPE posoffset)
// =====================================================================
//
// The 14 "Position Offset" schemes of David Oranchak's cipher generator (posoffset.h): a periodic
// Vigenere / Beaufort / Porta / Autokey / Quagmire I-IV whose every letter is also shifted by a
// position-only offset O(n) = sum coef*(n mod m), added at the ciphertext, plaintext or key.
//
// One engine config per (scheme, period P, offset candidate): cc->period = P, cc->aux[0] =
// scheme index (POFF_SCHEMES), cc->aux[1] = offset candidate index. The state carries the
// plaintext alphabet (pt_keyword lane), the ciphertext alphabet (ct_keyword lane) and the P
// per-column shifts (cycleword lane); aux[0] = P, aux[1]/aux[2] = the two keyword lengths, which
// the variable-length keyed-alphabet move (keyed_alpha.c) grows and shrinks, so keyword lengths
// are NOT an outer sweep.
//
// KEY IDEA -- the -optimalcycle derivation generalises to a per-position offset. For a fixed
// offset and fixed alphabets, each column j's plaintext is a function of (c_i, s_j, O_i) only,
// so its best shift is the argmax over s of sum_i monogram[dec(c_i, s, O_i)] -- exact for every
// scheme, Porta (key letter moved per position) and the offset placements included. For Autokey
// each primer letter determines one plaintext chain (p_i = c_i - O_i - p_{i-P}), so the same
// per-column argmax applies to the chains. A keyed scheme therefore anneals only its alphabets
// (the shifts re-derived after every alphabet move, like POLYALPHA_MODEL's optimal cycleword)
// and a straight scheme anneals the shifts from that warm start.
//
// UNKNOWN OFFSET. When -posoffset is absent the offset is a search dimension: term sets of up
// to -posmaxterms (default 2) moduli in 2..-posmaxmod (default 20) with coefficients +-1, origin
// 0/1 (-posorigin pins it), or the moduli pinned with -posmoduli "5,12" (signs/origins swept).
// For the schemes where removing the offset from the ciphertext leaves the plain periodic base
// (Vigenere, Beaufort and every Quagmire with the offset on the ciphertext letter) the offset is
// a DECOUPLED unknown: the columnar index of coincidence of (c - O) at the true period is the
// IoC of English only for the true O, independently of the (unknown) key -- so every (candidate,
// P) pair is ranked by that IoC z-score and only the top -postopk (default 48) go to the engine.
// For the other placements (Porta's key letter, Autokey, Quagmire pt/key) no such statistic
// exists (columns are monoalphabetic only at lcm(P, moduli), usually longer than the message), so
// the candidate set is enumerated whole: those schemes need -posoffset or -posmoduli unless
// -posexhaustive is given (a documented limitation; see the solver test).

#define POFF_DEFAULT_MAXP     12
#define POFF_DEFAULT_TOPK     48
#define POFF_MAX_CANDS        4096
#define POFF_P_ALPHA_MOVE     0.75   // keyed scheme: P(move an alphabet) vs P(move one shift)

typedef struct {
    int n;
    int nschemes, schemes[POFF_N_SCHEMES];
    int minP, maxP;
    int ncand;
    PosOffset cand[POFF_MAX_CANDS];
    bool known;                       // -posoffset given (one candidate, no ranking)
    bool exhaustive;                  // -posexhaustive: enumerate non-decoupled schemes too
    int topk;
    int kmin, kmax;                   // keyword-length bounds for the keyed alphabets
    bool pin_ap, pin_ac;
    int user_ap[26], user_ac[26], user_kap, user_kac;
    // Ranked (candidate, P) pairs for the decoupled schemes.
    int nranked;
    int ranked_cand[POFF_MAX_CANDS], ranked_P[POFF_MAX_CANDS];
    unsigned gen;                     // solve generation (offset-cache key), never 0
} PoffScratch;

// The per-thread offset cache: O[] for one candidate (configs run sequentially per worker).
// Keyed by (solve generation, candidate): the scratch is static, so a pointer key would let a
// second solve in the same process (the in-process tests) reuse the previous solve's offsets.
static _Thread_local int t_O[MAX_CIPHER_LENGTH];
static _Thread_local int t_O_cand = -1;
static _Thread_local unsigned t_O_gen = 0;

static const int *poff_O(const PoffScratch *a, int cand) {
    if (t_O_cand != cand || t_O_gen != a->gen) {
        posoff_offsets(&a->cand[cand], a->n, t_O);
        t_O_cand = cand; t_O_gen = a->gen;
    }
    return t_O;
}

static bool scheme_keyed(int base) { return base >= POFF_BASE_Q1; }
static bool scheme_decoupled(int base, int place) {
    return (base == POFF_BASE_VIG || base == POFF_BASE_BEAU ||
            (base >= POFF_BASE_Q1 && place == POFF_PLACE_CT));
}

// ---------------------------------------------------------------------------------
//  Per-column shift derivation (the offset-aware optimal cycleword)
// ---------------------------------------------------------------------------------

// Keyed (Quagmire) fast path. Map each position to its AC-index x_i with the offset folded in
// where it acts BEFORE the keyed plaintext lookup (ct: x = ACinv[c - O]; key: x = ACinv[c] - O),
// so p_i = AP[x_i - s]: each column is a histogram over x scored against M[q] = monogram[AP[q]]
// laid out twice (Mext) -- the POLYALPHA_MODEL factoring, O(n + P*26*nz) per derivation. The pt
// placement subtracts O AFTER the lookup, so it histograms (x, O) pairs instead.
static void poff_derive_keyed(const int *c, int n, int place, const int AP[], const int ACinv[],
                              int P, const int O[], int shifts[]) {
    double Mext[52];
    for (int q = 0; q < 26; q++) Mext[q] = Mext[q + 26] = g_monograms[AP[q]];
    for (int j = 0; j < P; j++) {
        double best = -1e300; int best_s = 0;
        if (place == POFF_PLACE_PT) {
            int nz_x[MAX_CIPHER_LENGTH], nz_o[MAX_CIPHER_LENGTH], m = 0;
            for (int i = j; i < n; i += P) { nz_x[m] = ACinv[c[i]]; nz_o[m] = O[i]; m++; }
            for (int s = 0; s < 26; s++) {
                double sc = 0.0;
                for (int k = 0; k < m; k++) {
                    int p = AP[(nz_x[k] - s + 26) % 26] - nz_o[k];
                    sc += g_monograms[p < 0 ? p + 26 : p];
                }
                if (sc > best) { best = sc; best_s = s; }
            }
        } else {
            int h[26] = {0};
            for (int i = j; i < n; i += P) {
                int x = (place == POFF_PLACE_CT) ? ACinv[(c[i] - O[i] + 26) % 26]
                                                 : (ACinv[c[i]] - O[i] + 26) % 26;
                h[x]++;
            }
            int nzx[26], nzn[26], m = 0;
            for (int x = 0; x < 26; x++) if (h[x]) { nzx[m] = x + 26; nzn[m] = h[x]; m++; }
            for (int s = 0; s < 26; s++) {
                double sc = 0.0;
                for (int k = 0; k < m; k++) sc += nzn[k] * Mext[nzx[k] - s];
                if (sc > best) { best = sc; best_s = s; }
            }
        }
        shifts[j] = best_s;
    }
}

static void poff_derive(const int *c, int n, int base, int place, const int AP[], const int AC[],
                        int P, const int O[], int shifts[]) {
    int ACinv[26];
    ka_invert(AC, ACinv, 26);
    if (base >= POFF_BASE_Q1) { poff_derive_keyed(c, n, place, AP, ACinv, P, O, shifts); return; }
    for (int j = 0; j < P; j++) {
        double best = -1e300; int best_s = 0;
        for (int s = 0; s < 26; s++) {
            double sc = 0.0;
            if (base == POFF_BASE_AUTO) {
                int k = s;
                for (int i = j; i < n; i += P) {
                    int p = ((c[i] - O[i] - k) % 26 + 52) % 26;
                    sc += g_monograms[p];
                    k = p;
                }
            } else {
                for (int i = j; i < n; i += P)
                    sc += g_monograms[posoff_dec1(c[i], s, O[i], base, place, AP, ACinv)];
            }
            if (sc > best) { best = sc; best_s = s; }
        }
        shifts[j] = best_s;
    }
}

// ---------------------------------------------------------------------------------
//  Unknown-offset candidates and the decoupled IoC ranking
// ---------------------------------------------------------------------------------

static void add_cand(PoffScratch *a, int nterms, const int coef[], const int mod[], int origin) {
    if (a->ncand >= POFF_MAX_CANDS) return;
    PosOffset *o = &a->cand[a->ncand++];
    o->nterms = nterms; o->origin = origin;
    for (int t = 0; t < nterms; t++) { o->coef[t] = coef[t]; o->modulus[t] = mod[t]; }
}

// Every sign pattern x origin for a fixed modulus set.
static void add_sign_patterns(PoffScratch *a, int nterms, const int mod[], int olo, int ohi) {
    for (int mask = 0; mask < (1 << nterms); mask++) {
        int coef[POFF_MAX_TERMS];
        for (int t = 0; t < nterms; t++) coef[t] = (mask >> t & 1) ? -1 : 1;
        for (int origin = olo; origin <= ohi; origin++) add_cand(a, nterms, coef, mod, origin);
    }
}

// Mean columnar IoC of (c - O) at period P, as a z-score against random text.
static double poff_ioc_z(const int *c, int n, const int O[], int P) {
    double sum = 0.0, var = 0.0;
    int cols = 0;
    for (int j = 0; j < P; j++) {
        int h[26] = {0}, m = 0;
        for (int i = j; i < n; i += P) { h[((c[i] - O[i]) % 26 + 26) % 26]++; m++; }
        if (m < 2) continue;
        long pairs = 0;
        for (int x = 0; x < 26; x++) pairs += (long) h[x] * (h[x] - 1);
        sum += (double) pairs / ((double) m * (m - 1));
        var += 2.0 * (1.0 / 26) * (25.0 / 26) / ((double) m * (m - 1));
        cols++;
    }
    if (cols == 0) return -1e9;
    double mean = sum / cols, sd = sqrt(var) / cols;
    return (mean - 1.0 / 26) / (sd > 0 ? sd : 1);
}

static int cmp_desc(const void *x, const void *y) {
    double a = ((const double *) x)[0], b = ((const double *) y)[0];
    return (a < b) - (a > b);
}

static void poff_rank(PoffScratch *a, const int *c) {
    int total = a->ncand * (a->maxP - a->minP + 1);
    double (*rows)[3] = malloc(sizeof(double[3]) * (size_t) (total > 0 ? total : 1));
    int r = 0;
    int *O = malloc(sizeof(int) * (size_t) a->n);
    for (int ci = 0; ci < a->ncand; ci++) {
        posoff_offsets(&a->cand[ci], a->n, O);
        for (int P = a->minP; P <= a->maxP; P++) {
            rows[r][0] = poff_ioc_z(c, a->n, O, P);
            rows[r][1] = ci; rows[r][2] = P;
            r++;
        }
    }
    qsort(rows, (size_t) r, sizeof(rows[0]), cmp_desc);
    a->nranked = 0;
    for (int i = 0; i < r && a->nranked < a->topk && a->nranked < POFF_MAX_CANDS; i++) {
        a->ranked_cand[a->nranked] = (int) rows[i][1];
        a->ranked_P[a->nranked] = (int) rows[i][2];
        a->nranked++;
    }
    free(O); free(rows);
}

// ---------------------------------------------------------------------------------
//  Model hooks
// ---------------------------------------------------------------------------------

static int poff_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    const PoffScratch *a = (const PoffScratch *) ctx->model_scratch;
    int c = 0;
    for (int si = 0; si < a->nschemes; si++) {
        int sch = a->schemes[si];
        int base = POFF_SCHEMES[sch].base, place = POFF_SCHEMES[sch].place;
        if (!a->known && scheme_decoupled(base, place) && a->nranked > 0) {
            for (int r = 0; r < a->nranked && c < cap; r++) {
                out[c].period = a->ranked_P[r]; out[c].j = out[c].k = 0;
                out[c].aux[0] = sch; out[c].aux[1] = a->ranked_cand[r]; c++;
            }
            continue;
        }
        if (!a->known && !scheme_decoupled(base, place) && !a->exhaustive && a->ncand > 16) continue;
        for (int ci = 0; ci < a->ncand; ci++)
            for (int P = a->minP; P <= a->maxP && c < cap; P++) {
                out[c].period = P; out[c].j = out[c].k = 0;
                out[c].aux[0] = sch; out[c].aux[1] = ci; c++;
            }
    }
    return c;
}

static void poff_fill_alphabets(const PoffScratch *a, int base, SolverState *st) {
    for (int i = 0; i < 26; i++) st->pt_keyword[i] = st->ct_keyword[i] = i;
    st->aux[1] = st->aux[2] = 0;
    if (!scheme_keyed(base)) return;
    int span = a->kmax - a->kmin + 1;
    bool ap = (base != POFF_BASE_Q2), ac = (base != POFF_BASE_Q1 && base != POFF_BASE_Q3);
    if (ap) {
        if (a->pin_ap) { memcpy(st->pt_keyword, a->user_ap, sizeof(a->user_ap)); st->aux[1] = a->user_kap; }
        else { st->aux[1] = a->kmin + rand_int(0, span); ka_random(st->pt_keyword, 26, st->aux[1]); }
    }
    if (base == POFF_BASE_Q3) { memcpy(st->ct_keyword, st->pt_keyword, sizeof(st->pt_keyword)); st->aux[2] = st->aux[1]; }
    if (ac) {
        const int *pin = a->pin_ac ? a->user_ac : (base == POFF_BASE_Q2 && a->pin_ap ? a->user_ap : NULL);
        int kpin = a->pin_ac ? a->user_kac : a->user_kap;
        if (pin) { memcpy(st->ct_keyword, pin, sizeof(int) * 26); st->aux[2] = kpin; }
        else { st->aux[2] = a->kmin + rand_int(0, span); ka_random(st->ct_keyword, 26, st->aux[2]); }
    }
}

static void poff_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    const PoffScratch *a = (const PoffScratch *) ctx->model_scratch;
    int P = cc->period, sch = cc->aux[0];
    int base = POFF_SCHEMES[sch].base, place = POFF_SCHEMES[sch].place;
    poff_fill_alphabets(a, base, st);
    st->aux[0] = P;
    st->key_len = 0;
    if (ctx->cfg->optimal_cycleword)
        poff_derive(ctx->cipher, a->n, base, place, st->pt_keyword, st->ct_keyword, P,
                    poff_O(a, cc->aux[1]), st->cycleword);
    else
        for (int j = 0; j < P; j++) st->cycleword[j] = rand_int(0, 26);
}

static void poff_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st,
                         bool *force_primary) {
    (void) force_primary;
    const PoffScratch *a = (const PoffScratch *) ctx->model_scratch;
    int P = st->aux[0], sch = cc->aux[0];
    int base = POFF_SCHEMES[sch].base, place = POFF_SCHEMES[sch].place;
    bool can_ap = scheme_keyed(base) && base != POFF_BASE_Q2 && !a->pin_ap;
    bool can_ac = (base == POFF_BASE_Q2 || base == POFF_BASE_Q4) && !a->pin_ac &&
                  !(base == POFF_BASE_Q2 && a->pin_ap);
    if ((can_ap || can_ac) && frand() < POFF_P_ALPHA_MOVE) {
        bool do_ap = can_ap && (!can_ac || frand() < 0.5);
        if (do_ap) {
            ka_perturb(st->pt_keyword, 26, &st->aux[1], a->kmin, a->kmax);
            if (base == POFF_BASE_Q3) { memcpy(st->ct_keyword, st->pt_keyword, sizeof(st->pt_keyword)); st->aux[2] = st->aux[1]; }
        } else {
            ka_perturb(st->ct_keyword, 26, &st->aux[2], a->kmin, a->kmax);
        }
        if (ctx->cfg->optimal_cycleword) {
            poff_derive(ctx->cipher, a->n, base, place, st->pt_keyword, st->ct_keyword, P,
                        poff_O(a, cc->aux[1]), st->cycleword);
            return;
        }
    }
    int j = rand_int(0, P), cur = st->cycleword[j], nv;
    do { nv = rand_int(0, 26); } while (nv == cur);
    st->cycleword[j] = nv;
}

static void poff_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    memcpy(dst->pt_keyword, src->pt_keyword, sizeof(src->pt_keyword));
    memcpy(dst->ct_keyword, src->ct_keyword, sizeof(src->ct_keyword));
    for (int j = 0; j < src->aux[0]; j++) dst->cycleword[j] = src->cycleword[j];
    dst->aux[0] = src->aux[0]; dst->aux[1] = src->aux[1]; dst->aux[2] = src->aux[2];
    dst->key_len = 0;
}

static void poff_decrypt_hook(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st,
                              int *out, double *score_adjust) {
    const PoffScratch *a = (const PoffScratch *) ctx->model_scratch;
    int sch = cc->aux[0];
    posoff_decrypt(out, ctx->cipher, a->n, POFF_SCHEMES[sch].base, POFF_SCHEMES[sch].place,
                   st->pt_keyword, st->ct_keyword, st->cycleword, st->aux[0], poff_O(a, cc->aux[1]));
    *score_adjust = 0.0;
}

// ---------------------------------------------------------------------------------
//  Reporting
// ---------------------------------------------------------------------------------

static void poff_key_strings(const SolverConfig *cc, const SolverState *st, const PoffScratch *a,
                             char *offs, char *ind, char *kw1, char *kw2) {
    int sch = cc->aux[0], base = POFF_SCHEMES[sch].base;
    posoff_format(&a->cand[cc->aux[1]], offs);
    posoff_indicator_string(base, st->pt_keyword, st->ct_keyword, st->cycleword, st->aux[0], ind);
    kw1[0] = kw2[0] = '\0';
    if (base == POFF_BASE_Q1 || base == POFF_BASE_Q3 || base == POFF_BASE_Q4)
        ka_keyword_string(st->pt_keyword, st->aux[1], kw1);
    if (base == POFF_BASE_Q2) ka_keyword_string(st->ct_keyword, st->aux[2], kw1);
    if (base == POFF_BASE_Q4) ka_keyword_string(st->ct_keyword, st->aux[2], kw2);
}

static void poff_report_verbose(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                                double score, int *decrypted, const EngineStats *stats) {
    (void) decrypted;
    const PoffScratch *a = (const PoffScratch *) ctx->model_scratch;
    char offs[64], ind[MAX_CYCLEWORD_LEN + 1], kw1[32], kw2[32];
    poff_key_strings(cc, st, a, offs, ind, kw1, kw2);
    printf("\n  %s P=%d offset=%s origin=%d ind=%s kw=%s%s%s score=%.4f [%.1fs]\n",
        POFF_SCHEMES[cc->aux[0]].id, st->aux[0], offs, a->cand[cc->aux[1]].origin, ind, kw1,
        kw2[0] ? "/" : "", kw2, score, engine_elapsed_sec(stats));
    fflush(stdout);
}

static void poff_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st,
                        double score, int *decrypted) {
    ColossusConfig *cfg = ctx->cfg;
    const PoffScratch *a = (const PoffScratch *) ctx->model_scratch;
    int n = ctx->cipher_len, P = st->aux[0], sch = cc->aux[0];
    char offs[64], ind[MAX_CYCLEWORD_LEN + 1], kw1[32], kw2[32];
    poff_key_strings(cc, st, a, offs, ind, kw1, kw2);
    int origin = a->cand[cc->aux[1]].origin;

    int n_words = 0;
    char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(decrypted[i]);
    pts[n] = '\0';
    if (cfg->dictionary_present && ctx->shared->dict != NULL)
        n_words = find_dictionary_words(pts, ctx->shared->dict, ctx->shared->n_dict_words,
                                        ctx->shared->max_dict_word_len);

    printf("\nResult Score: %.2f | Words: %d | scheme=%s | P=%d | offset=%s | origin=%d | indicator=%s",
        score, n_words, POFF_SCHEMES[sch].id, P, offs, origin, ind);
    if (kw1[0]) printf(" | keyword=%s", kw1);
    if (kw2[0]) printf(" | keyword2=%s", kw2);
    printf("\n");
    print_cipher(ctx->cipher, n, NULL);
    printf("\n");
    print_text(decrypted, n);
    printf("\n");
    print_solution_check(decrypted, n);
    print_spaces_line(g_spaces_table, decrypted, n);
    printf("%s\n", ctx->cribtext);

    if (ctx->result) {
        ctx->result->solved = true;
        ctx->result->cipher_type = cfg->cipher_type;
        ctx->result->score = score;
        ctx->result->n_words = n_words;
        ctx->result->cycleword_len = P;
        for (int j = 0; j < P; j++) ctx->result->cycleword[j] = st->cycleword[j];
        vec_copy(decrypted, ctx->result->decrypted, n);
        ctx->result->decrypted_len = n;
    }

    if (cfg->dictionary_present)
        printf(">>> %.2f, %d, %d, scheme=%s, P=%d, offset=%s, origin=%d, indicator=%s, keyword=%s%s%s, ",
            score, n_words, cfg->cipher_type, POFF_SCHEMES[sch].id, P, offs, origin, ind, kw1,
            kw2[0] ? "/" : "", kw2);
    else
        printf(">>> %.2f, %d, scheme=%s, P=%d, offset=%s, origin=%d, indicator=%s, keyword=%s%s%s, ",
            score, cfg->cipher_type, POFF_SCHEMES[sch].id, P, offs, origin, ind, kw1,
            kw2[0] ? "/" : "", kw2);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_cipher(ctx->cipher, n, NULL);
    printf(", ");
    print_text(decrypted, n);
    printf("\n");
}

static const CipherModel POSOFFSET_MODEL = {
    .name = "posoffset", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = poff_enumerate, .key_len = NULL,
    .seed = poff_seed, .perturb = poff_perturb, .copy_state = poff_copy,
    .decrypt = poff_decrypt_hook, .report = poff_report, .report_verbose = poff_report_verbose,
};

// =====================================================================
//  Entry point
// =====================================================================

void solve_posoffset(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;

    if (g_alpha != ALPHABET_SIZE) {
        printf("\n\nERROR: posoffset needs the 26-letter alphabet (got %d).\n\n", g_alpha);
        return;
    }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) {
            printf("\n\nERROR: posoffset ciphertext must be solid letters (bad symbol at %d).\n\n", i);
            return;
        }
    if (cipher_len < 4) { printf("\n\nERROR: ciphertext too short for posoffset.\n\n"); return; }

    static PoffScratch a;            // large (candidate tables): static, set up on the main thread
    static unsigned generation = 0;
    memset(&a, 0, sizeof(a));
    a.gen = ++generation ? generation : ++generation;
    a.n = cipher_len;

    // Schemes: -posbase / -offsetplace pick; else all 14.
    for (int s = 0; s < POFF_N_SCHEMES; s++) {
        if (cfg->posoff_base >= 0 && POFF_SCHEMES[s].base != cfg->posoff_base) continue;
        if (cfg->posoff_place >= 0 &&
            posoff_scheme_index(POFF_SCHEMES[s].base, cfg->posoff_place) != s) continue;
        a.schemes[a.nschemes++] = s;
    }
    if (a.nschemes == 0) {
        printf("\n\nERROR: no position-offset scheme matches -posbase/-offsetplace.\n\n");
        return;
    }

    // Period range.
    if (cfg->cycleword_len_present) a.minP = a.maxP = cfg->cycleword_len;
    else if (cfg->period_present)   a.minP = a.maxP = cfg->period;
    else {
        a.minP = (cfg->min_cols >= 1) ? cfg->min_cols : 1;
        a.maxP = (cfg->max_cols == 30) ? POFF_DEFAULT_MAXP : cfg->max_cols;
    }
    if (a.minP < 1) a.minP = 1;
    if (a.maxP > MAX_CYCLEWORD_LEN) a.maxP = MAX_CYCLEWORD_LEN;
    if (a.maxP > cipher_len) a.maxP = cipher_len;
    if (a.maxP < a.minP) a.maxP = a.minP;

    // Keyed alphabets: keyword length bounds, user pins.
    a.kmin = cfg->min_keyword_len > 0 ? cfg->min_keyword_len : 1;
    a.kmax = cfg->plaintext_max_keyword_len > a.kmin ? cfg->plaintext_max_keyword_len : a.kmin;
    if (a.kmin > 26) a.kmin = 26;
    if (a.kmax > 26) a.kmax = 26;
    if (cfg->user_plaintext_keyword_present) {
        a.pin_ap = true; a.user_kap = ka_from_string(cfg->user_plaintext_keyword, a.user_ap, 26);
    }
    if (cfg->user_ciphertext_keyword_present) {
        a.pin_ac = true; a.user_kac = ka_from_string(cfg->user_ciphertext_keyword, a.user_ac, 26);
    }

    // Offset candidates.
    int olo = 0, ohi = 1;
    if (cfg->posoff_origin_present) olo = ohi = cfg->posoff_origin;
    if (cfg->posoff_present) {
        PosOffset o;
        if (posoff_parse(cfg->posoff_str, &o) != 0) {
            printf("\n\nERROR: bad -posoffset '%s' (expected e.g. +5-12 or +2*7).\n\n", cfg->posoff_str);
            return;
        }
        for (int origin = olo; origin <= ohi; origin++) {
            o.origin = origin;
            a.cand[a.ncand++] = o;
        }
        a.known = true;
    } else if (cfg->posoff_moduli_present) {
        PosOffset o;
        if (posoff_parse(cfg->posoff_moduli, &o) != 0) {
            printf("\n\nERROR: bad -posmoduli '%s' (expected e.g. 5,12).\n\n", cfg->posoff_moduli);
            return;
        }
        add_sign_patterns(&a, o.nterms, o.modulus, olo, ohi);
    } else {
        int maxmod = cfg->posoff_maxmod, maxterms = cfg->posoff_maxterms;
        if (maxterms > POFF_MAX_TERMS) maxterms = POFF_MAX_TERMS;
        for (int m1 = 2; m1 <= maxmod; m1++) {
            int mods[3] = { m1, 0, 0 };
            add_sign_patterns(&a, 1, mods, olo, ohi);
            if (maxterms < 2) continue;
            for (int m2 = m1 + 1; m2 <= maxmod; m2++) {
                mods[1] = m2;
                add_sign_patterns(&a, 2, mods, olo, ohi);
                if (maxterms < 3) continue;
                for (int m3 = m2 + 1; m3 <= maxmod; m3++) { mods[2] = m3; add_sign_patterns(&a, 3, mods, olo, ohi); }
            }
        }
    }
    a.known = a.known || a.ncand == 1;
    a.exhaustive = cfg->posoff_exhaustive;
    a.topk = cfg->posoff_topk > 0 ? cfg->posoff_topk : POFF_DEFAULT_TOPK;
    if (!a.known) poff_rank(&a, cipher_indices);

    if (cfg->verbose) {
        printf("\nposoffset: %d letters, %d scheme(s), P %d..%d, %d offset candidate(s)%s\n",
            cipher_len, a.nschemes, a.minP, a.maxP, a.ncand,
            a.known ? " (known)" : ", decoupled schemes ranked by offset-removed IoC");
        if (!a.known && a.nranked > 0) {
            char buf[64];
            printf("  top candidates:");
            for (int r = 0; r < a.nranked && r < 6; r++) {
                posoff_format(&a.cand[a.ranked_cand[r]], buf);
                printf(" %s/o%d/P%d", buf, a.cand[a.ranked_cand[r]].origin, a.ranked_P[r]);
            }
            printf("\n");
        }
    }
    if (!a.known && !a.exhaustive && a.ncand > 16) {
        for (int si = 0; si < a.nschemes; si++) {
            int b = POFF_SCHEMES[a.schemes[si]].base, p = POFF_SCHEMES[a.schemes[si]].place;
            if (!scheme_decoupled(b, p))
                printf("posoffset: skipping %s (offset not decoupled; pin -posoffset or -posmoduli, or use -posexhaustive)\n",
                    POFF_SCHEMES[a.schemes[si]].id);
        }
    }

    SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str,
        cipher_indices, cipher_len, crib_indices, crib_positions, n_cribs);
    ctx.model_scratch = &a;
    ctx.result = result;
    run_solver(&POSOFFSET_MODEL, &ctx);
}
