#include "deckstream_solver.h"
#include "deckstream.h"
#include "scoring.h"
#include <pthread.h>

// =====================================================================
//  Passphrase-keyed deck / state ciphers (TYPE deckstream) -- see deckstream.h
// =====================================================================
//
// Solitaire (+18 variants), the deck successor, Mirdek (with / without IV) and RC4 / Spritz on 26
// letters (-deckvariant). The whole key is a passphrase driving a deck / state; the state is a
// needle (one passphrase letter re-orders everything downstream), so the attack is a DICTIONARY
// search, not local search:
//
//  * candidates: every line of -keywordfile (else the loaded dictionary) as a passphrase, and with
//    -deckpairs every concatenation of two words of length -deckminlen..-deckmaxlen (default 6..10 --
//    the generator's random passphrases are exactly two such dictionary words);
//  * keying is sequential in the passphrase, so the deck (Solitaire family) or the Mirdek piles
//    after the FIRST word are cached and only the second word is keyed per pair (RC4/Spritz's key
//    schedule cycles the passphrase, and Mirdek-no-IV derives its IV from the whole passphrase, so
//    those re-key per candidate);
//  * with a -crib prefix every candidate decrypts letter by letter and stops at the first crib
//    mismatch (~1 letter on average -- the pair space is then minutes on 16 threads); blind, the
//    first 60 letters are monogram-screened (top 512) and the survivors fully n-gram ranked;
//  * Spritz's step w is swept over its 12 legal values; Mirdek reads its IV from the first 25
//    ciphertext letters (the crib is aligned with the ciphertext, so plaintext starts at 25).

#define DK_KEEP   512
#define DK_PREFIX 60

typedef struct { double sc; int w1, w2, w; } DkCand;
typedef struct { DkCand v[DK_KEEP]; int n; double floor; } DkTop;

static void top_add(DkTop *t, DkCand c) {
    if (t->n < DK_KEEP) {
        t->v[t->n++] = c;
        if (t->n == DK_KEEP) { t->floor = t->v[0].sc; for (int i = 1; i < DK_KEEP; i++) if (t->v[i].sc < t->floor) t->floor = t->v[i].sc; }
        return;
    }
    if (c.sc <= t->floor) return;
    int w = 0;
    for (int i = 1; i < DK_KEEP; i++) if (t->v[i].sc < t->v[w].sc) w = i;
    t->v[w] = c;
    t->floor = t->v[0].sc; for (int i = 1; i < DK_KEEP; i++) if (t->v[i].sc < t->floor) t->floor = t->v[i].sc;
}

static const int SPRITZ_W[12] = { 1, 3, 5, 7, 9, 11, 15, 17, 19, 21, 23, 25 };

typedef struct {
    const DkSpec *s;
    char **words; long nwords;
    const long *pair_idx; long npair;         // words eligible for pairs (indices into words)
    long lo, hi;                               // first-word range [lo, hi) over the single list
    bool pairs; int minl, maxl;                // pair-eligible word lengths
    const int *ct; int n;                     // message part (after the Mirdek IV)
    const int *iv;                            // Mirdek IV (from the ciphertext)
    const int *crib; int km;                  // crib letters for message positions 0..km-1
    DkTop top; long tested, matched;
} DkJob;

// Score one keyed state: crib check (exact, early exit) or monogram prefix screen. dec_fn advances.
static double eval_deck(const DkJob *j, DkDeck *dk, bool *ok) {
    int out[1], m = j->km > 0 ? j->km : (j->n < DK_PREFIX ? j->n : DK_PREFIX);
    double sc = 0;
    for (int t = 0; t < m; t++) {
        dk_deck_run(j->s, dk, &j->ct[t], 1, out, 1);
        if (j->km > 0) { if (out[0] != j->crib[t]) { *ok = false; return 0; } }
        else sc += g_monograms[out[0]];
    }
    *ok = true;
    return j->km > 0 ? 1.0 : sc;
}
static double eval_mirdek(const DkJob *j, DkMirdek *m, bool *ok) {
    int out[1], mm = j->km > 0 ? j->km : (j->n < DK_PREFIX ? j->n : DK_PREFIX);
    double sc = 0;
    for (int t = 0; t < mm; t++) {
        dk_mirdek_run(m, &j->ct[t], 1, out, 1);
        if (j->km > 0) { if (out[0] != j->crib[t]) { *ok = false; return 0; } }
        else sc += g_monograms[out[0]];
    }
    *ok = true;
    return j->km > 0 ? 1.0 : sc;
}
static double eval_stream(const DkJob *j, const char *pass, int w, bool *ok) {
    static _Thread_local int out[DK_PREFIX + 64];
    int m = j->km > 0 ? (j->km < DK_PREFIX ? j->km : DK_PREFIX) : (j->n < DK_PREFIX ? j->n : DK_PREFIX);
    dk_decrypt(j->s, pass, w, j->ct, m, out);
    double sc = 0;
    for (int t = 0; t < m; t++) {
        if (j->km > 0) { if (out[t] != j->crib[t]) { *ok = false; return 0; } }
        else sc += g_monograms[out[t]];
    }
    *ok = true;
    return j->km > 0 ? 1.0 : sc;
}

static void try_candidate(DkJob *j, int w1, int w2, const char *pass, const DkDeck *deck1, const DkMirdek *mir1) {
    const DkSpec *s = j->s;
    int plen2 = w2 >= 0 ? (int) strlen(j->words[w2]) : 0;
    bool ok;
    if (s->kind == DK_SOL || s->kind == DK_SUCCESSOR) {
        DkDeck dk = *deck1;
        if (w2 >= 0) dk_key_deck_continue(s, j->words[w2], plen2, &dk);
        double sc = eval_deck(j, &dk, &ok);
        j->tested++;
        if (ok) { j->matched++; top_add(&j->top, (DkCand) { sc, w1, w2, 0 }); }
    } else if (s->kind == DK_MIRDEK) {
        DkMirdek m = *mir1;
        if (w2 >= 0) dk_mirdek_key(&m, j->words[w2], plen2);
        dk_mirdek_mix(&m);
        double sc = eval_mirdek(j, &m, &ok);
        j->tested++;
        if (ok) { j->matched++; top_add(&j->top, (DkCand) { sc, w1, w2, 0 }); }
    } else if (s->kind == DK_MIRDEK_NOIV) {
        int iv[25]; DkMirdek m;
        dk_mirdek_noiv(pass, (int) strlen(pass), iv);
        dk_mirdek_setup(iv, pass, (int) strlen(pass), &m);
        double sc = eval_mirdek(j, &m, &ok);
        j->tested++;
        if (ok) { j->matched++; top_add(&j->top, (DkCand) { sc, w1, w2, 0 }); }
    } else {
        int nw = s->kind == DK_SPRITZ ? 12 : 1;
        for (int q = 0; q < nw; q++) {
            int w = s->kind == DK_SPRITZ ? SPRITZ_W[q] : 0;
            double sc = eval_stream(j, pass, w, &ok);
            j->tested++;
            if (ok) { j->matched++; top_add(&j->top, (DkCand) { sc, w1, w2, w }); }
        }
    }
}

static void *dk_worker(void *arg) {
    DkJob *j = (DkJob *) arg;
    char pass[128];
    for (long a = j->lo; a < j->hi; a++) {
        const char *w1 = j->words[a];
        int l1 = (int) strlen(w1);
        if (l1 == 0 || l1 > 60) continue;
        DkDeck deck1; DkMirdek mir1;
        if (j->s->kind == DK_SOL || j->s->kind == DK_SUCCESSOR) dk_key_deck(j->s, w1, l1, &deck1);
        if (j->s->kind == DK_MIRDEK) { dk_mirdek_init(j->iv, &mir1); dk_mirdek_key(&mir1, w1, l1); }
        try_candidate(j, (int) a, -1, w1, &deck1, &mir1);
        if (!j->pairs || l1 < j->minl || l1 > j->maxl) continue;
        // pairs: w1 must itself be pair-eligible (checked by the caller's length filter)
        for (long b = 0; b < j->npair; b++) {
            long w2 = j->pair_idx[b];
            int l2 = (int) strlen(j->words[w2]);
            if (l1 + l2 >= (int) sizeof pass) continue;
            memcpy(pass, w1, (size_t) l1); memcpy(pass + l1, j->words[w2], (size_t) l2); pass[l1 + l2] = 0;
            try_candidate(j, (int) a, (int) w2, pass, &deck1, &mir1);
        }
    }
    return NULL;
}

static void emit(ColossusConfig *cfg, SharedData *shared, const char *cribtext, const int *cipher, int clen,
                 const int *pt, int n, double score, const char *keystr, SolveResult *result) {
    int n_words = 0;
    static char pts[MAX_CIPHER_LENGTH + 1];
    for (int i = 0; i < n; i++) pts[i] = index_to_char(pt[i]);
    pts[n] = 0;
    if (cfg->dictionary_present && shared->dict != NULL)
        n_words = find_dictionary_words(pts, shared->dict, shared->n_dict_words, shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | %s\n", score, n_words, keystr);
    print_text((int *) cipher, clen);
    printf("\n");
    print_text((int *) pt, n);
    printf("\n");
    print_solution_check((int *) pt, n);
    print_spaces_line(g_spaces_table, (int *) pt, n);
    printf("%s\n", cribtext);
    if (result) {
        result->solved = true; result->cipher_type = cfg->cipher_type; result->score = score;
        result->n_words = n_words; vec_copy((int *) pt, result->decrypted, n); result->decrypted_len = n;
    }
    if (cfg->dictionary_present) printf(">>> %.2f, %d, %d, %s, ", score, n_words, cfg->cipher_type, keystr);
    else                         printf(">>> %.2f, %d, %s, ", score, cfg->cipher_type, keystr);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text((int *) cipher, clen);
    printf(", ");
    print_text((int *) pt, n);
    printf("\n");
}

void solve_deckstream(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    if (g_alpha != 26) { printf("\n\nERROR: deckstream needs the 26-letter alphabet.\n\n"); return; }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) {
            printf("\n\nERROR: deckstream ciphertext must be solid letters (bad symbol at %d).\n\n", i);
            return;
        }
    if (cfg->dk_variant < 0) {
        printf("\n\nERROR: -type deckstream needs -deckvariant <name>; one of:");
        for (int v = 0; v < DK_N_VARIANTS; v++) printf(" %s", DK_VARIANTS[v].name);
        printf("\n\n");
        return;
    }
    const DkSpec *s = &DK_VARIANTS[cfg->dk_variant].spec;
    int off = (s->kind == DK_MIRDEK) ? 25 : 0;
    if (cipher_len <= off) { printf("\n\nERROR: ciphertext too short.\n\n"); return; }
    const int *msg = cipher_indices + off;
    int n = cipher_len - off;

    // Known passphrase: decrypt directly.
    if (cfg->dk_pass[0]) {
        static int pt[MAX_CIPHER_LENGTH];
        int w = cfg->dk_spritz_w > 0 ? cfg->dk_spritz_w : 1;
        int m = dk_decrypt(s, cfg->dk_pass, w, cipher_indices, cipher_len, pt);
        char ks[400]; snprintf(ks, sizeof ks, "variant=%s passphrase=%s", DK_VARIANTS[cfg->dk_variant].name, cfg->dk_pass);
        emit(cfg, shared, cribtext_str, cipher_indices, cipher_len, pt, m,
             ngram_score(pt, m, shared->ngram_data, cfg->ngram_size), ks, result);
        return;
    }

    // Candidate words.
    char **words = shared->dict; long nwords = shared->n_dict_words;
    static char **own = NULL; static long nown = 0;
    if (cfg->ks_keywordfile[0]) {
        FILE *fp = fopen(cfg->ks_keywordfile, "r");
        if (!fp) { printf("\n\nERROR: cannot open -keywordfile '%s'\n\n", cfg->ks_keywordfile); return; }
        long cap = 1 << 16; own = malloc(sizeof(char *) * (size_t) cap); nown = 0;
        char line[512];
        while (fgets(line, sizeof line, fp)) {
            char w[256]; int k = 0;
            for (char *p = line; *p && k < 250; p++) if (isalpha((unsigned char) *p)) w[k++] = (char) toupper((unsigned char) *p);
            w[k] = 0;
            if (!k) continue;
            if (nown == cap) { cap *= 2; own = realloc(own, sizeof(char *) * (size_t) cap); }
            own[nown++] = strdup(w);
        }
        fclose(fp);
        words = own; nwords = nown;
    }
    if (!words || nwords == 0) { printf("\n\nERROR: deckstream needs a passphrase list (-keywordfile or the dictionary).\n\n"); return; }
    // Uppercase copy of the dictionary words (find_dictionary_words lists may be lower case).
    static char **up = NULL;
    up = malloc(sizeof(char *) * (size_t) nwords);
    for (long i = 0; i < nwords; i++) {
        size_t L = strlen(words[i]);
        up[i] = malloc(L + 1);
        int k = 0;
        for (size_t q = 0; q < L; q++) if (isalpha((unsigned char) words[i][q])) up[i][k++] = (char) toupper((unsigned char) words[i][q]);
        up[i][k] = 0;
    }
    int minl = cfg->dk_minlen > 0 ? cfg->dk_minlen : 6, maxl = cfg->dk_maxlen > 0 ? cfg->dk_maxlen : 10;
    long *pair_idx = malloc(sizeof(long) * (size_t) nwords), npair = 0;
    for (long i = 0; i < nwords; i++) { int L = (int) strlen(up[i]); if (L >= minl && L <= maxl) pair_idx[npair++] = i; }

    // Crib (message positions).
    static int crib[MAX_CIPHER_LENGTH];
    int km = 0;
    if (n_cribs > 0) {
        static int pos_pt[MAX_CIPHER_LENGTH];
        for (int i = 0; i < cipher_len; i++) pos_pt[i] = -1;
        for (int i = 0; i < n_cribs; i++) if (crib_positions[i] >= 0 && crib_positions[i] < cipher_len) pos_pt[crib_positions[i]] = crib_indices[i];
        while (off + km < cipher_len && pos_pt[off + km] >= 0) { crib[km] = pos_pt[off + km]; km++; }
    }
    if (cfg->dk_pairs && km == 0)
        printf("deckstream: WARNING -- two-word passphrases without a crib take hours (60-letter screen per pair); give -crib.\n");

    int T = cfg->n_threads > 1 ? cfg->n_threads : 1;
    if (T > 64) T = 64;
    static DkJob jobs[64]; pthread_t th[64];
    // With pairs, only pair-eligible first words get the inner loop (singles still test every word).
    for (int t = 0; t < T; t++) {
        memset(&jobs[t], 0, sizeof jobs[t]);
        jobs[t].s = s; jobs[t].words = up; jobs[t].nwords = nwords;
        jobs[t].pair_idx = pair_idx; jobs[t].npair = npair; jobs[t].pairs = cfg->dk_pairs;
        jobs[t].minl = minl; jobs[t].maxl = maxl;
        jobs[t].lo = nwords * t / T; jobs[t].hi = nwords * (t + 1) / T;
        jobs[t].ct = msg; jobs[t].n = n; jobs[t].iv = cipher_indices; jobs[t].crib = crib; jobs[t].km = km > 40 ? 40 : km;
        pthread_create(&th[t], NULL, dk_worker, &jobs[t]);
    }
    long tested = 0, matched = 0;
    for (int t = 0; t < T; t++) { pthread_join(th[t], NULL); tested += jobs[t].tested; matched += jobs[t].matched; }
    // Full n-gram ranking of the survivors.
    static int pt[MAX_CIPHER_LENGTH], bestpt[MAX_CIPHER_LENGTH];
    double best = -1e300; char bestpass[256] = ""; int bestw = 0, bestm = 0;
    char pass[256];
    for (int t = 0; t < T; t++) for (int i = 0; i < jobs[t].top.n; i++) {
        DkCand c = jobs[t].top.v[i];
        snprintf(pass, sizeof pass, "%s%s", up[c.w1], c.w2 >= 0 ? up[c.w2] : "");
        int m = dk_decrypt(s, pass, c.w ? c.w : 1, cipher_indices, cipher_len, pt);
        double sc = ngram_score(pt, m, shared->ngram_data, cfg->ngram_size);
        if (sc > best) { best = sc; snprintf(bestpass, sizeof bestpass, "%s", pass); bestw = c.w; bestm = m; memcpy(bestpt, pt, sizeof(int) * (size_t) m); }
    }
    printf("\ndeckstream %s: %ld passphrase candidate(s)%s on %d thread(s), %ld matched%s\n",
        DK_VARIANTS[cfg->dk_variant].name, tested, cfg->dk_pairs ? " (words + pairs)" : "", T, matched,
        km > 0 ? " the crib" : " the screen");
    if (!bestpass[0]) { printf("deckstream: no passphrase in the list reproduces the crib.\n"); return; }
    char ks[400];
    if (s->kind == DK_SPRITZ) snprintf(ks, sizeof ks, "variant=%s passphrase=%s w=%d", DK_VARIANTS[cfg->dk_variant].name, bestpass, bestw);
    else snprintf(ks, sizeof ks, "variant=%s passphrase=%s", DK_VARIANTS[cfg->dk_variant].name, bestpass);
    emit(cfg, shared, cribtext_str, cipher_indices, cipher_len, bestpt, bestm, best, ks, result);
    for (long i = 0; i < nwords; i++) free(up[i]);
    free(up); free(pair_idx);
}
