#include "k4like_solver.h"
#include "k4like.h"
#include "keyed_alpha.h"
#include "engine.h"
#include "scoring.h"
#include "aristocrat_solver.h"

// =====================================================================
//  K4-like layered schemes (TYPE k4like, -k4variant <id>)
// =====================================================================
//
// One generic PIPELINE model for the cipher generator's 41 "K4-like" schemes (k4like.h). The
// state is the whole K4Layer array packed into the int `key` lane; a move perturbs ONE free
// element of ONE layer (the joint multi-square pattern): a keyed alphabet (variable-length
// keyword move, keyed_alpha.c; length 0 = straight), a keyword / primer letter, a column-order
// swap, or a small integer (row step, fractionation shape/shift, Hill entry, tail, gap, left
// column, interrupting letter/watch).
//
// The DISCRETE structure is enumerated as engine configs, not annealed (one change re-parses
// everything):
//   - grid width W (5..9, the generator's range; -gridwidth pins), shared by every width-coupled
//     layer (W-long primers / repeating keys / column keys, the route grid, vertical pairs ...);
//   - the tableau rule per layer. Under a FREE key letter Variant == Vigenere with the key negated
//     (index space), so repeating / interrupted / row-step layers sweep {vig, beau} only; the grid
//     AUTOKEYS key from the text itself, so they sweep all three;
//   - a free keyword length (the Quagmire of q3_route, the neighbouring-pair Slidefair) 4..10
//     (-cyclewordlen pins);
//   - the free route of q3_route / route_ct_autokey (width 4..14 x 10 routes x read/write, plus the
//     Kryptos layout width 31 offset 27), SCREENED: q3_route by the un-routed text's columnar IoC
//     at each keyword length (the Quagmire columns are monoalphabetic only under the true route --
//     a decoupling statistic); route_ct_autokey by the n-gram of a zero-primer un-autokey (under
//     each candidate alphabet) + un-route;
//   - the interrupted key's letter when the CIPHERTEXT is watched (the reset positions are then
//     known): screened by one derived evaluation per cell. Plaintext watched: one config per
//     (W, rule), the letter annealed.
//
// DERIVED KEYS (the per-column optimal-cycleword idea, generalised; each removes a whole key from
// the search):
//   - a repeating key is COLUMN-SEPARABLE when every layer decrypted after it maps column r to
//     column r (W-lag grid autokeys, row steps, vertical pairs, per-column MTF, repeating keys):
//     decrypt the inner layers 26 times with a CONSTANT key and pick each column's letter by
//     monogram fit;
//   - a plaintext-feedback autokey's primer letter keys its whole column, so with a derived
//     repeating key the PAIR (key[r], primer[r]) is derived jointly over 676 constant pairs (the
//     alternation locks wrong columns in);
//   - a vertical-pair Hill under pure transpositions: each decryption-matrix row alone fixes its
//     letters (676 candidates each, the hill-quag decoupling); rows are interchangeable for the
//     monogram, so the best invertible pairs (both orders) go to the n-gram;
//   - the interrupted key per key-position class (exact when the ciphertext is watched; a fixed
//     point carried across evaluations when the plaintext is).
//   Monogram fit OVERFITS a column of ~14-28 letters, so a JOINT-derived key (and, in the MTF mode,
//   an index-likelihood-derived one) stays annealable: a letter move on it is evaluated as is, every
//   other move re-derives (aux[7] flag). A singly derived key is frozen (its letter moves only
//   dilute the moves that matter, e.g. a two-way autokey's primer).
//
// MOVE-TO-FRONT / BACK innermost (mtf_*, mtb_*, colmtf_*) with an unknown starting list: TWO STAGES.
// The MTF output (the intermediate above that layer) does not depend on the list and its index
// distribution is very skewed (measured tables below), so stage 1 scores the other layers by the
// index log-likelihood -- the repeating key derives per column against it -- plus the mono/digram
// IoC of the straight-list decode (one wrong outer column corrupts the list from then on, which
// the likelihood barely sees). Decoding from the straight list relabels the plaintext
// monoalphabetically (the type-101 finding), so stage 2 hands that image to the Patristocrat core.
//
// CANDIDATE ALPHABETS (-k4alphs KRYPTOS,PALIMPSEST,...): every free keyed alphabet ranges over the
// straight alphabet + the list instead of a free keyword search. FINDING: a free keyed alphabet
// inside a differencing (autokey) layer has a weak gradient -- one alphabet + primer with
// everything else pinned needs ~64 x 100k restarts -- so pipelines with two free keyed alphabets
// are characterised, while the themed Kryptos alphabets (the generator's own theme list) solve.
//
// LIMITATIONS: column-WRITE chunk order (chain_colwrite_vig, vslide_colwrite) is identified only by
// ~W junction quadgrams (each column is a contiguous plaintext chunk that decrypts perfectly in any
// order); a ciphertext-feedback primer keys row 0 only, so the first W letters rest on n-gram
// context alone (~96-98% on those schemes); a columnar with a rotated key can read as the plaintext
// cyclically shifted by a letter when the text starts mid-word (an n-gram tie, not an error).
//
// KNOWN / PARTIAL KEYS: -machinekey <file> of the generator's own field values ("s1_primer=KRYPTOS
// s1_alph= s1_mode=beau ...", whitespace- or newline-separated; a KAT row works as is). A field that
// is present is PINNED (an empty alph pins the straight alphabet); everything else is searched. All
// fields pinned => a deterministic decrypt. The report prints the recovered key in the same format.

#define K4_NROUTES      10
#define K4_RW_MIN       4
#define K4_RW_MAX       14
#define K4_ROUTE_KEEP   16
#define K4_KAMAX        12
#define K4_MAXCONF      4096

// Index distributions of move-to-front on English (measured on ~1.6M letters of the generator's
// public-domain corpora): whole-text MTF (MTB is its exact mirror) and per-column MTF (widths 5..9).
static const double MTF_FRONT_P[26] = { 0.0326, 0.0464, 0.0632, 0.0653, 0.0652, 0.0649, 0.0627, 0.0608, 0.0603, 0.0568,
    0.0542, 0.0509, 0.0480, 0.0448, 0.0406, 0.0366, 0.0324, 0.0282, 0.0243, 0.0206, 0.0170, 0.0128, 0.0068, 0.0028, 0.0013, 0.0007 };
static const double MTF_COL_P[26] = { 0.0652, 0.0649, 0.0636, 0.0627, 0.0615, 0.0597, 0.0580, 0.0562, 0.0541, 0.0521,
    0.0497, 0.0471, 0.0443, 0.0413, 0.0381, 0.0347, 0.0314, 0.0277, 0.0243, 0.0207, 0.0172, 0.0130, 0.0071, 0.0031, 0.0015, 0.0008 };

enum { PF_ALPH = 1 << 0, PF_KW = 1 << 1, PF_MODE = 1 << 2, PF_WIDTH = 1 << 3, PF_ROUTE = 1 << 4,
       PF_INV = 1 << 5, PF_OFFSET = 1 << 6, PF_START = 1 << 7, PF_ACROSS = 1 << 8, PF_DOWN = 1 << 9,
       PF_GAP = 1 << 10, PF_SHAPE = 1 << 11, PF_SHIFT = 1 << 12, PF_LEFTCOL = 1 << 13, PF_ON = 1 << 14,
       PF_LETTER = 1 << 15, PF_MATRIX = 1 << 16, PF_TAIL = 1 << 17 };

typedef struct {
    int scheme, nl, n;
    const K4Scheme *S;
    K4Layer pin[K4L_MAXLAYERS];          // pinned values (parsed from -machinekey)
    unsigned pinmask[K4L_MAXLAYERS];
    bool lag1;                           // chained letters: the autokey primer is ONE letter
    int route_layer;                     // the free-route layer (q3_route / route_ct_autokey) or -1
    int fixed_route_inv;                 // fixed cols_down routes: 1 = write (COLS_WRITE), 0 = read
    int freelen_layer;                   // the free-keyword-length layer or -1
    int wmin, wmax, lmin, lmax;
    int derive;                          // periodic layer whose key is DERIVED per column (or -1)
    int derive2;                         // plaintext-feedback autokey whose PRIMER is derived (or -1)
    int derive_hill;                     // vertical-pair Hill whose matrix is derived row by row (or -1)
    int derive_int;                      // interrupted key whose letters are derived per key position (or -1)
    bool int_screened;                   // interrupting letter + watch come from the config (aux[1])
    bool mono;                           // innermost MTF/MTB/colmtf with a free list: solve the image
    int ncand;                           // -k4alphs candidate alphabets (0 = free keyed-alphabet search)
    int cand[32][26], cand_k[32];
    double logmono[26];
    double logidx[26];                   // mono mode: log10 P of the MTF / MTB / per-column MTF index
    int nconf;
    SolverConfig conf[K4_MAXCONF];
} K4Scratch;

// ---------------------------------------------------------------- key file
typedef struct { char name[400], val[400]; } KV;
typedef struct { KV kv[256]; int n; } KVSet;

static int load_kv(const char *file, KVSet *set) {
    FILE *fp = fopen(file, "r");
    if (!fp) return -1;
    set->n = 0;
    char tok[400];
    while (fscanf(fp, "%399s", tok) == 1 && set->n < 256) {
        char *eq = strchr(tok, '=');
        if (!eq) continue;
        *eq = 0;
        snprintf(set->kv[set->n].name, sizeof set->kv[0].name, "%s", tok);
        snprintf(set->kv[set->n].val, sizeof set->kv[0].val, "%s", eq + 1);
        set->n++;
    }
    fclose(fp);
    return 0;
}

static const char *kv_get(void *ctx, int layer, const char *field) {
    const KVSet *set = ctx;
    char nm[64];
    snprintf(nm, sizeof nm, "s%d_%s", layer + 1, field);
    for (int i = 0; i < set->n; i++) if (!strcmp(set->kv[i].name, nm)) return set->kv[i].val;
    return NULL;
}

static unsigned pin_mask_of(const KVSet *set, int layer, int kind) {
    static const struct { const char *f; unsigned m; } T[] = {
        { "alph", PF_ALPH }, { "primer", PF_KW }, { "mode", PF_MODE }, { "width", PF_WIDTH },
        { "route", PF_ROUTE }, { "direction", PF_INV }, { "offset", PF_OFFSET }, { "start", PF_START },
        { "across", PF_ACROSS }, { "down", PF_DOWN }, { "gap", PF_GAP }, { "shape", PF_SHAPE },
        { "shift", PF_SHIFT }, { "leftCol", PF_LEFTCOL }, { "on", PF_ON }, { "letter", PF_LETTER },
        { "matrix", PF_MATRIX }, { "tail", PF_TAIL } };
    unsigned m = 0;
    for (size_t i = 0; i < sizeof T / sizeof T[0]; i++) if (kv_get((void *) set, layer, T[i].f)) m |= T[i].m;
    if (kv_get((void *) set, layer, "keyword"))
        m |= (kind == K4L_MTF || kind == K4L_MTB || kind == K4L_COLMTF) ? PF_ALPH : PF_KW;
    return m;
}

// ---------------------------------------------------------------- layer roles
static bool kind_tableau(int k) { return k == K4L_AUTOKEY || k == K4L_AUTOKEY2 || k == K4L_PERIODIC || k == K4L_TABLEAU || k == K4L_INTERRUPTED; }
static bool kind_has_alph(int k) { return kind_tableau(k) || k == K4L_FRAC || k == K4L_VSLIDE || k == K4L_VSLIDEGAP || k == K4L_HSLIDE || k == K4L_MTF || k == K4L_MTB || k == K4L_COLMTF; }
static bool kind_has_kw(int k) { return k == K4L_AUTOKEY || k == K4L_AUTOKEY2 || k == K4L_PERIODIC || k == K4L_VSLIDE || k == K4L_VSLIDEGAP || k == K4L_HSLIDE || k == K4L_INTERRUPTED; }
static int n_modes(int k) { return (k == K4L_AUTOKEY || k == K4L_AUTOKEY2) ? 3 : (kind_tableau(k) ? 2 : 1); }

static bool layer_uses_w(const K4Scratch *a, int j) {
    int k = a->S->kinds[j];
    if (j == a->route_layer || j == a->freelen_layer) return false;
    if (k == K4L_AUTOKEY) return !a->lag1;
    return k != K4L_MTF && k != K4L_MTB && k != K4L_HSLIDE;
}
static bool scheme_uses_w(const K4Scratch *a) {
    for (int j = 0; j < a->nl; j++) if (layer_uses_w(a, j)) return true;
    return false;
}

// Keyword length of layer j under config cc.
static int layer_kwlen(const K4Scratch *a, const SolverConfig *cc, int j) {
    int k = a->S->kinds[j];
    if (a->pinmask[j] & PF_KW) return a->pin[j].nkw;
    if (k == K4L_COLUMNAR || k == K4L_COLWRITE) return cc->period;
    if (!kind_has_kw(k)) return 0;
    if (k == K4L_AUTOKEY && a->lag1) return 1;
    if (j == a->freelen_layer) return cc->k;
    return cc->period;
}

static int mode_digit(const SolverConfig *cc, int j) { int m = cc->j; for (int t = 0; t < j; t++) m /= 3; return m % 3; }

static int det26(const K4Layer *L) { int d = (L->a * L->d - L->b * L->c) % 26; return d < 0 ? d + 26 : d; }
static bool hill_ok(const K4Layer *L) { int d = det26(L); return (d & 1) && d != 13; }

// Build the layer array for config cc into L (structure + pins; free elements left for the seed).
static void layers_for_config(const K4Scratch *a, const SolverConfig *cc, K4Layer L[]) {
    for (int j = 0; j < a->nl; j++) {
        K4Layer *y = &L[j];
        unsigned pm = a->pinmask[j];
        *y = a->pin[j];
        int k = y->kind;
        if (!(pm & PF_MODE)) y->mode = mode_digit(cc, j);
        if (!(pm & PF_WIDTH)) y->width = cc->period;
        if (k == K4L_ROUTE) {
            if (j == a->route_layer) {
                int code = cc->aux[0];
                if (!(pm & PF_WIDTH)) y->width = (code / 100) % 100;
                if (!(pm & PF_ROUTE)) y->route = (code % 100) / 2;
                if (!(pm & PF_INV)) y->inverse = code % 2;
                if (!(pm & PF_OFFSET)) y->offset = code / 10000;
            } else {
                if (!(pm & PF_ROUTE)) y->route = 0;              // cols_down
                if (!(pm & PF_INV)) y->inverse = a->fixed_route_inv;
            }
        }
        if (k == K4L_TABLEAU) { if (!(pm & PF_START)) y->start = 0; if (!(pm & PF_ACROSS)) y->across = 0; }
        if (k == K4L_INTERRUPTED) {
            y->flags = 0;
            if (cc->aux[1] > 0) { y->letter = (cc->aux[1] - 1) % 26; y->on_ct = (cc->aux[1] - 1) / 26; }
            else if (cc->aux[1] == -1) { y->on_ct = 0; if (!(pm & PF_LETTER)) y->flags |= K4L_F_LETTER_FREE; }
            else { if (!(pm & PF_LETTER)) y->flags |= K4L_F_LETTER_FREE; if (!(pm & PF_ON)) y->flags |= K4L_F_ON_FREE; }
        }
        if (k == K4L_AUTOKEY && !y->left) y->leftcol = -1;
        y->nkw = layer_kwlen(a, cc, j);
    }
}

// ---------------------------------------------------------------- engine hooks
static int k4_enumerate(const SolverCtx *ctx, SolverConfig *out, int cap) {
    const K4Scratch *a = (const K4Scratch *) ctx->model_scratch;
    int c = 0;
    for (int i = 0; i < a->nconf && c < cap; i++) out[c++] = a->conf[i];
    return c;
}

static int free_weight(const K4Scratch *a, const K4Layer *y, int j, int *wa, int *wk, int *wi) {
    unsigned pm = a->pinmask[j];
    int k = y->kind;
    *wa = (kind_has_alph(k) && !(pm & PF_ALPH) && a->ncand != 1) ? (a->ncand > 1 ? 2 : 6) : 0;
    *wk = 0;
    // Derived keys: annealable only under the JOINT (676-pair) derivation, which overfits; a singly
    // derived key stays frozen (its letter moves only dilute the moves that matter, e.g. the primer).
    bool joint = a->derive >= 0 && a->derive2 >= 0 && a->derive2 < a->derive;
    bool frozen = (j == a->derive || j == a->derive2) && !joint && !a->mono;   // MTF: the image IoC corrects the derivation
    if (!(pm & PF_KW) && !frozen) {
        if (k == K4L_COLUMNAR || k == K4L_COLWRITE) *wk = y->nkw > 1 ? y->nkw : 0;
        else if (kind_has_kw(k)) *wk = y->nkw;
    }
    int ni = 0;
    if (k == K4L_TABLEAU && !(pm & PF_DOWN)) ni++;
    if (k == K4L_FRAC) { if (!(pm & PF_SHAPE)) ni++; if (!(pm & PF_SHIFT) && y->width > 2) ni++; }
    if (k == K4L_VHILL && j != a->derive_hill) { if (!(pm & PF_MATRIX)) ni += 4; if (!(pm & PF_TAIL)) ni++; }
    if (k == K4L_VSLIDEGAP && !(pm & PF_GAP)) ni++;
    if (k == K4L_AUTOKEY && y->left && !(pm & PF_LEFTCOL) && y->nkw > 2) ni++;
    if (k == K4L_INTERRUPTED) { if (y->flags & K4L_F_LETTER_FREE) ni += 2; if (y->flags & K4L_F_ON_FREE) ni++; }
    *wi = ni;
    return *wa + *wk + *wi;
}

static int k4_key_len(const SolverCtx *ctx, const SolverConfig *cc) {
    const K4Scratch *a = (const K4Scratch *) ctx->model_scratch;
    K4Layer L[K4L_MAXLAYERS];
    layers_for_config(a, cc, L);
    int tot = 0, wa, wk, wi;
    for (int j = 0; j < a->nl; j++) tot += free_weight(a, &L[j], j, &wa, &wk, &wi);
    return tot > 0 ? 1 : 0;                                       // nothing free => SWEEP decrypt
}

static void rand_int_param(K4Layer *y, unsigned pm, int which) {
    // which indexes the free small ints in free_weight's order
    int k = y->kind, t = 0;
#define SLOT(cond, ...) do { if (cond) { if (t == which) { __VA_ARGS__; return; } t++; } } while (0)
    SLOT(k == K4L_TABLEAU && !(pm & PF_DOWN), y->down = rand_int(0, 26));
    SLOT(k == K4L_FRAC && !(pm & PF_SHAPE), y->shape13x2 ^= 1);
    SLOT(k == K4L_FRAC && !(pm & PF_SHIFT) && y->width > 2, y->shift = 1 + rand_int(0, y->width - 1));
    for (int e = 0; e < 4; e++)
        SLOT(k == K4L_VHILL && !(pm & PF_MATRIX), {
            int *m = e == 0 ? &y->a : e == 1 ? &y->b : e == 2 ? &y->c : &y->d, old = *m;
            for (int tries = 0; tries < 64; tries++) { *m = rand_int(0, 26); if (*m != old && hill_ok(y)) break; }
            if (!hill_ok(y)) *m = old;
        });
    SLOT(k == K4L_VHILL && !(pm & PF_TAIL), y->tail = rand_int(0, 26));
    SLOT(k == K4L_VSLIDEGAP && !(pm & PF_GAP), y->gap = 2 + rand_int(0, 3));
    SLOT(k == K4L_AUTOKEY && y->left && !(pm & PF_LEFTCOL) && y->nkw > 2, y->leftcol = 1 + rand_int(0, y->nkw - 1));
    SLOT(k == K4L_INTERRUPTED && (y->flags & K4L_F_LETTER_FREE), y->letter = rand_int(0, 26));
    SLOT(k == K4L_INTERRUPTED && (y->flags & K4L_F_LETTER_FREE), y->letter = rand_int(0, 26));
    SLOT(k == K4L_INTERRUPTED && (y->flags & K4L_F_ON_FREE), y->on_ct ^= 1);
#undef SLOT
}

static void k4_seed(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st) {
    const K4Scratch *a = (const K4Scratch *) ctx->model_scratch;
    K4Layer L[K4L_MAXLAYERS];
    layers_for_config(a, cc, L);
    for (int j = 0; j < a->nl; j++) {
        K4Layer *y = &L[j];
        unsigned pm = a->pinmask[j];
        int k = y->kind;
        if (kind_has_alph(k) && !(pm & PF_ALPH)) {
            if (a->ncand > 0) { int q = rand_int(0, a->ncand); memcpy(y->alph, a->cand[q], sizeof y->alph); y->kalen = a->cand_k[q]; }
            else { y->kalen = frand() < 0.5 ? 0 : 1 + rand_int(0, 8); ka_random(y->alph, 26, y->kalen); }
        }
        if (!(pm & PF_KW)) {
            if (k == K4L_COLUMNAR || k == K4L_COLWRITE) {
                for (int i = 0; i < y->nkw; i++) y->kw[i] = i;
                for (int i = y->nkw - 1; i > 0; i--) { int r = rand_int(0, i + 1), t = y->kw[i]; y->kw[i] = y->kw[r]; y->kw[r] = t; }
            } else for (int i = 0; i < y->nkw; i++) y->kw[i] = rand_int(0, 26);
        }
        int wa, wk, wi;
        free_weight(a, y, j, &wa, &wk, &wi);
        for (int t = 0; t < wi; t++) rand_int_param(y, pm, t);
        if (k == K4L_VHILL && !(pm & PF_MATRIX))
            do { y->a = rand_int(0, 26); y->b = rand_int(0, 26); y->c = rand_int(0, 26); y->d = rand_int(0, 26); } while (!hill_ok(y));
        if (k == K4L_VSLIDEGAP && !(pm & PF_GAP) && y->gap < 2) y->gap = 2;
        if (k == K4L_FRAC && (y->shift < 1 || (y->width > 1 && y->shift >= y->width))) y->shift = 1;
    }
    memcpy(st->key, L, sizeof(K4Layer) * (size_t) a->nl);
    st->key_len = 0;
    st->aux[7] = 0;                                               // derive on the first evaluation
}

static void k4_perturb(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, bool *fp) {
    (void) cc; (void) fp;
    const K4Scratch *a = (const K4Scratch *) ctx->model_scratch;
    K4Layer L[K4L_MAXLAYERS];
    memcpy(L, st->key, sizeof(K4Layer) * (size_t) a->nl);
    int W[K4L_MAXLAYERS][3], tot = 0;
    for (int j = 0; j < a->nl; j++) tot += free_weight(a, &L[j], j, &W[j][0], &W[j][1], &W[j][2]);
    if (tot <= 0) return;
    int r = rand_int(0, tot);
    for (int j = 0; j < a->nl; j++) for (int e = 0; e < 3; e++) {
        if (r >= W[j][e]) { r -= W[j][e]; continue; }
        K4Layer *y = &L[j];
        // A letter move on a DERIVED key is evaluated as is (the n-gram corrects the monogram
        // derivation's per-column mistakes); every other move re-derives.
        st->aux[7] = (e == 1 && (j == a->derive || j == a->derive2 || j == a->derive_int)) ? 1 : 0;
        if (e == 0) {
            if (a->ncand > 1) {                                    // jump to another candidate alphabet
                int q;
                do { q = rand_int(0, a->ncand); } while (!memcmp(a->cand[q], y->alph, sizeof y->alph) && a->ncand > 1 && frand() < 0.99);
                memcpy(y->alph, a->cand[q], sizeof y->alph); y->kalen = a->cand_k[q];
            } else if (a->ncand == 0) ka_perturb(y->alph, 26, &y->kalen, 0, K4_KAMAX);
        }
        else if (e == 1) {
            if (y->kind == K4L_COLUMNAR || y->kind == K4L_COLWRITE) {
                // swap / reversal / cyclic rotation / segment move: a rotated column order (with the
                // key letters rotated to match) is a deep local optimum that swaps cannot leave.
                int p = rand_int(0, y->nkw), q = rand_int(0, y->nkw), K = y->nkw, tmp[K4L_MAXSTR];
                double u = frand();
                if (u < 0.55) { int t = y->kw[p]; y->kw[p] = y->kw[q]; y->kw[q] = t; }
                else if (u < 0.70) { if (p > q) { int t = p; p = q; q = t; } while (p < q) { int t = y->kw[p]; y->kw[p++] = y->kw[q]; y->kw[q--] = t; } }
                else if (u < 0.78) { int sft = 1 + rand_int(0, K - 1); for (int i = 0; i < K; i++) tmp[i] = y->kw[(i + sft) % K]; memcpy(y->kw, tmp, sizeof(int) * (size_t) K); }
                else if (u < 0.85) {
                    // rotate the column POSITIONS; a W-long repeating key acting on this layer's
                    // output columns rotates with them (the joint (order, key) equivalence).
                    int sft = 1 + rand_int(0, K - 1);
                    for (int i = 0; i < K; i++) y->kw[i] = (y->kw[i] + sft) % K;
                    for (int t = 0; t < a->nl; t++) {
                        K4Layer *z = &L[t];
                        if (t == j || z->kind != K4L_PERIODIC || z->nkw != K || (a->pinmask[t] & PF_KW)) continue;
                        for (int i = 0; i < K; i++) tmp[(i + sft) % K] = z->kw[i];
                        memcpy(z->kw, tmp, sizeof(int) * (size_t) K);
                    }
                }
                else {
                    int len = 1 + rand_int(0, K - 1), from = rand_int(0, K - len + 1), m = 0;
                    int rest[K4L_MAXSTR], nr = 0;
                    for (int i = 0; i < K; i++) if (i < from || i >= from + len) rest[nr++] = y->kw[i];
                    int to = rand_int(0, nr + 1);
                    for (int i = 0; i < to; i++) tmp[m++] = rest[i];
                    for (int i = 0; i < len; i++) tmp[m++] = y->kw[from + i];
                    for (int i = to; i < nr; i++) tmp[m++] = rest[i];
                    memcpy(y->kw, tmp, sizeof(int) * (size_t) K);
                }
            } else {
                int p = rand_int(0, y->nkw), old = y->kw[p], nv;
                do { nv = rand_int(0, 26); } while (nv == old);
                y->kw[p] = nv;
            }
        } else rand_int_param(y, a->pinmask[j], rand_int(0, W[j][2]));
        memcpy(st->key, L, sizeof(K4Layer) * (size_t) a->nl);
        return;
    }
}

static void k4_copy(const SolverConfig *cc, const SolverState *src, SolverState *dst) {
    (void) cc;
    memcpy(dst->key, src->key, sizeof(K4Layer) * K4L_MAXLAYERS);
    dst->key_len = 0;
    dst->aux[7] = src->aux[7];
}

// Per-column derivation of the repeating key of layer `derive` (see solve_k4like): decrypt the
// outer layers once, then the inner layers 26 times with a CONSTANT key v -- column separability
// makes y_v's column r exactly what key letter v at column r would give -- and pick each column's
// v by monogram fit. The plaintext is assembled from the chosen y_v columns (no extra decrypt).
static void derive_decrypt(const K4Scratch *a, int j, K4Layer L[], const int *cipher, int n, int *out) {
    int lo = a->mono ? 1 : 0;                                     // mono: stop above the MTF layer
    const double *tab = a->mono ? a->logidx : a->logmono;
    static _Thread_local int x[MAX_CIPHER_LENGTH], t2[MAX_CIPHER_LENGTH], Y[26][MAX_CIPHER_LENGTH];
    int P = L[j].nkw;
    memcpy(x, cipher, sizeof(int) * (size_t) n);
    for (int t = a->nl - 1; t > j; t--) { k4l_layer_run(&L[t], x, n, t2, 1); memcpy(x, t2, sizeof(int) * (size_t) n); }
    K4Layer y = L[j];
    for (int v = 0; v < 26; v++) {
        for (int r = 0; r < P; r++) y.kw[r] = L[j].alph[v];          // key LETTER whose index is v
        k4l_layer_run(&y, x, n, Y[v], 1);
        for (int t = j - 1; t >= lo; t--) { k4l_layer_run(&L[t], Y[v], n, t2, 1); memcpy(Y[v], t2, sizeof(int) * (size_t) n); }
    }
    for (int r = 0; r < P; r++) {
        double best = -1e300; int bv = 0;
        for (int v = 0; v < 26; v++) {
            double sc = 0;
            for (int i = r; i < n; i += P) sc += tab[Y[v][i]];
            if (sc > best) { best = sc; bv = v; }
        }
        L[j].kw[r] = L[j].alph[bv];
        for (int i = r; i < n; i += P) out[i] = Y[bv][i];
    }
}

// JOINT per-column derivation of the repeating key (layer jk) and the plaintext-autokey primer
// (layer jp < jk): column r of the plaintext depends on the pair (key[r], primer[r]) only, so try
// all 676 constant pairs and keep each column's best -- exact where the alternation is not (from a
// wrong primer the alternation locks each column into a wrong (key, primer) fixed point).
static void derive_joint(const K4Scratch *a, int jk, int jp, K4Layer L[], const int *cipher, int n, int *out) {
    static _Thread_local int x[MAX_CIPHER_LENGTH], t2[MAX_CIPHER_LENGTH], z[MAX_CIPHER_LENGTH], yv[MAX_CIPHER_LENGTH];
    int P = L[jk].nkw, Q = L[jp].nkw;
    if (P != Q || P < 1) { derive_decrypt(a, jk, L, cipher, n, out); return; }
    memcpy(x, cipher, sizeof(int) * (size_t) n);
    for (int t = a->nl - 1; t > jk; t--) { k4l_layer_run(&L[t], x, n, t2, 1); memcpy(x, t2, sizeof(int) * (size_t) n); }
    double best[K4L_MAXSTR]; int bu[K4L_MAXSTR], bv[K4L_MAXSTR];
    for (int r = 0; r < P; r++) { best[r] = -1e300; bu[r] = bv[r] = 0; }
    K4Layer yk = L[jk], yp = L[jp];
    for (int v = 0; v < 26; v++) {
        for (int r = 0; r < P; r++) yk.kw[r] = L[jk].alph[v];
        k4l_layer_run(&yk, x, n, z, 1);
        for (int t = jk - 1; t > jp; t--) { k4l_layer_run(&L[t], z, n, t2, 1); memcpy(z, t2, sizeof(int) * (size_t) n); }
        for (int u = 0; u < 26; u++) {
            for (int r = 0; r < Q; r++) yp.kw[r] = L[jp].alph[u];
            k4l_layer_run(&yp, z, n, yv, 1);
            for (int t = jp - 1; t >= 0; t--) { k4l_layer_run(&L[t], yv, n, t2, 1); memcpy(yv, t2, sizeof(int) * (size_t) n); }
            for (int r = 0; r < P; r++) {
                double sc = 0;
                for (int i = r; i < n; i += P) sc += a->logmono[yv[i]];
                if (sc > best[r]) { best[r] = sc; bu[r] = u; bv[r] = v; for (int i = r; i < n; i += P) out[i] = yv[i]; }
            }
        }
    }
    for (int r = 0; r < P; r++) { L[jk].kw[r] = L[jk].alph[bv[r]]; L[jp].kw[r] = L[jp].alph[bu[r]]; }
}

static const int HILL_INV26[26] = { 0,1,0,9,0,21,0,15,0,3,0,19,0,0,0,7,0,23,0,11,0,5,0,17,0,25 };

// Vertical-pair Hill (layer j; every layer below it a pure transposition, so letter statistics are
// unaffected): the decryption matrix's top row (ia, ib) alone fixes every top letter and (ic, id)
// every bottom letter -- derive each row by monogram fit over its 676 pairs (the hill-quag row
// decoupling), keep the best INVERTIBLE combination of the top candidates, and the tail shift.
static void derive_vhill(const K4Scratch *a, int j, K4Layer L[], const int *cipher, int n, const SolverCtx *ctx) {
    static _Thread_local int x[MAX_CIPHER_LENGTH], t2[MAX_CIPHER_LENGTH];
    memcpy(x, cipher, sizeof(int) * (size_t) n);
    for (int t = a->nl - 1; t > j; t--) { k4l_layer_run(&L[t], x, n, t2, 1); memcpy(x, t2, sizeof(int) * (size_t) n); }
    int w = L[j].width > 0 ? L[j].width : 1;
    double top[676], bot[676], tl[26];
    for (int q = 0; q < 676; q++) top[q] = bot[q] = 0;
    for (int s = 0; s < 26; s++) tl[s] = 0;
    for (int i = 0; i < n; i++) {
        if ((i / w) % 2) continue;
        if (i + w < n) {
            int u = x[i], v = x[i + w];
            for (int p = 0; p < 26; p++) for (int q = 0; q < 26; q++) {
                int l = (p * u + q * v) % 26;
                top[p * 26 + q] += a->logmono[l];
                bot[p * 26 + q] += a->logmono[l];
            }
        } else for (int s = 0; s < 26; s++) tl[s] += a->logmono[(x[i] - s + 26) % 26];
    }
    // top and bottom rows share the same score table (each row's letters are (p*u + q*v)): take
    // the best invertible pair of DISTINCT rows among the 12 best rows.
    int idx[676];
    for (int q = 0; q < 676; q++) idx[q] = q;
    for (int i = 0; i < 12; i++) for (int k = i + 1; k < 676; k++) if (top[idx[k]] > top[idx[i]]) { int t = idx[i]; idx[i] = idx[k]; idx[k] = t; }
    int bs = 0; for (int s = 1; s < 26; s++) if (tl[s] > tl[bs]) bs = s;
    L[j].tail = bs;
    // The two rows are interchangeable for the monogram statistic (swapping them swaps each pair's
    // letters), so the best few invertible (top, bottom) pairs -- both orders -- go to the n-gram.
    typedef struct { double s; int r1, r2; } HC;
    HC hc[8]; int nh = 0;
    for (int i = 0; i < 12; i++) for (int k = 0; k < 12; k++) {
        if (i == k) continue;
        int r1 = idx[i], r2 = idx[k];
        int det = ((r1 / 26) * (r2 % 26) - (r1 % 26) * (r2 / 26)) % 26; if (det < 0) det += 26;
        if (!(det & 1) || det == 13) continue;
        double sc = top[r1] + bot[r2];
        int pos = nh < 8 ? nh++ : 7;
        if (pos == 7 && nh == 8 && sc <= hc[7].s) continue;
        hc[pos].s = sc; hc[pos].r1 = r1; hc[pos].r2 = r2;
        for (int q = pos; q > 0 && hc[q].s > hc[q - 1].s; q--) { HC t = hc[q]; hc[q] = hc[q - 1]; hc[q - 1] = t; }
    }
    double best = -1e300; K4Layer keep = L[j];
    static _Thread_local int dec[MAX_CIPHER_LENGTH];
    for (int h = 0; h < nh; h++) {
        int ia = hc[h].r1 / 26, ib = hc[h].r1 % 26, ic = hc[h].r2 / 26, id = hc[h].r2 % 26;
        int det = ((ia * id - ib * ic) % 26 + 26) % 26, di = HILL_INV26[det];
        L[j].a = (id * di) % 26; L[j].b = ((26 - ib) * di) % 26; L[j].c = ((26 - ic) * di) % 26; L[j].d = (ia * di) % 26;
        k4l_decrypt(L, a->nl, cipher, n, dec);
        double sc = ngram_score(dec, n, ctx->shared->ngram_data, ctx->cfg->ngram_size);
        if (sc > best) { best = sc; keep = L[j]; }
    }
    L[j] = keep;
}

// Interrupted repeating key (single layer): the key position restarts after each interrupting
// letter, so each key letter keys a CLASS of positions -- exact from the ciphertext when the
// ciphertext is watched; when the plaintext is watched the classes come from the current decrypt
// (one fixed-point pass; the anneal refines). Each class's letter by monogram fit.
static void derive_interrupted(const K4Scratch *a, int j, K4Layer L[], const int *cipher, int n, bool fresh) {
    static _Thread_local int p[MAX_CIPHER_LENGTH], cls[MAX_CIPHER_LENGTH];
    K4Layer *y = &L[j];
    int P = y->nkw, inv[26];
    if (P < 1) return;
    for (int i = 0; i < 26; i++) inv[y->alph[i]] = i;
    // Plaintext watched: the reset positions come from the decrypt under the CURRENT key (the state
    // carries the previous evaluation's derived key, so the fixed point converges across the
    // anneal); a FRESH key starts from no interrupts (classes i mod P).
    for (int pass = 0; pass < (y->on_ct ? 1 : 3); pass++) {
    int pos = 0, il = y->letter;
    if (!y->on_ct && pass == 0 && fresh) for (int i = 0; i < n; i++) cls[i] = i % P;
    else {
        if (!y->on_ct) k4l_layer_run(y, cipher, n, p, 1);
        for (int i = 0; i < n; i++) {
            if (i > 0) pos = ((y->on_ct ? cipher[i - 1] : p[i - 1]) == il) ? 0 : pos + 1;
            cls[i] = pos % P;
        }
    }
    double sc[K4L_MAXSTR][26];
    for (int r = 0; r < P; r++) for (int v = 0; v < 26; v++) sc[r][v] = 0;
    for (int i = 0; i < n; i++) {
        int x = inv[cipher[i]];
        for (int v = 0; v < 26; v++) {
            int pi = y->mode == 1 ? (v - x + 26) % 26 : y->mode == 2 ? (x + v) % 26 : (x - v + 26) % 26;
            sc[cls[i]][v] += a->logmono[y->alph[pi]];
        }
    }
    for (int r = 0; r < P; r++) { int bv = 0; for (int v = 1; v < 26; v++) if (sc[r][v] > sc[r][bv]) bv = v; y->kw[r] = y->alph[bv]; }
    }
}

static void k4_decrypt_hook(const SolverCtx *ctx, const SolverConfig *cc, SolverState *st, int *out, double *score_adjust) {
    const K4Scratch *a = (const K4Scratch *) ctx->model_scratch;
    K4Layer L[K4L_MAXLAYERS];
    memcpy(L, st->key, sizeof(K4Layer) * (size_t) a->nl);
    if (a->mono) {
        // Stage 1 of the MTF two-stage solve: out = the INTERMEDIATE above the MTF layer (its index
        // stream, independent of the unknown starting list), scored by the MTF-index log-likelihood.
        int n = ctx->cipher_len;
        if (a->derive >= 0 && st->aux[7] == 0) {
            derive_decrypt(a, a->derive, L, ctx->cipher, n, out);
            memcpy(st->key, L, sizeof(K4Layer) * (size_t) a->nl);
        } else {
            static _Thread_local int t2[MAX_CIPHER_LENGTH];
            memcpy(out, ctx->cipher, sizeof(int) * (size_t) n);
            for (int t = a->nl - 1; t >= 1; t--) { k4l_layer_run(&L[t], out, n, t2, 1); memcpy(out, t2, sizeof(int) * (size_t) n); }
        }
        double s = 0;
        for (int i = 0; i < n; i++) s += a->logidx[out[i]];
        // + the mono/digram IoC of the straight-list image: one wrong outer column corrupts the MTF
        // list from then on, which the index likelihood barely sees but the image's IoC does.
        static _Thread_local int img[MAX_CIPHER_LENGTH], h2[676];
        K4Layer y0 = L[0];
        y0.width = cc->period;
        k4l_layer_run(&y0, out, n, img, 1);
        int h1[26] = {0};
        memset(h2, 0, sizeof h2);
        for (int i = 0; i < n; i++) { h1[img[i]]++; if (i) h2[img[i - 1] * 26 + img[i]]++; }
        double s1 = 0, s2 = 0;
        for (int c = 0; c < 26; c++) s1 += (double) h1[c] * (h1[c] - 1);
        for (int c = 0; c < 676; c++) s2 += (double) h2[c] * (h2[c] - 1);
        double i1 = n > 1 ? s1 / ((double) n * (n - 1)) : 0, i2 = n > 2 ? s2 / ((double) (n - 1) * (n - 2)) : 0;
        *score_adjust = (n ? s / n : 0) + 10.0 * i1 + 100.0 * i2;
        return;
    }
    if ((a->derive_hill >= 0 || a->derive_int >= 0) && st->aux[7] == 0) {
        if (a->derive_hill >= 0) derive_vhill(a, a->derive_hill, L, ctx->cipher, ctx->cipher_len, ctx);
        if (a->derive_int >= 0) derive_interrupted(a, a->derive_int, L, ctx->cipher, ctx->cipher_len, false);
        memcpy(st->key, L, sizeof(K4Layer) * (size_t) a->nl);
    }
    if ((a->derive >= 0 || a->derive2 >= 0) && st->aux[7] == 0) {
        if (a->derive >= 0 && a->derive2 >= 0 && a->derive2 < a->derive)
            derive_joint(a, a->derive, a->derive2, L, ctx->cipher, ctx->cipher_len, out);
        else if (a->derive >= 0) derive_decrypt(a, a->derive, L, ctx->cipher, ctx->cipher_len, out);
        else derive_decrypt(a, a->derive2, L, ctx->cipher, ctx->cipher_len, out);
        memcpy(st->key, L, sizeof(K4Layer) * (size_t) a->nl);      // the report shows the derived key
    } else k4l_decrypt(L, a->nl, ctx->cipher, ctx->cipher_len, out);
    *score_adjust = 0.0;
}

// ---------------------------------------------------------------- key formatting
static void alph_str(const K4Layer *y, char *out) {
    bool straight = true;
    for (int i = 0; i < 26; i++) if (y->alph[i] != i) straight = false;
    if (straight) { out[0] = 0; return; }
    int k = y->kalen > 0 ? y->kalen : 26;
    for (int i = 0; i < k; i++) out[i] = (char) ('A' + y->alph[i]);
    out[k] = 0;
}

static void kw_str(const K4Layer *y, char *out) {
    if (y->kind == K4L_COLUMNAR || y->kind == K4L_COLWRITE) {     // order -> rank letters
        for (int jj = 0; jj < y->nkw; jj++) out[y->kw[jj]] = (char) ('A' + jj);
    } else for (int i = 0; i < y->nkw; i++) out[i] = (char) ('A' + y->kw[i]);
    out[y->nkw] = 0;
}

static void format_key(const K4Scratch *a, const K4Layer L[], char sep_matrix, char *buf, size_t cap) {
    static const char *MODES[3] = { "vig", "beau", "var" };
    size_t o = 0;
    buf[0] = 0;
#define ADD(...) do { if (o < cap) o += (size_t) snprintf(buf + o, cap - o, __VA_ARGS__); } while (0)
    for (int j = 0; j < a->nl; j++) {
        const K4Layer *y = &L[j];
        char al[40], kw[K4L_MAXSTR + 1];
        alph_str(y, al); kw_str(y, kw);
        int s = j + 1;
        switch (y->kind) {
        case K4L_AUTOKEY: case K4L_AUTOKEY2:
            ADD("s%d_primer=%s s%d_alph=%s s%d_mode=%s ", s, kw, s, al, s, MODES[y->mode]);
            if (y->kind == K4L_AUTOKEY && y->left) ADD("s%d_leftCol=%d ", s, y->leftcol + 1);
            break;
        case K4L_PERIODIC: ADD("s%d_keyword=%s s%d_alph=%s s%d_mode=%s ", s, kw, s, al, s, MODES[y->mode]); break;
        case K4L_ROUTE: ADD("s%d_width=%d s%d_offset=%d s%d_route=%s s%d_direction=%s ", s, y->width, s, y->offset, s, k4l_route_name(y->route), s, y->inverse ? "write" : "read"); break;
        case K4L_COLUMNAR: case K4L_COLWRITE: ADD("s%d_keyword=%s ", s, kw); break;
        case K4L_TABLEAU: ADD("s%d_width=%d s%d_start=%d s%d_across=%d s%d_down=%d s%d_alph=%s s%d_mode=%s ", s, y->width, s, y->start, s, y->across, s, y->down, s, al, s, MODES[y->mode]); break;
        case K4L_FRAC: ADD("s%d_alph=%s s%d_shape=%s s%d_width=%d s%d_shift=%d ", s, al, s, y->shape13x2 ? "13x2" : "2x13", s, y->width, s, y->shift); break;
        case K4L_VHILL: ADD("s%d_width=%d s%d_matrix=%d%c%d%c%d%c%d s%d_tail=%d ", s, y->width, s, y->a, sep_matrix, y->b, sep_matrix, y->c, sep_matrix, y->d, s, y->tail); break;
        case K4L_VSLIDE: ADD("s%d_width=%d s%d_keyword=%s s%d_alph=%s ", s, y->width, s, kw, s, al); break;
        case K4L_VSLIDEGAP: ADD("s%d_width=%d s%d_gap=%d s%d_keyword=%s s%d_alph=%s ", s, y->width, s, y->gap, s, kw, s, al); break;
        case K4L_HSLIDE: ADD("s%d_keyword=%s s%d_alph=%s ", s, kw, s, al); break;
        case K4L_INTERRUPTED: ADD("s%d_keyword=%s s%d_letter=%c s%d_on=%s s%d_alph=%s s%d_mode=%s ", s, kw, s, 'A' + y->letter, s, y->on_ct ? "ct" : "pt", s, al, s, MODES[y->mode]); break;
        case K4L_MTF: case K4L_MTB: ADD("s%d_keyword=%s ", s, al); break;
        case K4L_COLMTF: ADD("s%d_width=%d s%d_keyword=%s ", s, y->width, s, al); break;
        }
    }
#undef ADD
    if (o > 0 && o <= cap && buf[o - 1] == ' ') buf[o - 1] = 0;
}

static void k4_report(const SolverCtx *ctx, const SolverConfig *cc, const SolverState *st, double score, int *decrypted) {
    const K4Scratch *a = (const K4Scratch *) ctx->model_scratch;
    ColossusConfig *cfg = ctx->cfg;
    int n = ctx->cipher_len;
    K4Layer L[K4L_MAXLAYERS];
    memcpy(L, st->key, sizeof(K4Layer) * (size_t) a->nl);
    static _Thread_local char key_h[2048], key_c[2048], pts[MAX_CIPHER_LENGTH + 1];
    format_key(a, L, ',', key_h, sizeof key_h);
    format_key(a, L, '/', key_c, sizeof key_c);
    int n_words = 0;
    for (int i = 0; i < n; i++) pts[i] = index_to_char(decrypted[i]);
    pts[n] = '\0';
    if (cfg->dictionary_present && ctx->shared->dict != NULL)
        n_words = find_dictionary_words(pts, ctx->shared->dict, ctx->shared->n_dict_words, ctx->shared->max_dict_word_len);
    printf("\nResult Score: %.2f | Words: %d | %s | %s\n", score, n_words, a->S->id, key_h);
    print_text(ctx->cipher, n);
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
        ctx->result->cycleword_len = cc->period;                 // grid width W (MTF stage 2 needs it)
        vec_copy(decrypted, ctx->result->decrypted, n);
        ctx->result->decrypted_len = n;
    }
    if (cfg->dictionary_present) printf(">>> %.2f, %d, %d, %s, %s, ", score, n_words, cfg->cipher_type, a->S->id, key_c);
    else printf(">>> %.2f, %d, %s, %s, ", score, cfg->cipher_type, a->S->id, key_c);
    printf("%s, ", cfg->batch_present ? "BATCH" : cfg->ciphertext_file);
    print_text(ctx->cipher, n);
    printf(", ");
    print_text(decrypted, n);
    printf("\n");
}

static const CipherModel K4LIKE_MODEL = {
    .name = "k4like", .shape = SHAPE_ANNEAL, .needs_hist = false,
    .enumerate_configs = k4_enumerate, .key_len = k4_key_len,
    .seed = k4_seed, .perturb = k4_perturb, .copy_state = k4_copy,
    .decrypt = k4_decrypt_hook, .report = k4_report,
};

// ---------------------------------------------------------------- config enumeration + screens
typedef struct { double s; SolverConfig c; } Ranked;
static int cmp_ranked(const void *x, const void *y) {
    double a = ((const Ranked *) x)->s, b = ((const Ranked *) y)->s;
    return a < b ? 1 : a > b ? -1 : 0;
}

static void push_conf(K4Scratch *a, SolverConfig c) { if (a->nconf < K4_MAXCONF) a->conf[a->nconf++] = c; }

// All mode tuples (packed base 3) honoring pins.
static int mode_tuples(const K4Scratch *a, int out[], int cap) {
    int n = 1; out[0] = 0;
    int mult = 1;
    for (int j = 0; j < a->nl; j++) {
        int nm = (a->pinmask[j] & PF_MODE) ? 1 : n_modes(a->S->kinds[j]);
        int m0 = (a->pinmask[j] & PF_MODE) ? a->pin[j].mode : 0;
        int nn = 0, tmp[64];
        for (int t = 0; t < n; t++) for (int m = 0; m < nm && nn < 64; m++) tmp[nn++] = out[t] + (m0 + m) * mult;
        n = nn < cap ? nn : cap;
        memcpy(out, tmp, sizeof(int) * (size_t) n);
        mult *= 3;
    }
    return n;
}

static double columnar_ioc(const int *x, int n, int L) {
    double tot = 0; int cols = 0;
    for (int r = 0; r < L; r++) {
        int h[26] = {0}, m = 0;
        for (int i = r; i < n; i += L) { h[x[i]]++; m++; }
        if (m < 2) continue;
        double s = 0; for (int c = 0; c < 26; c++) s += (double) h[c] * (h[c] - 1);
        tot += s / ((double) m * (m - 1)); cols++;
    }
    return cols ? tot / cols : 0;
}

static void build_configs(K4Scratch *a, const int *cipher, int n, ColossusConfig *cfg, SharedData *shared) {
    int modes[64], nmodes = mode_tuples(a, modes, 64);
    int wlo = a->wmin, whi = a->wmax;
    if (!scheme_uses_w(a)) wlo = whi = 0;
    int llo = 0, lhi = 0;
    if (a->freelen_layer >= 0 && !(a->pinmask[a->freelen_layer] & PF_KW)) { llo = a->lmin; lhi = a->lmax; }
    a->nconf = 0;
    if (a->int_screened) {
        // Interrupted key: one derived evaluation per (W, rule, letter, watch) under each candidate
        // alphabet (straight without -k4alphs); keep the best 32 cells.
        static Ranked R[K4_MAXCONF * 4];
        static int dec[MAX_CIPHER_LENGTH];
        int nr = 0, j = a->derive_int;
        // (ciphertext watched only: the reset positions are then known exactly; with the plaintext
        // watched a from-scratch fixed point does not converge, so those get one config per (W,
        // rule) below with the letter annealed.)
        for (int W = wlo; W <= whi; W++) for (int m = 0; m < nmodes; m++) for (int on = 1; on < 2; on++) for (int let = 0; let < 26; let++) {
            if ((a->pinmask[j] & PF_ON) && on != a->pin[j].on_ct) continue;
            if ((a->pinmask[j] & PF_LETTER) && let != a->pin[j].letter) continue;
            if (nr >= K4_MAXCONF * 4) break;
            SolverConfig c; memset(&c, 0, sizeof c);
            c.period = W; c.j = modes[m]; c.aux[1] = 1 + on * 26 + let;
            double best = -1e300;
            int nq = (a->ncand > 0 && !(a->pinmask[j] & PF_ALPH)) ? a->ncand : 1;
            for (int q = 0; q < nq; q++) {
                K4Layer Ls[K4L_MAXLAYERS];
                layers_for_config(a, &c, Ls);
                if (!(a->pinmask[j] & PF_ALPH)) {
                    if (a->ncand > 0) { memcpy(Ls[j].alph, a->cand[q], sizeof Ls[j].alph); Ls[j].kalen = a->cand_k[q]; }
                    else { for (int i = 0; i < 26; i++) Ls[j].alph[i] = i; Ls[j].kalen = 0; }
                }
                for (int i = 0; i < Ls[j].nkw; i++) Ls[j].kw[i] = Ls[j].alph[0];
                derive_interrupted(a, j, Ls, cipher, n, true);
                k4l_decrypt(Ls, a->nl, cipher, n, dec);
                double sc = ngram_score(dec, n, shared->ngram_data, cfg->ngram_size);
                if (sc > best) best = sc;
            }
            R[nr].s = best; R[nr].c = c; nr++;
        }
        qsort(R, (size_t) nr, sizeof R[0], cmp_ranked);
        int keep = nr < 32 ? nr : 32;
        printf("k4like: interrupting letter / watch screen over %d cells; keeping the top %d\n", nr, keep);
        for (int i = 0; i < keep; i++) {
            int code = R[i].c.aux[1] - 1;
            if (i < 8) printf("  #%-2d letter %c on %s  W=%d  score %.4f\n", i + 1, 'A' + code % 26, code / 26 ? "ct" : "pt", R[i].c.period, R[i].s);
            push_conf(a, R[i].c);
        }
        if (!(a->pinmask[j] & PF_ON) || !a->pin[j].on_ct)
            for (int W = wlo; W <= whi; W++) for (int m = 0; m < nmodes; m++) {
                SolverConfig c; memset(&c, 0, sizeof c);
                c.period = W; c.j = modes[m]; c.aux[1] = -1;
                push_conf(a, c);
            }
        return;
    }
    if (a->route_layer < 0 || (a->pinmask[a->route_layer] & (PF_WIDTH | PF_ROUTE | PF_INV)) == (PF_WIDTH | PF_ROUTE | PF_INV)) {
        int code = 0;
        if (a->route_layer >= 0) { const K4Layer *p = &a->pin[a->route_layer]; code = p->offset * 10000 + p->width * 100 + p->route * 2 + p->inverse; }
        for (int W = wlo; W <= whi; W++) for (int L = llo; L <= lhi; L++) for (int m = 0; m < nmodes; m++) {
            SolverConfig c; memset(&c, 0, sizeof c);
            c.period = W; c.k = L; c.j = modes[m]; c.aux[0] = code;
            push_conf(a, c);
        }
        return;
    }
    // Free route: screen the 220 route cells (honoring partial route pins).
    const K4Layer *rp = &a->pin[a->route_layer];
    unsigned pm = a->pinmask[a->route_layer];
    static Ranked R[K4_MAXCONF * 4];
    int nr = 0;
    static int buf[MAX_CIPHER_LENGTH], buf2[MAX_CIPHER_LENGTH];
    bool route_outer = (a->route_layer == a->nl - 1);               // decrypted first
    // Widths 4..14 at offset 0 (the generator's plain route) + the Kryptos layout, width 31 offset 27.
    for (int rwi = K4_RW_MIN; rwi <= K4_RW_MAX + 1; rwi++) for (int ro = 0; ro < K4_NROUTES; ro++) for (int inv = 0; inv < 2; inv++) {
        int rw = rwi <= K4_RW_MAX ? rwi : 31, off = rwi <= K4_RW_MAX ? 0 : 27;
        if ((pm & PF_OFFSET) && off != rp->offset) continue;
        if ((pm & PF_WIDTH) && rw != rp->width) continue;
        if ((pm & PF_ROUTE) && ro != rp->route) continue;
        if ((pm & PF_INV) && inv != rp->inverse) continue;
        K4Layer y = *rp; y.kind = K4L_ROUTE; y.width = rw; y.route = ro; y.inverse = inv; y.offset = off;
        int code = off * 10000 + rw * 100 + ro * 2 + inv;
        if (route_outer) {
            // q3_route: the un-routed text is a periodic Quagmire -> columnar IoC at each length.
            k4l_layer_run(&y, cipher, n, buf, 1);
            for (int W = wlo; W <= whi; W++) for (int L = llo; L <= lhi; L++) {
                if (nr >= K4_MAXCONF * 4) break;
                int per = L > 0 ? L : W;
                SolverConfig c; memset(&c, 0, sizeof c);
                c.period = W; c.k = L; c.j = 0; c.aux[0] = code;
                R[nr].s = per > 0 ? columnar_ioc(buf, n, per) : 0; R[nr].c = c; nr++;
            }
        } else {
            // route_ct_autokey: decrypt the inner layers with a zero primer (it keys row 0 only) under
            // each candidate alphabet (straight without -k4alphs), un-route, n-gram; best per cell.
            for (int W = wlo; W <= whi; W++) for (int m = 0; m < nmodes; m++) {
                if (nr >= K4_MAXCONF * 4) break;
                SolverConfig c; memset(&c, 0, sizeof c);
                c.period = W; c.k = llo; c.j = modes[m]; c.aux[0] = code;
                double best = -1e300;
                int nq = a->ncand > 0 ? a->ncand : 1;
                for (int q = 0; q < nq; q++) {
                    K4Layer Ls[K4L_MAXLAYERS];
                    layers_for_config(a, &c, Ls);
                    for (int j = 0; j < a->nl; j++) {
                        if (!(a->pinmask[j] & PF_ALPH)) {
                            if (a->ncand > 0) { memcpy(Ls[j].alph, a->cand[q], sizeof Ls[j].alph); Ls[j].kalen = a->cand_k[q]; }
                            else { for (int i = 0; i < 26; i++) Ls[j].alph[i] = i; Ls[j].kalen = 0; }
                        }
                        if (!(a->pinmask[j] & PF_KW)) for (int i = 0; i < Ls[j].nkw; i++) Ls[j].kw[i] = 0;
                    }
                    k4l_decrypt(Ls, a->nl, cipher, n, buf2);
                    double sc = ngram_score(buf2, n, shared->ngram_data, cfg->ngram_size);
                    if (sc > best) best = sc;
                }
                R[nr].s = best; R[nr].c = c; nr++;
            }
        }
    }
    qsort(R, (size_t) nr, sizeof R[0], cmp_ranked);
    int keep = nr < K4_ROUTE_KEEP ? nr : K4_ROUTE_KEEP;
    printf("k4like: route screen over %d (route, width, length%s) cells; keeping the top %d\n", nr, route_outer ? "" : ", rule", keep);
    for (int i = 0; i < keep; i++) {
        int code = R[i].c.aux[0];
        printf("  #%-2d %s width %d %s  W=%d L=%d  score %.4f\n", i + 1, k4l_route_name((code % 100) / 2), (code / 100) % 100, code % 2 ? "write" : "read", R[i].c.period, R[i].c.k, R[i].s);
        if (route_outer) { for (int m = 0; m < nmodes; m++) { SolverConfig c = R[i].c; c.j = modes[m]; push_conf(a, c); } }
        else push_conf(a, R[i].c);
    }
}

// ---------------------------------------------------------------- entry point
void solve_k4like(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {
    (void) ciphertext_str;
    if (g_alpha != ALPHABET_SIZE) { printf("\n\nERROR: k4like needs the 26-letter alphabet.\n\n"); return; }
    for (int i = 0; i < cipher_len; i++)
        if (cipher_indices[i] < 0 || cipher_indices[i] >= 26) {
            printf("\n\nERROR: k4like ciphertext must be solid letters (bad symbol at %d).\n\n", i);
            return;
        }
    if (cfg->k4_variant < 0 || cfg->k4_variant >= K4L_N_SCHEMES) {
        printf("\n\nERROR: k4like needs -k4variant <id>. Schemes:\n");
        for (int s = 0; s < K4L_N_SCHEMES; s++) printf("  %s\n", K4L_SCHEMES[s].id);
        return;
    }
    static K4Scratch a;
    memset(&a, 0, sizeof a);
    a.scheme = cfg->k4_variant;
    a.S = &K4L_SCHEMES[a.scheme];
    a.nl = a.S->nlayers;
    a.n = cipher_len;
    a.lag1 = !strncmp(a.S->id, "k4l_chain", 9);
    a.fixed_route_inv = strstr(a.S->id, "read") ? 0 : 1;
    a.route_layer = a.freelen_layer = -1;
    bool q3r = !strcmp(a.S->id, "k4l_q3_route"), rca = !strcmp(a.S->id, "k4l_route_ct_autokey");
    for (int j = 0; j < a.nl; j++) {
        if (a.S->kinds[j] == K4L_ROUTE && (q3r || rca)) a.route_layer = j;
        if ((q3r && a.S->kinds[j] == K4L_PERIODIC) || a.S->kinds[j] == K4L_HSLIDE) a.freelen_layer = j;
    }
    a.wmin = 5; a.wmax = 9;
    if (cfg->k4_width > 0) a.wmin = a.wmax = cfg->k4_width;
    a.lmin = 4; a.lmax = 10;
    if (cfg->cycleword_len_present) a.lmin = a.lmax = cfg->cycleword_len;

    static KVSet kv;
    kv.n = 0;
    if (cfg->rm_keyfile[0] && load_kv(cfg->rm_keyfile, &kv) != 0) {
        printf("\n\nERROR: cannot read -machinekey %s\n\n", cfg->rm_keyfile);
        return;
    }
    for (int j = 0; j < a.nl; j++) {
        k4l_parse_layer(&a.pin[j], a.S->kinds[j], a.S->fb_ct[j], a.S->left[j], kv_get, &kv, j);
        a.pinmask[j] = pin_mask_of(&kv, j, a.S->kinds[j]);
        if (a.pinmask[j] & PF_WIDTH) {
            bool wl = (a.S->kinds[j] != K4L_ROUTE || j != a.route_layer);
            if (wl) { a.wmin = a.wmax = a.pin[j].width; }
        }
        if ((a.pinmask[j] & PF_KW) && j == a.freelen_layer) a.lmin = a.lmax = a.pin[j].nkw;
    }
    // A pinned W-long key (primer / repeating key / column key / interrupted key) fixes W too.
    for (int j = 0; j < a.nl; j++) {
        int k = a.S->kinds[j];
        bool wlen = (k == K4L_AUTOKEY && !a.lag1) || k == K4L_AUTOKEY2 || k == K4L_COLUMNAR || k == K4L_COLWRITE ||
                    k == K4L_INTERRUPTED || (k == K4L_PERIODIC && j != a.freelen_layer);
        if (wlen && (a.pinmask[j] & PF_KW) && a.pin[j].nkw >= 2) a.wmin = a.wmax = a.pin[j].nkw;
    }
    // MTF/MTB (or per-column MTF) innermost with an unknown starting list: decoding from the
    // STRAIGHT list relabels the plaintext monoalphabetically (the type-101 finding; per-column MTF
    // shares one starting list, so one relabel), so stage 1 solves the outer layers with the list
    // straight and a substitution-invariant fitness, stage 2 the image as a Patristocrat.
    a.mono = false;
    {
        int k0 = a.S->kinds[0];
        if ((k0 == K4L_MTF || k0 == K4L_MTB || k0 == K4L_COLMTF) && !(a.pinmask[0] & PF_ALPH)) {
            a.mono = true;
            for (int i = 0; i < 26; i++) a.pin[0].alph[i] = i;
            a.pin[0].kalen = 0;
            a.pinmask[0] |= PF_ALPH;
        }
    }
    // Candidate alphabets (-k4alphs): the straight alphabet + each listed keyword.
    a.ncand = 0;
    if (cfg->k4_alphs[0]) {
        for (int i = 0; i < 26; i++) a.cand[0][i] = i;
        a.cand_k[0] = 0; a.ncand = 1;
        char tmp[512]; snprintf(tmp, sizeof tmp, "%s", cfg->k4_alphs);
        for (char *tok = strtok(tmp, ","); tok && a.ncand < 32; tok = strtok(NULL, ",")) {
            int al[26], kk = ka_from_string(tok, al, 26);
            if (kk == 0) continue;
            bool dup = false;
            for (int q = 0; q < a.ncand; q++) if (!memcmp(a.cand[q], al, sizeof al)) dup = true;
            if (dup) continue;
            memcpy(a.cand[a.ncand], al, sizeof al); a.cand_k[a.ncand] = kk >= 25 ? 26 : kk; a.ncand++;
        }
        printf("k4like: free alphabets range over %d candidates (straight + -k4alphs)\n", a.ncand);
    }
    // Column-separable repeating key: a PERIODIC layer (not pinned) every one of whose INNER layers
    // (decrypted after it) maps column r of its input to column r of its output under the key period
    // -- W-lag grid autokeys, row steps, vertical-pair Hill/Slidefair, per-column MTF, other repeating
    // keys. (The two-way autokey's left-keyed column leaks one column into its neighbour: the
    // derivation is then approximate for that column only.)
    a.derive = -1;
    for (int j = a.nl - 1; j >= 0 && a.derive < 0; j--) {
        if (a.S->kinds[j] != K4L_PERIODIC || (a.pinmask[j] & PF_KW) || j == a.freelen_layer) continue;
        bool sep = true;
        for (int t = a.mono ? 1 : 0; t < j; t++) {
            int k = a.S->kinds[t];
            bool ok = (k == K4L_AUTOKEY && !a.lag1) || k == K4L_AUTOKEY2 || k == K4L_TABLEAU || k == K4L_PERIODIC ||
                      k == K4L_VHILL || k == K4L_VSLIDE || k == K4L_VSLIDEGAP || k == K4L_COLMTF;
            if (!ok) sep = false;
        }
        if (sep) a.derive = j;
    }
    // A plaintext-feedback grid autokey's primer letter r keys its whole column (p_i = c_i - p_{i-W}),
    // so it is column-separable too (a ciphertext-feedback primer keys only row 0: left to the anneal).
    a.derive2 = -1;
    for (int j = 0; j < a.nl; j++) {
        int k = a.S->kinds[j];
        // (two-way autokeys included: approximate for the left-keyed column only)
        if (!((k == K4L_AUTOKEY && !a.lag1) || k == K4L_AUTOKEY2) || a.S->fb_ct[j] || (a.pinmask[j] & PF_KW)) continue;
        bool sep = true;
        for (int t = 0; t < j; t++) {
            int kt = a.S->kinds[t];
            if (!(kt == K4L_TABLEAU || kt == K4L_PERIODIC || kt == K4L_VHILL || kt == K4L_VSLIDE || kt == K4L_VSLIDEGAP || kt == K4L_COLMTF)) sep = false;
        }
        if (sep) a.derive2 = j;
    }
    a.derive_hill = a.derive_int = -1;
    for (int j = 0; j < a.nl; j++) {
        if (a.S->kinds[j] == K4L_VHILL && !(a.pinmask[j] & PF_MATRIX)) {
            bool tr = true;
            for (int t = 0; t < j; t++) { int k = a.S->kinds[t]; if (!(k == K4L_ROUTE || k == K4L_COLUMNAR || k == K4L_COLWRITE)) tr = false; }
            if (tr) a.derive_hill = j;
        }
        if (a.S->kinds[j] == K4L_INTERRUPTED && a.nl == 1 && !(a.pinmask[j] & PF_KW)) a.derive_int = j;
    }
    a.int_screened = a.derive_int >= 0 && (a.pinmask[a.derive_int] & (PF_LETTER | PF_ON)) != (PF_LETTER | PF_ON);
    if (a.mono) {
        a.derive2 = -1;
        const double *P = a.S->kinds[0] == K4L_COLMTF ? MTF_COL_P : MTF_FRONT_P;
        for (int c = 0; c < 26; c++) a.logidx[c] = log10(a.S->kinds[0] == K4L_MTB ? P[25 - c] : P[c]);
    }
    if (q3r) { for (int j = 0; j < a.nl; j++) if (a.S->kinds[j] == K4L_PERIODIC && !(a.pinmask[j] & PF_KW)) a.derive = j; }
    {
        double tot = 0;
        for (int c = 0; c < 26; c++) tot += english_monograms[c];
        for (int c = 0; c < 26; c++) a.logmono[c] = log((english_monograms[c] + 1e-4 * tot) / tot);
    }
    printf("k4like: %s, %d layer(s), grid width %d..%d%s\n", a.S->id, a.nl, a.wmin, a.wmax, kv.n ? ", partial key pinned from -machinekey" : "");
    if (a.derive >= 0) printf("k4like: layer %d's repeating key derived per column (monogram fit)\n", a.derive + 1);
    if (a.derive2 >= 0) printf("k4like: layer %d's plaintext-autokey primer derived per column (monogram fit)\n", a.derive2 + 1);

    // Each derived evaluation costs 26 (single) or 676 (joint) inner decrypts but removes the derived
    // letters from the search, so the registry's per-restart budget is scaled down accordingly
    // (an explicit -nhillclimbs is honoured as given).
    int nhc_saved = cfg->n_hill_climbs;
    if (!cfg->k4_nhc_cli) {
        bool joint = a.derive >= 0 && a.derive2 >= 0 && a.derive2 < a.derive;
        int div = joint ? 10 : (a.derive >= 0 || a.derive2 >= 0) ? 2 : 1;
        cfg->n_hill_climbs = cfg->n_hill_climbs / div;
        if (cfg->n_hill_climbs < 200) cfg->n_hill_climbs = 200;
    }
    build_configs(&a, cipher_indices, cipher_len, cfg, shared);
    printf("k4like: %d engine config(s)\n", a.nconf);

    if (!a.mono) {
        SolverCtx ctx = make_solver_ctx(cfg, shared, cribtext_str,
            cipher_indices, cipher_len, crib_indices, crib_positions, n_cribs);
        ctx.model_scratch = &a;
        ctx.result = result;
        run_solver(&K4LIKE_MODEL, &ctx);
        cfg->n_hill_climbs = nhc_saved;
        return;
    }
    // Stage 1: outer layers under the mono/digram IoC of the straight-list decode.
    printf("k4like: layer 1 is move-to-%s with a free starting list: stage 1 solves the other layers by the\n"
           "        index of coincidence of the straight-list decode (a monoalphabetic image), stage 2 the image\n",
           a.S->kinds[0] == K4L_MTB ? "back" : "front");
    float wng = cfg->weight_ngram;
    cfg->weight_ngram = 0.0f;
    SolveResult local1;
    memset(&local1, 0, sizeof local1);
    SolverCtx ctx = make_solver_ctx(cfg, shared, (char *) "",
        cipher_indices, cipher_len, crib_indices, crib_positions, 0);
    ctx.model_scratch = &a;
    ctx.result = &local1;
    run_solver(&K4LIKE_MODEL, &ctx);
    cfg->weight_ngram = wng;
    cfg->n_hill_climbs = nhc_saved;
    if (!local1.solved || local1.decrypted_len != cipher_len) { printf("k4like: stage 1 found nothing\n"); return; }
    // Stage 2: the image as a Patristocrat (the Aristocrat core's own budget profile).
    printf("\nk4like: stage 2 -- solving the monoalphabetic image as a Patristocrat\n");
    static int img[MAX_CIPHER_LENGTH];
    {
        K4Layer y0 = a.pin[0];
        y0.width = a.pin[0].width > 0 ? a.pin[0].width : local1.cycleword_len;
        k4l_layer_run(&y0, local1.decrypted, cipher_len, img, 1);
    }
    ColossusConfig sub = *cfg;
    sub.cipher_type = PATRISTOCRAT;
    apply_cipher_defaults(&sub, false);
    SolveResult local2;
    SolveResult *res = result ? result : &local2;
    memset(res, 0, sizeof *res);
    solve_aristocrat(ciphertext_str, cribtext_str, &sub, shared, img, cipher_len, crib_indices, crib_positions, n_cribs, res);
    if (res->solved) res->cipher_type = cfg->cipher_type;
}
