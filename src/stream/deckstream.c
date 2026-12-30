// Passphrase-keyed deck / state ciphers -- see deckstream.h. Mirrors solMachine / solVariant, the
// deck successor, mirdek* and rc4 / spritz of the cipher generator exactly (tests/test_deckstream.c).

#include "deckstream.h"

#define SOL(...) { .kind = DK_SOL, .ncards = 52, .moves = {1, 2}, .count_cut = DK_CC_BOTTOM, .triple_cut = 1, \
                   .output = DK_OUT_COUNT_TOP, .pairs = 1, .combine = DK_COMB_ADD, __VA_ARGS__ }

const DkVariant DK_VARIANTS[] = {
    { "solitaire",                SOL() },
    { "solitaire_beaufort",       SOL(.combine = DK_COMB_BEAU) },
    { "solitaire_variant_beaufort", SOL(.combine = DK_COMB_SUB) },
    { "solitaire_joker_moves_2_3", SOL(.moves = {2, 3}) },
    { "solitaire_joker_moves_2_1", SOL(.moves = {2, 1}) },
    { "solitaire_no_count_cut",   SOL(.count_cut = DK_CC_NONE) },
    { "solitaire_no_triple_cut",  SOL(.triple_cut = 0) },
    { "solitaire_double_count_cut", SOL(.count_cut = DK_CC_DOUBLE) },
    { "solitaire_top_card_output", SOL(.output = DK_OUT_TOP) },
    { "solitaire_bottom_count_output", SOL(.output = DK_OUT_BOTTOM_COUNT) },
    { "solitaire_jokers_no_skip", SOL(.joker_value = 1) },
    { "solitaire_half_deck",      SOL(.ncards = 26) },
    { "solitaire_one_joker",      SOL(.one_joker = 1) },
    { "solitaire_rank_only",      SOL(.rank = 1) },
    { "solitaire_two_card_sum",   SOL(.pairs = 2) },
    { "solitaire_pt_autokey",     SOL(.feedback = DK_FB_PT) },
    { "solitaire_ct_autokey",     SOL(.feedback = DK_FB_CT) },
    { "solitaire_deck_successor", SOL(.kind = DK_SUCCESSOR, .ncards = 26) },
    { "mirdek",                   { .kind = DK_MIRDEK } },
    { "mirdek_no_iv",             { .kind = DK_MIRDEK_NOIV } },
    { "rc4_26",                   { .kind = DK_RC4 } },
    { "spritz_26",                { .kind = DK_SPRITZ } },
};
const int DK_N_VARIANTS = (int) (sizeof DK_VARIANTS / sizeof DK_VARIANTS[0]);

int dk_variant_parse(const char *name) {
    for (int v = 0; v < DK_N_VARIANTS; v++) if (!strcmp(name, DK_VARIANTS[v].name)) return v;
    char buf[64];
    snprintf(buf, sizeof buf, "solitaire_%s", name);
    for (int v = 0; v < DK_N_VARIANTS; v++) if (!strcmp(buf, DK_VARIANTS[v].name)) return v;
    if (!strcmp(name, "rc4")) return dk_variant_parse("rc4_26");
    if (!strcmp(name, "spritz")) return dk_variant_parse("spritz_26");
    return -1;
}

static inline int m26(int v) { v %= 26; return v < 0 ? v + 26 : v; }

// ---------------------------------------------------------------- Solitaire machine
static int dk_size(const DkSpec *s) { return s->ncards + (s->one_joker ? 1 : 2); }
static int is_joker(const DkSpec *s, int c) { return c > s->ncards; }
static int cut_value(const DkSpec *s, int c) { return is_joker(s, c) ? s->ncards + 1 : c; }
static int idx_of(const DkDeck *dk, int c) { for (int i = 0; i < dk->size; i++) if (dk->d[i] == c) return i; return -1; }

static void move_joker(const DkSpec *s, DkDeck *dk, int j, int steps) {
    (void) s;
    for (int t = 0; t < steps; t++) {
        int idx = idx_of(dk, j), ni = idx + 1;
        if (ni >= dk->size) ni = 1;
        // splice out at idx, insert at ni (in the array after removal)
        int tmp[DK_MAX_DECK], w = 0;
        for (int i = 0; i < dk->size; i++) if (i != idx) tmp[w++] = dk->d[i];
        for (int i = w; i > ni; i--) tmp[i] = tmp[i - 1];
        tmp[ni] = j;
        memcpy(dk->d, tmp, sizeof(int) * (size_t) dk->size);
    }
}

static void triple_cut(const DkSpec *s, DkDeck *dk) {
    int JA = s->ncards + 1, JB = s->ncards + 2, out[DK_MAX_DECK], w = 0, n = dk->size;
    if (s->one_joker) {
        int i = idx_of(dk, JA);
        for (int k = i + 1; k < n; k++) out[w++] = dk->d[k];
        out[w++] = JA;
        for (int k = 0; k < i; k++) out[w++] = dk->d[k];
    } else {
        int ia = idx_of(dk, JA), ib = idx_of(dk, JB), lo = ia < ib ? ia : ib, hi = ia < ib ? ib : ia;
        for (int k = hi + 1; k < n; k++) out[w++] = dk->d[k];
        for (int k = lo; k <= hi; k++) out[w++] = dk->d[k];
        for (int k = 0; k < lo; k++) out[w++] = dk->d[k];
    }
    memcpy(dk->d, out, sizeof(int) * (size_t) n);
}

static void count_cut(const DkSpec *s, DkDeck *dk, int nval) {
    int size = dk->size;
    int nn = nval % size;
    (void) s;
    if (nn == 0 || nn >= size - 1) return;
    int out[DK_MAX_DECK], w = 0;
    for (int k = nn; k < size - 1; k++) out[w++] = dk->d[k];
    for (int k = 0; k < nn; k++) out[w++] = dk->d[k];
    out[w++] = dk->d[size - 1];
    memcpy(dk->d, out, sizeof(int) * (size_t) size);
}
void dk_count_cut_by(const DkSpec *s, DkDeck *deck, int n) { count_cut(s, deck, n); }

static void mix_round(const DkSpec *s, DkDeck *dk) {
    move_joker(s, dk, s->ncards + 1, s->moves[0]);
    if (!s->one_joker) move_joker(s, dk, s->ncards + 2, s->moves[1]);
    if (s->triple_cut) triple_cut(s, dk);
    if (s->count_cut != DK_CC_NONE) {
        count_cut(s, dk, cut_value(s, dk->d[dk->size - 1]));
        if (s->count_cut == DK_CC_DOUBLE) count_cut(s, dk, cut_value(s, dk->d[0]));
    }
}

static int output_index(const DkSpec *s, const DkDeck *dk) {
    int size = dk->size;
    if (s->output == DK_OUT_TOP) return 0;
    if (s->output == DK_OUT_BOTTOM_COUNT) return ((size - 1 - cut_value(s, dk->d[size - 1]) % size) % size + size) % size;
    return cut_value(s, dk->d[0]) % size;
}

static int card_value(const DkSpec *s, int c) { return s->rank ? ((c - 1) % 13) + 1 : ((c - 1) % 26) + 1; }

static int next_value(const DkSpec *s, DkDeck *dk) {
    for (int guard = 0; guard < 2000; guard++) {
        mix_round(s, dk);
        int c = dk->d[output_index(s, dk)];
        if (is_joker(s, c) && !s->joker_value) continue;
        return card_value(s, c);
    }
    return 0;
}

int dk_next(const DkSpec *s, DkDeck *deck) {
    int v = 0;
    for (int k = 0; k < (s->pairs ? s->pairs : 1); k++) v += next_value(s, deck);
    return v;
}

void dk_key_deck_continue(const DkSpec *s, const char *pass, int plen, DkDeck *deck) {
    for (int i = 0; i < plen; i++) {
        int ch = toupper((unsigned char) pass[i]) - 'A';
        if (ch < 0 || ch > 25) continue;
        mix_round(s, deck);
        count_cut(s, deck, ch + 1);
    }
}

void dk_key_deck(const DkSpec *s, const char *pass, int plen, DkDeck *deck) {
    deck->size = dk_size(s);
    for (int i = 0; i < deck->size; i++) deck->d[i] = i + 1;
    dk_key_deck_continue(s, pass, plen, deck);
}

// ---------------------------------------------------------------- Mirdek
static void pile_cut(DkMirdek *m) {                     // counted cut (with the re-deal cascade)
    for (int guard = 0; guard < 1000; guard++) {
        int card = m->R[m->nR - 1];
        m->nR--;
        for (int k = m->nD; k > 0; k--) m->D[k] = m->D[k - 1];
        m->D[0] = card; m->nD++;
        int n = card + 1;                               // A=1..Z=26
        int tmp[26];
        for (int k = 0; k < m->nL; k++) tmp[k] = m->L[(k + n) % m->nL];
        // left.slice(n).concat(left.slice(0, n)) -- n may exceed nL? (n <= 26 = nL here)
        if (n <= m->nL) {
            int w = 0;
            for (int k = n; k < m->nL; k++) tmp[w++] = m->L[k];
            for (int k = 0; k < n; k++) tmp[w++] = m->L[k];
        }
        memcpy(m->L, tmp, sizeof(int) * (size_t) m->nL);
        if (m->nR > 0) return;
        // emptied: { left: discard, right: left, discard: [] }
        int oldL[26], noL = m->nL;
        memcpy(oldL, m->L, sizeof oldL);
        memcpy(m->L, m->D, sizeof(int) * (size_t) m->nD); m->nL = m->nD;
        memcpy(m->R, oldL, sizeof(int) * (size_t) noL); m->nR = noL;
        m->nD = 0;
    }
}

// Deal alternately onto two piles until stop; returns the dealt count, sets *last.
static int pile_deal(int *L, int nL, int target, int ndeal, int *last) {
    int A[26], nA = 0, B[26], nB = 0, i = 0, inA = 1, lastWasA = 1, lc = -1;
    while (i < nL) {
        int card = L[i]; i++;
        if (inA) { for (int k = nA; k > 0; k--) A[k] = A[k - 1]; A[0] = card; nA++; }
        else     { for (int k = nB; k > 0; k--) B[k] = B[k - 1]; B[0] = card; nB++; }
        lastWasA = inA; lc = card; inA = !inA;
        if ((ndeal > 0 && i == ndeal) || (ndeal <= 0 && card == target)) break;
    }
    int out[26], w = 0;
    for (int k = i; k < nL; k++) out[w++] = L[k];
    int *T = lastWasA ? A : B, nT = lastWasA ? nA : nB, *O = lastWasA ? B : A, nO = lastWasA ? nB : nA;
    for (int k = 0; k < nT; k++) out[w++] = T[k];
    for (int k = 0; k < nO; k++) out[w++] = O[k];
    memcpy(L, out, sizeof(int) * (size_t) nL);
    if (last) *last = lc;
    return i;
}

void dk_mirdek_init(const int iv25[25], DkMirdek *m) {
    int present[26] = {0};
    for (int i = 0; i < 25; i++) present[iv25[i]] = 1;
    int missing = 0;
    for (int c = 0; c < 26; c++) if (!present[c]) { missing = c; break; }
    for (int i = 0; i < 26; i++) m->L[i] = i;
    m->nL = 26;
    for (int i = 0; i < 25; i++) m->R[i] = iv25[i];
    m->R[25] = missing; m->nR = 26; m->nD = 0;
}

void dk_mirdek_key(DkMirdek *m, const char *pass, int plen) {
    for (int i = 0; i < plen; i++) {
        int ch = toupper((unsigned char) pass[i]) - 'A';
        if (ch < 0 || ch > 25) continue;
        pile_cut(m);
        pile_deal(m->L, m->nL, ch, 0, NULL);
    }
}

void dk_mirdek_mix(DkMirdek *m) {
    int right[26], nr = m->nL, left[52], nl = 0, disc[26], nd = 0;
    memcpy(right, m->L, sizeof(int) * (size_t) nr);
    for (int k = 0; k < m->nD; k++) left[nl++] = m->D[k];
    for (int k = 0; k < m->nR; k++) left[nl++] = m->R[k];
    while (nr > 0) {
        int card = right[nr - 1]; nr--;
        for (int k = nd; k > 0; k--) disc[k] = disc[k - 1];
        disc[0] = card; nd++;
        pile_deal(left, nl, card, 0, NULL);
    }
    memcpy(m->L, disc, sizeof(int) * (size_t) nd); m->nL = nd;
    memcpy(m->R, left, sizeof(int) * (size_t) nl); m->nR = nl;
    m->nD = 0;
}

void dk_mirdek_setup(const int iv25[25], const char *pass, int plen, DkMirdek *m) {
    dk_mirdek_init(iv25, m);
    dk_mirdek_key(m, pass, plen);
    dk_mirdek_mix(m);
}

// ---------------------------------------------------------------- RC4 / Spritz
void dk_rc4_ksa(const char *pass, int plen, int S[26]) {
    int letters[256], nl = 0;
    for (int i = 0; i < plen && nl < 256; i++) { int ch = toupper((unsigned char) pass[i]) - 'A'; if (ch >= 0 && ch < 26) letters[nl++] = ch; }
    for (int i = 0; i < 26; i++) S[i] = i;
    if (nl == 0) return;
    int j = 0;
    for (int i = 0; i < 26 * 4; i++) {
        int a = i % 26;
        j = (j + S[a] + letters[i % nl]) % 26;
        int t = S[a]; S[a] = S[j]; S[j] = t;
    }
}

// ---------------------------------------------------------------- whole text
static int keyed_combine(int comb, int x, int k, int dec) {
    if (comb == DK_COMB_BEAU) return m26(k - x);
    if (comb == DK_COMB_SUB) return dec ? m26(x + k) : m26(x - k);
    return dec ? m26(x - k) : m26(x + k);
}

void dk_deck_run(const DkSpec *s, DkDeck *dk, const int in[], int n, int out[], int dec) {
    if (s->kind == DK_SUCCESSOR) {
        int dir = dec ? -1 : 1;
        for (int t = 0; t < n; t++) {
            mix_round(s, dk);
            int i = idx_of(dk, in[t] + 1);
            for (;;) { i = ((i + dir) % dk->size + dk->size) % dk->size; if (!is_joker(s, dk->d[i])) break; }
            out[t] = dk->d[i] - 1;
        }
        return;
    }
    for (int t = 0; t < n; t++) {
        int k = dk_next(s, dk), x = in[t], y = keyed_combine(s->combine, x, k, dec);
        out[t] = y;
        if (s->feedback != DK_FB_NONE) {
            int fb = s->feedback == DK_FB_PT ? (dec ? y : x) : (dec ? x : y);
            count_cut(s, dk, fb + 1);
        }
    }
}

void dk_mirdek_run(DkMirdek *m, const int in[], int n, int out[], int dec) {
    for (int t = 0; t < n; t++) {
        pile_cut(m);
        if (!dec) { int cnt = pile_deal(m->L, m->nL, in[t], 0, NULL); out[t] = cnt - 1; }
        else      { int last; pile_deal(m->L, m->nL, -1, in[t] + 1, &last); out[t] = last; }
    }
}

void dk_mirdek_noiv(const char *pass, int plen, int iv25[25]) {
    int used[26] = {0}, w2 = 0;
    for (int i = 0; i < plen && w2 < 25; i++) { int ch = toupper((unsigned char) pass[i]) - 'A'; if (ch >= 0 && ch < 26 && !used[ch]) { used[ch] = 1; iv25[w2++] = ch; } }
    for (int c = 0; c < 26 && w2 < 25; c++) if (!used[c]) { used[c] = 1; iv25[w2++] = c; }
}

static int run_text(const DkSpec *s, const char *pass, const int *iv, int w, const int in[], int n, int out[], int dec) {
    int plen = (int) strlen(pass);
    switch (s->kind) {
    case DK_SOL: case DK_SUCCESSOR: {
        DkDeck dk; dk_key_deck(s, pass, plen, &dk);
        dk_deck_run(s, &dk, in, n, out, dec);
        return n;
    }
    case DK_MIRDEK: case DK_MIRDEK_NOIV: {
        DkMirdek m;
        int ivv[25], off = 0;
        if (s->kind == DK_MIRDEK_NOIV) {                // the first 25 letters of the keyed alphabet
            dk_mirdek_noiv(pass, plen, ivv);
        } else if (dec) {
            if (n < 26) return 0;
            for (int i = 0; i < 25; i++) ivv[i] = in[i];
            off = 25;
        } else {
            for (int i = 0; i < 25; i++) ivv[i] = iv[i];
        }
        dk_mirdek_setup(ivv, pass, plen, &m);
        int o = 0;
        if (s->kind == DK_MIRDEK && !dec) { for (int i = 0; i < 25; i++) out[o++] = ivv[i]; }
        dk_mirdek_run(&m, in + off, n - off, out + o, dec);
        return o + n - off;
    }
    case DK_RC4: case DK_SPRITZ: {
        int S[26]; dk_rc4_ksa(pass, plen, S);
        int i = 0, j = 0, k = 0, z = 0;
        for (int t = 0; t < n; t++) {
            int key;
            if (s->kind == DK_RC4) {
                i = (i + 1) % 26; j = (j + S[i]) % 26;
                int tmp = S[i]; S[i] = S[j]; S[j] = tmp;
                key = S[(S[i] + S[j]) % 26];
            } else {
                i = (i + w) % 26;
                j = (k + S[(j + S[i]) % 26]) % 26;
                k = (i + k + S[j]) % 26;
                int tmp = S[i]; S[i] = S[j]; S[j] = tmp;
                int a = (z + k) % 26, b = (i + S[a]) % 26, c = (j + S[b]) % 26;
                z = S[c]; key = z;
            }
            out[t] = dec ? m26(in[t] - key) : m26(in[t] + key);
        }
        return n;
    }
    }
    return 0;
}

int dk_encrypt(const DkSpec *s, const char *pass, const int *iv, int w, const int pt[], int n, int ct[]) {
    return run_text(s, pass, iv, w, pt, n, ct, 0);
}
int dk_decrypt(const DkSpec *s, const char *pass, int w, const int ct[], int n, int pt[]) {
    return run_text(s, pass, NULL, w, ct, n, pt, 1);
}
