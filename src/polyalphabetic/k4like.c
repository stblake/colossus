// K4-like layered schemes -- see k4like.h. Exact ports of the cipher generator's layer functions
// (autokey, autokey2, periodic, route, columnar, colwrite, tableau, frac, vhill, vslide, vslidegap,
// hslide, interrupted, move_to_front/back, colmtf) and its 41 registered schemes; pinned by
// tests/test_k4like.c (generator KATs on Kryptos-themed keys).

#include "k4like.h"
#include "mtf.h"

// (the variadic forwarding lets AK_CT etc. expand to three arguments before the counting macro)
#define S1_(k, f, l) 1, { k }, { f }, { l }
#define S2_(k1, f1, l1, k2, f2, l2) 2, { k1, k2 }, { f1, f2 }, { l1, l2 }
#define S3_(k1, f1, l1, k2, f2, l2, k3, f3, l3) 3, { k1, k2, k3 }, { f1, f2, f3 }, { l1, l2, l3 }
#define S1(...) S1_(__VA_ARGS__)
#define S2(...) S2_(__VA_ARGS__)
#define S3(...) S3_(__VA_ARGS__)
#define AK_CT K4L_AUTOKEY, 1, 0
#define AK_PT K4L_AUTOKEY, 0, 0
#define AK_CT2D K4L_AUTOKEY, 1, 1
#define AK_PT2D K4L_AUTOKEY, 0, 1
#define L_(k) k, 0, 0

const K4Scheme K4L_SCHEMES[] = {
    { "k4l_ct_autokey",            S1(AK_CT) },
    { "k4l_ct_autokey_vig",        S2(AK_CT, L_(K4L_PERIODIC)) },
    { "k4l_pt_autokey_vig",        S2(AK_PT, L_(K4L_PERIODIC)) },
    { "k4l_grid_autokey_2d",       S1(AK_CT2D) },
    { "k4l_grid_autokey_2d_vig",   S2(AK_CT2D, L_(K4L_PERIODIC)) },
    { "k4l_chain_route",           S2(AK_CT, L_(K4L_ROUTE)) },
    { "k4l_chain_route_vig",       S3(AK_CT, L_(K4L_ROUTE), L_(K4L_PERIODIC)) },
    { "k4l_frac_ct_autokey",       S2(L_(K4L_FRAC), AK_CT) },
    { "k4l_q3_route",              S2(L_(K4L_PERIODIC), L_(K4L_ROUTE)) },
    { "k4l_route_ct_autokey",      S2(L_(K4L_ROUTE), AK_CT) },
    { "k4l_mtf_vig",               S2(L_(K4L_MTF), L_(K4L_PERIODIC)) },
    { "k4l_interrupted_key",       S1(L_(K4L_INTERRUPTED)) },
    { "k4l_vig_columns_read",      S2(L_(K4L_PERIODIC), L_(K4L_ROUTE)) },
    { "k4l_vig_columns_write",     S2(L_(K4L_PERIODIC), L_(K4L_ROUTE)) },
    { "k4l_vig_columnar",          S2(L_(K4L_PERIODIC), L_(K4L_COLUMNAR)) },
    { "k4l_columns_row_step",      S2(L_(K4L_ROUTE), L_(K4L_TABLEAU)) },
    { "k4l_vslide_columns",        S2(L_(K4L_VSLIDE), L_(K4L_ROUTE)) },
    { "k4l_columns_vhill",         S2(L_(K4L_ROUTE), L_(K4L_VHILL)) },
    { "k4l_columns_pt_autokey",    S2(L_(K4L_ROUTE), AK_PT) },
    { "k4l_chain",                 S1(AK_CT) },
    { "k4l_chain_row_step",        S2(AK_CT, L_(K4L_TABLEAU)) },
    { "k4l_mtb_row_step",          S2(L_(K4L_MTB), L_(K4L_TABLEAU)) },
    { "k4l_mtf_vig_columns",       S3(L_(K4L_MTF), L_(K4L_PERIODIC), L_(K4L_ROUTE)) },
    { "k4l_chain_colwrite_vig",    S3(AK_CT, L_(K4L_COLWRITE), L_(K4L_PERIODIC)) },
    { "k4l_chain_route_row_step",  S3(AK_CT, L_(K4L_ROUTE), L_(K4L_TABLEAU)) },
    { "k4l_vslide_cols_read",      S2(L_(K4L_VSLIDE), L_(K4L_ROUTE)) },
    { "k4l_hslide_columns",        S2(L_(K4L_HSLIDE), L_(K4L_ROUTE)) },
    { "k4l_vslidegap_columns",     S2(L_(K4L_VSLIDEGAP), L_(K4L_ROUTE)) },
    { "k4l_vslide_colwrite",       S2(L_(K4L_VSLIDE), L_(K4L_COLWRITE)) },
    { "k4l_pt_autokey_2d_vig",     S2(AK_PT2D, L_(K4L_PERIODIC)) },
    { "k4l_pt_fib_autokey_vig",    S2(L_(K4L_AUTOKEY2), L_(K4L_PERIODIC)) },
    { "k4l_pt_autokey_columns",    S2(AK_PT, L_(K4L_ROUTE)) },
    { "k4l_pt_autokey_cols_read",  S2(AK_PT, L_(K4L_ROUTE)) },
    { "k4l_mtf_vig_cols_read",     S3(L_(K4L_MTF), L_(K4L_PERIODIC), L_(K4L_ROUTE)) },
    { "k4l_mtb_row_step_columns",  S3(L_(K4L_MTB), L_(K4L_TABLEAU), L_(K4L_ROUTE)) },
    { "k4l_colmtf_vig_cols_read",  S3(L_(K4L_COLMTF), L_(K4L_PERIODIC), L_(K4L_ROUTE)) },
    { "k4l_vslidegap_cols_read",   S2(L_(K4L_VSLIDEGAP), L_(K4L_ROUTE)) },
    { "k4l_hslide_cols_read",      S2(L_(K4L_HSLIDE), L_(K4L_ROUTE)) },
    { "k4l_pt_fib_autokey_cols_read", S2(L_(K4L_AUTOKEY2), L_(K4L_ROUTE)) },
    { "k4l_pt_autokey_2d_cols_read", S2(AK_PT2D, L_(K4L_ROUTE)) },
    { "k4l_chain_row_step_columns", S3(AK_CT, L_(K4L_TABLEAU), L_(K4L_ROUTE)) },
};
const int K4L_N_SCHEMES = (int) (sizeof K4L_SCHEMES / sizeof K4L_SCHEMES[0]);

int k4l_scheme_parse(const char *id) {
    for (int s = 0; s < K4L_N_SCHEMES; s++) if (!strcmp(id, K4L_SCHEMES[s].id) || !strcmp(id, K4L_SCHEMES[s].id + 4)) return s;
    return -1;
}

static const char *ROUTE_NAMES[10] = { "cols_down", "cols_up", "cols_down_rtl", "cols_up_rtl", "snake_cols",
                                       "snake_rows", "rows_rtl", "rows_up", "spiral", "diag" };

static inline int m26(int v) { v %= 26; return v < 0 ? v + 26 : v; }

static void keyed(const char *kw, int alph[26], int inv[26]) {
    int used[26] = {0}, w = 0;
    for (const char *p = kw; p && *p; p++) {
        if (!isalpha((unsigned char) *p)) continue;
        int c = toupper((unsigned char) *p) - 'A';
        if (!used[c]) { used[c] = 1; alph[w++] = c; }
    }
    for (int c = 0; c < 26; c++) if (!used[c]) alph[w++] = c;
    for (int i = 0; i < 26; i++) inv[alph[i]] = i;
}

static int letters(const char *s, int *out) {
    int n = 0;
    for (const char *p = s; p && *p && n < K4L_MAXSTR; p++) if (isalpha((unsigned char) *p)) out[n++] = toupper((unsigned char) *p) - 'A';
    return n;
}

static void col_order(const char *kw, int order[], int *K);
static int parse_mode(const char *s) {
    if (!s || !*s) return 0;
    if (!strncmp(s, "var", 3) || !strcmp(s, "vb")) return 2;
    if (s[0] == 'b' || s[0] == 'B') return 1;
    return 0;
}

static int geti(K4Get get, void *ctx, int layer, const char *f, int dflt) {
    const char *v = get(ctx, layer, f);
    return (v && *v) ? atoi(v) : dflt;
}

void k4l_keyed_alpha(const char *kw, int alph[26]) { int inv[26]; keyed(kw, alph, inv); }

int k4l_parse_layer(K4Layer *L, int kind, int fb_ct, int left, K4Get get, void *ctx, int layer) {
    memset(L, 0, sizeof *L);
    L->kind = kind; L->feedback_ct = fb_ct; L->left = left;
    const char *v;
    int inv[26];
    keyed(NULL, L->alph, inv);
    if ((v = get(ctx, layer, "alph"))) {
        keyed(v, L->alph, inv);
        int t[K4L_MAXSTR], nt = letters(v, t), seen[26] = {0};
        for (int i = 0; i < nt; i++) if (!seen[t[i]]) { seen[t[i]] = 1; L->kalen++; }
        if (L->kalen >= 25) L->kalen = 26;
    }
    if (kind == K4L_MTF || kind == K4L_MTB || kind == K4L_COLMTF) {
        if ((v = get(ctx, layer, "keyword"))) keyed(v, L->alph, inv);
    } else if (kind == K4L_COLUMNAR || kind == K4L_COLWRITE) {
        if ((v = get(ctx, layer, "keyword"))) col_order(v, L->kw, &L->nkw);
    } else {
        if ((v = get(ctx, layer, "keyword"))) L->nkw = letters(v, L->kw);
        if ((v = get(ctx, layer, "primer"))) L->nkw = letters(v, L->kw);
    }
    if ((v = get(ctx, layer, "letter")) && isalpha((unsigned char) *v)) L->letter = toupper((unsigned char) *v) - 'A';
    L->mode = parse_mode(get(ctx, layer, "mode"));
    L->width = geti(get, ctx, layer, "width", 0);
    L->offset = geti(get, ctx, layer, "offset", 0);
    L->start = geti(get, ctx, layer, "start", 0);
    L->across = geti(get, ctx, layer, "across", 0);
    L->down = geti(get, ctx, layer, "down", 0);
    L->gap = geti(get, ctx, layer, "gap", 2);
    L->shift = geti(get, ctx, layer, "shift", 1);
    L->tail = geti(get, ctx, layer, "tail", 0);
    L->leftcol = (kind == K4L_AUTOKEY && left) ? geti(get, ctx, layer, "leftCol", 0) - 1 : -1;
    if ((v = get(ctx, layer, "on"))) L->on_ct = !strcmp(v, "ct");
    if ((v = get(ctx, layer, "shape"))) L->shape13x2 = !strcmp(v, "13x2");
    if ((v = get(ctx, layer, "direction"))) L->inverse = !strcmp(v, "write");
    if ((v = get(ctx, layer, "route"))) { int r = k4l_route_parse(v); if (r >= 0) L->route = r; }
    if ((v = get(ctx, layer, "matrix"))) {
        int m4[4] = {0}, k = 0;
        for (const char *p = v; *p && k < 4; ) { if (isdigit((unsigned char) *p)) { int x = 0; while (isdigit((unsigned char) *p)) x = x * 10 + (*p++ - '0'); m4[k++] = x % 26; } else p++; }
        L->a = m4[0]; L->b = m4[1]; L->c = m4[2]; L->d = m4[3];
    }
    return 0;
}

int k4l_route_parse(const char *s) { for (int r = 0; r < 10; r++) if (!strcmp(s, ROUTE_NAMES[r])) return r; return -1; }
const char *k4l_route_name(int r) { return (r >= 0 && r < 10) ? ROUTE_NAMES[r] : "?"; }

// ---------------------------------------------------------------- tableau family
static int enc_val(int mode, int p, int k) { return mode == 1 ? m26(k - p) : mode == 2 ? m26(p - k) : m26(p + k); }
static int dec_val(int mode, int c, int k) { return mode == 1 ? m26(k - c) : mode == 2 ? m26(c + k) : m26(c - k); }

static void tableau_run(const K4Layer *L, const int in[], int n, int out[], int dec) {
    const int *alph = L->alph, *kw = L->kw;
    int inv[26];
    for (int i = 0; i < 26; i++) inv[alph[i]] = i;
    int nkw = L->nkw, w = L->nkw, lw = L->width > 0 ? L->width : 1, mode = L->mode;
    static _Thread_local int p[MAX_CIPHER_LENGTH], c[MAX_CIPHER_LENGTH];
    int pos = 0, il = inv[L->letter];
    for (int i = 0; i < n; i++) {
        int x = inv[in[i]], key = 0;
        switch (L->kind) {
        case K4L_PERIODIC: key = nkw ? inv[kw[i % nkw]] : 0; break;
        case K4L_AUTOKEY:
            if (i < w) key = inv[kw[i]];
            else { const int *src = L->feedback_ct ? c : p; key = (L->leftcol >= 0 && i % w == L->leftcol) ? src[i - 1] : src[i - w]; }
            break;
        case K4L_AUTOKEY2: {
            const int *src = L->feedback_ct ? c : p;
            if (i < w) key = inv[kw[i]];
            else if (i < 2 * w) key = (src[i - w] + inv[kw[i - w]]) % 26;
            else key = (src[i - w] + src[i - 2 * w]) % 26;
            break;
        }
        case K4L_TABLEAU: key = m26(L->start + L->across * (i % lw) + L->down * (i / lw)); break;
        case K4L_INTERRUPTED:
            if (i > 0) pos = ((L->on_ct ? c[i - 1] : p[i - 1]) == il) ? 0 : pos + 1;
            key = nkw ? inv[kw[pos % nkw]] : 0;
            break;
        default: break;
        }
        if (!dec) { p[i] = x; c[i] = enc_val(mode, x, key); out[i] = alph[c[i]]; }
        else      { c[i] = x; p[i] = dec_val(mode, x, key); out[i] = alph[p[i]]; }
    }
}

// ---------------------------------------------------------------- transpositions
static int route_perm(int n, const K4Layer *L, int perm[]) {
    int w = L->width > 0 ? L->width : 1, off = L->offset % w, rows = (off + n + w - 1) / w, m = 0;
#define PUSH(r, c) do { int j = (r) * w + (c) - off; if (j >= 0 && j < n) perm[m++] = j; } while (0)
    switch (L->route) {
    case 0: for (int c = 0; c < w; c++) for (int r = 0; r < rows; r++) PUSH(r, c); break;
    case 1: for (int c = 0; c < w; c++) for (int r = rows - 1; r >= 0; r--) PUSH(r, c); break;
    case 2: for (int c = w - 1; c >= 0; c--) for (int r = 0; r < rows; r++) PUSH(r, c); break;
    case 3: for (int c = w - 1; c >= 0; c--) for (int r = rows - 1; r >= 0; r--) PUSH(r, c); break;
    case 4: for (int c = 0; c < w; c++) { if (c % 2 == 0) for (int r = 0; r < rows; r++) PUSH(r, c); else for (int r = rows - 1; r >= 0; r--) PUSH(r, c); } break;
    case 5: for (int r = 0; r < rows; r++) { if (r % 2 == 0) for (int c = 0; c < w; c++) PUSH(r, c); else for (int c = w - 1; c >= 0; c--) PUSH(r, c); } break;
    case 6: for (int r = 0; r < rows; r++) for (int c = w - 1; c >= 0; c--) PUSH(r, c); break;
    case 7: for (int r = rows - 1; r >= 0; r--) for (int c = 0; c < w; c++) PUSH(r, c); break;
    case 8: {
        int top = 0, bot = rows - 1, left = 0, right = w - 1;
        while (top <= bot && left <= right) {
            for (int c = left; c <= right; c++) PUSH(top, c);
            for (int r = top + 1; r <= bot; r++) PUSH(r, right);
            if (top < bot) for (int c = right - 1; c >= left; c--) PUSH(bot, c);
            if (left < right) for (int r = bot - 1; r > top; r--) PUSH(r, left);
            top++; bot--; left++; right--;
        }
        break;
    }
    default: for (int s = 0; s <= rows + w - 2; s++) for (int r = 0; r < rows; r++) { int c = s - r; if (c >= 0 && c < w) PUSH(r, c); } break;
    }
#undef PUSH
    return m;
}

static void col_order(const char *kw, int order[], int *K) {
    int l[K4L_MAXSTR], n = letters(kw, l);
    for (int i = 0; i < n; i++) order[i] = i;
    for (int i = 1; i < n; i++) {                              // stable insertion sort by letter
        int x = order[i], j = i - 1;
        while (j >= 0 && l[order[j]] > l[x]) { order[j + 1] = order[j]; j--; }
        order[j + 1] = x;
    }
    *K = n;
}

static void columnar_enc(const int in[], int n, const int order[], int K, int out[]) {
    int R = (n + K - 1) / K, rem = n % K, o = 0;
    for (int jj = 0; jj < K; jj++) {
        int c = order[jj], h = (rem == 0 || c < rem) ? R : R - 1;
        for (int r = 0; r < h; r++) out[o++] = in[r * K + c];
    }
}
static void columnar_dec(const int in[], int n, const int order[], int K, int out[]) {
    int R = (n + K - 1) / K, rem = n % K, pos = 0;
    for (int jj = 0; jj < K; jj++) {
        int c = order[jj], h = (rem == 0 || c < rem) ? R : R - 1;
        for (int r = 0; r < h; r++) out[r * K + c] = in[pos++];
    }
}

// ---------------------------------------------------------------- digraphic layers
typedef void (*PairFn)(int a, int b, int kk, int *x, int *y);
static void slide_pair(int p1, int p2, int kk, int *x, int *y) {
    if (m26(p2 - p1) == kk) { *x = (p1 + 1) % 26; *y = (p2 + 1) % 26; } else { *x = m26(p2 - kk); *y = (p1 + kk) % 26; }
}
static void unslide_pair(int c1, int c2, int kk, int *x, int *y) {
    if (m26(c2 - c1) == kk) { *x = (c1 + 25) % 26; *y = (c2 + 25) % 26; } else { *x = m26(c2 - kk); *y = (c1 + kk) % 26; }
}

static void slide_run(const K4Layer *L, const int in[], int n, int out[], int dec) {
    const int *alph = L->alph;
    int inv[26], kw0 = 0, nkw = L->nkw;
    const int *kw = nkw ? L->kw : &kw0;
    if (nkw == 0) nkw = 1;
    for (int i = 0; i < 26; i++) inv[alph[i]] = i;
    PairFn f = dec ? unslide_pair : slide_pair;
    int w = L->width > 0 ? L->width : 1;
    if (L->kind == K4L_HSLIDE) {
        for (int i = 0; i < n; i += 2) {
            int kk = inv[kw[(i >> 1) % nkw]];
            if (i + 1 < n) { int x, y; f(inv[in[i]], inv[in[i + 1]], kk, &x, &y); out[i] = alph[x]; out[i + 1] = alph[y]; }
            else out[i] = alph[dec ? m26(inv[in[i]] - kk) : (inv[in[i]] + kk) % 26];
        }
        return;
    }
    int gap = L->kind == K4L_VSLIDEGAP ? L->gap : 1;
    for (int i = 0; i < n; i++) {
        int row = i / w;
        if (row % (2 * gap) >= gap) continue;
        int j = i + gap * w, col = i % w, kk = inv[kw[col % nkw]];
        if (j < n) { int x, y; f(inv[in[i]], inv[in[j]], kk, &x, &y); out[i] = alph[x]; out[j] = alph[y]; }
        else out[i] = alph[dec ? m26(inv[in[i]] - kk) : (inv[in[i]] + kk) % 26];
    }
}

static const int HILL_INV[26] = { 0,1,0,9,0,21,0,15,0,3,0,19,0,0,0,7,0,23,0,11,0,5,0,17,0,25 };

static void vhill_run(const K4Layer *L, const int in[], int n, int out[], int dec) {
    int a = L->a, b = L->b, c = L->c, d = L->d, w = L->width > 0 ? L->width : 1;
    if (dec) {
        int det = m26(a * d - b * c), di = HILL_INV[det];
        int ia = (d * di) % 26, ib = ((26 - b) * di) % 26, ic = ((26 - c) * di) % 26, id = (a * di) % 26;
        a = ia; b = ib; c = ic; d = id;
    }
    for (int i = 0; i < n; i++) {
        int row = i / w;
        if (row % 2 != 0) continue;
        if (i + w < n) { int x = in[i], y = in[i + w]; out[i] = (a * x + b * y) % 26; out[i + w] = (c * x + d * y) % 26; }
        else out[i] = dec ? m26(in[i] - L->tail) : (in[i] + L->tail) % 26;
    }
}

static void frac_run(const K4Layer *L, const int in[], int n, int out[], int dec) {
    const int *alph = L->alph;
    int inv[26];
    for (int i = 0; i < 26; i++) inv[alph[i]] = i;
    int wide = !L->shape13x2;
#define BIT(ch) (wide ? inv[ch] / 13 : inv[ch] % 2)
#define PART(ch) (wide ? inv[ch] % 13 : inv[ch] / 2)
#define LETTER(b, q) (wide ? alph[(b) * 13 + (q)] : alph[(q) * 2 + (b)])
    static _Thread_local int bits[MAX_CIPHER_LENGTH];
    for (int i = 0; i < n; i++) {
        int w = L->width > 0 ? L->width : n, r0 = (i / w) * w, len = (w < n - r0) ? w : n - r0;
        int src = r0 + ((i - r0 + L->shift) % len);
        if (!dec) out[i] = LETTER(BIT(in[src]), PART(in[i]));
        else bits[src] = BIT(in[i]);
    }
    if (dec) for (int i = 0; i < n; i++) out[i] = LETTER(bits[i], PART(in[i]));
#undef BIT
#undef PART
#undef LETTER
}

static void colmtf_run(const K4Layer *L, const int in[], int n, int out[], int dec) {
    const int *base = L->alph;
    int w = L->width > 0 ? L->width : 1;
    static _Thread_local int lists[400][26];
    if (w > 400) w = 400;
    for (int c = 0; c < w; c++) memcpy(lists[c], base, sizeof(int) * 26);
    for (int i = 0; i < n; i++) {
        int *a = lists[i % w], idx, ch;
        if (!dec) { idx = 0; while (a[idx] != in[i]) idx++; ch = in[i]; out[i] = idx; }
        else { idx = in[i]; ch = a[idx]; out[i] = ch; }
        for (int k = idx; k > 0; k--) a[k] = a[k - 1];
        a[0] = ch;
    }
}

void k4l_layer_run(const K4Layer *L, const int in[], int n, int out[], int dec) {
    switch (L->kind) {
    case K4L_AUTOKEY: case K4L_AUTOKEY2: case K4L_PERIODIC: case K4L_TABLEAU: case K4L_INTERRUPTED:
        tableau_run(L, in, n, out, dec); return;
    case K4L_ROUTE: {
        static _Thread_local int perm[MAX_CIPHER_LENGTH];
        route_perm(n, L, perm);
        bool fwd = (!dec) != (L->inverse != 0);               // applyPerm: out[i] = t[perm[i]]
        if (fwd) for (int i = 0; i < n; i++) out[i] = in[perm[i]];
        else     for (int i = 0; i < n; i++) out[perm[i]] = in[i];
        return;
    }
    case K4L_COLUMNAR: case K4L_COLWRITE: {
        const int *order = L->kw; int K = L->nkw;
        if (K < 1) { memcpy(out, in, sizeof(int) * (size_t) n); return; }
        bool enc_dir = (L->kind == K4L_COLUMNAR) ? !dec : dec;
        if (enc_dir) columnar_enc(in, n, order, K, out); else columnar_dec(in, n, order, K, out);
        return;
    }
    case K4L_FRAC: frac_run(L, in, n, out, dec); return;
    case K4L_VHILL: vhill_run(L, in, n, out, dec); return;
    case K4L_VSLIDE: case K4L_VSLIDEGAP: case K4L_HSLIDE: slide_run(L, in, n, out, dec); return;
    case K4L_MTF: case K4L_MTB: {
        int mode = L->kind == K4L_MTF ? MTF_FRONT : MTF_BACK;
        if (!dec) mtf_encrypt(in, n, L->alph, mode, out); else mtf_decrypt(in, n, L->alph, mode, out);
        return;
    }
    case K4L_COLMTF: colmtf_run(L, in, n, out, dec); return;
    }
}

void k4l_encrypt(const K4Layer layers[], int nl, const int pt[], int n, int ct[]) {
    static _Thread_local int tmp[MAX_CIPHER_LENGTH];
    memcpy(tmp, pt, sizeof(int) * (size_t) n);
    for (int j = 0; j < nl; j++) { k4l_layer_run(&layers[j], tmp, n, ct, 0); memcpy(tmp, ct, sizeof(int) * (size_t) n); }
}
void k4l_decrypt(const K4Layer layers[], int nl, const int ct[], int n, int pt[]) {
    static _Thread_local int tmp[MAX_CIPHER_LENGTH];
    memcpy(tmp, ct, sizeof(int) * (size_t) n);
    for (int j = nl - 1; j >= 0; j--) { k4l_layer_run(&layers[j], tmp, n, pt, 1); memcpy(tmp, pt, sizeof(int) * (size_t) n); }
}
