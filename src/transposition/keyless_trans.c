// Keyless / small-parameter transposition primitives -- see keyless_trans.h. Each mirrors the
// cipher generator's JS exactly (pinned by tests/test_keyless_trans.c).

#include "keyless_trans.h"

static const char *VNAMES[KT_N_VARIANTS] = {
    "skip", "reverse", "pairswap", "faro", "josephus", "route", "scytale", "scytalefaces",
    "knight", "inscription", "revwords", "wordcol", "nullnth"
};
static const char *RNAMES[KT_N_ROUTES] = {
    "spiral", "spiral-ccw", "snake", "columns", "snake-columns", "diagonal", "columns-up-rtl"
};
static const char *ROTNAMES[KT_N_ROT] = { "CW90", "CW180", "CW270" };

const char *kt_variant_name(int v) { return (v >= 0 && v < KT_N_VARIANTS) ? VNAMES[v] : "?"; }
const char *kt_route_name(int r)   { return (r >= 0 && r < KT_N_ROUTES) ? RNAMES[r] : "?"; }
const char *kt_rot_name(int r)     { return (r >= 0 && r < KT_N_ROT) ? ROTNAMES[r] : "?"; }
int kt_variant_parse(const char *s) {
    for (int v = 0; v < KT_N_VARIANTS; v++) if (!strcmp(s, VNAMES[v])) return v;
    return -1;
}

int kt_factorial(int K) { int f = 1; for (int i = 2; i <= K; i++) f *= i; return f; }

void kt_perm_unrank(int K, int rank, int out[]) {
    int pool[16];
    for (int i = 0; i < K; i++) pool[i] = i;
    for (int i = 0; i < K; i++) {
        int f = kt_factorial(K - 1 - i), idx = rank / f;
        rank %= f;
        out[i] = pool[idx];
        for (int j = idx; j < K - 1 - i; j++) pool[j] = pool[j + 1];
    }
}

void kt_apply(const int pt[], int n, const int perm[], int ct[]) {
    for (int j = 0; j < n; j++) ct[j] = pt[perm[j]];
}
void kt_invert(const int ct[], int n, const int perm[], int pt[]) {
    for (int j = 0; j < n; j++) pt[perm[j]] = ct[j];
}

int kt_null_nth(const int ct[], int len, int n, int pos, int out[]) {
    int m = 0;
    for (int i = 0; i < len; i++) if (i % n == pos - 1) out[m++] = ct[i];
    return m;
}

// --- route order (routeOrder in ciphers_collection.js): cells of a W-wide grid, filtered < n ---
static int route_order(int n, int W, int route, int out[]) {
    int H = (n + W - 1) / W; if (H < 1) H = 1;
    int m = 0;
#define PUSH(r, c) do { int _cell = (r) * W + (c); if (_cell < n) out[m++] = _cell; } while (0)
    switch (route) {
    case KT_ROUTE_COLUMNS:
        for (int c = 0; c < W; c++) for (int r = 0; r < H; r++) PUSH(r, c);
        break;
    case KT_ROUTE_COLUMNS_UP_RTL:
        for (int c = W - 1; c >= 0; c--) for (int r = H - 1; r >= 0; r--) PUSH(r, c);
        break;
    case KT_ROUTE_SNAKE:
        for (int r = 0; r < H; r++) for (int j = 0; j < W; j++) PUSH(r, (r % 2) ? W - 1 - j : j);
        break;
    case KT_ROUTE_SNAKE_COLUMNS:
        for (int c = 0; c < W; c++) for (int j = 0; j < H; j++) PUSH((c % 2) ? H - 1 - j : j, c);
        break;
    case KT_ROUTE_DIAGONAL:
        for (int d = 0; d <= W + H - 2; d++) for (int r = 0; r < H; r++) { int c = d - r; if (c >= 0 && c < W) PUSH(r, c); }
        break;
    default: {
        int top = 0, bottom = H - 1, left = 0, right = W - 1;
        int cw = (route == KT_ROUTE_SPIRAL);
        while (top <= bottom && left <= right) {
            if (cw) {
                for (int c = left; c <= right; c++) PUSH(top, c);
                top++;
                for (int r = top; r <= bottom; r++) PUSH(r, right);
                right--;
                if (top <= bottom) { for (int c = right; c >= left; c--) PUSH(bottom, c); bottom--; }
                if (left <= right) { for (int r = bottom; r >= top; r--) PUSH(r, left); left++; }
            } else {
                for (int r = top; r <= bottom; r++) PUSH(r, left);
                left++;
                for (int c = left; c <= right; c++) PUSH(bottom, c);
                bottom--;
                if (left <= right) { for (int r = bottom; r >= top; r--) PUSH(r, right); right--; }
                if (top <= bottom) { for (int c = right; c >= left; c--) PUSH(top, c); top++; }
            }
        }
    }
    }
#undef PUSH
    return m;
}

// --- inscription + rotation (K3): grids filled / read COLUMN-major ---
static void rotate_cw(const int *g, int rows, int cols, int *out) {       // out is cols x rows
    for (int r = 0; r < rows; r++) for (int c = 0; c < cols; c++) out[c * rows + (rows - 1 - r)] = g[r * cols + c];
}
static void rotate(int *g, int *rows, int *cols, int rot, int *tmp) {
    int times = rot + 1;                                                  // CW90 x1, x2, x3
    for (int t = 0; t < times; t++) {
        rotate_cw(g, *rows, *cols, tmp);
        int R = *rows; *rows = *cols; *cols = R;
        memcpy(g, tmp, sizeof(int) * (size_t) (*rows) * (*cols));
    }
}
static void fill_colmajor(const int *src, int rows, int cols, int *g) {
    int i = 0;
    for (int c = 0; c < cols; c++) for (int r = 0; r < rows; r++) g[r * cols + c] = src[i++];
}
static void read_colmajor(const int *g, int rows, int cols, int *dst) {
    int i = 0;
    for (int c = 0; c < cols; c++) for (int r = 0; r < rows; r++) dst[i++] = g[r * cols + c];
}

int kt_perm(int variant, int n, const int p[4], const int *wl, int nw, int perm[]) {
    if (n <= 0) return -1;
    switch (variant) {
    case KT_SKIP: {
        int stride = ((p[0] % n) + n) % n;
        static _Thread_local unsigned char visited[MAX_CIPHER_LENGTH];
        memset(visited, 0, (size_t) n);
        int oi = 0;
        for (int s = 0; s < n; s++) {
            if (visited[s]) continue;
            int q = s;
            do { perm[oi++] = q; visited[q] = 1; q = (q + stride) % n; } while (q != s);
        }
        return 0;
    }
    case KT_REVERSE:
        for (int j = 0; j < n; j++) perm[j] = n - 1 - j;
        return 0;
    case KT_PAIRSWAP:
        for (int j = 0; j < n; j++) perm[j] = ((j ^ 1) < n) ? (j ^ 1) : j;
        return 0;
    case KT_FARO: {
        int kind = p[0], times = p[1];
        int h = kind == 0 ? (n + 1) / 2 : n / 2;
        static _Thread_local int fp[MAX_CIPHER_LENGTH], idx[MAX_CIPHER_LENGTH], tmp[MAX_CIPHER_LENGTH];
        // faroPerm: interleave A = 0..h-1 and B = h..n-1, first = A for 'out', B for 'in'.
        int na = h, nb = n - h, m = 0;
        for (int i = 0; m < n; i++) {
            if (kind == 0) { if (i < na) fp[m++] = i; if (i < nb && m < n) fp[m++] = h + i; }
            else           { if (i < nb) fp[m++] = h + i; if (i < na && m < n) fp[m++] = i; }
        }
        for (int i = 0; i < n; i++) idx[i] = i;
        for (int t = 0; t < times; t++) { for (int j = 0; j < n; j++) tmp[j] = idx[fp[j]]; memcpy(idx, tmp, sizeof(int) * (size_t) n); }
        memcpy(perm, idx, sizeof(int) * (size_t) n);
        return 0;
    }
    case KT_JOSEPHUS: {
        int k = p[0];
        if (k < 1) return -1;
        static _Thread_local int ring[MAX_CIPHER_LENGTH];
        int len = n, i = 0;
        for (int t = 0; t < n; t++) ring[t] = t;
        for (int o = 0; o < n; o++) {
            i = (i + k - 1) % len;
            perm[o] = ring[i];
            for (int t = i; t < len - 1; t++) ring[t] = ring[t + 1];
            len--;
        }
        return 0;
    }
    case KT_ROUTE:
        if (p[0] < 2) return -1;
        return route_order(n, p[0], p[1], perm) == n ? 0 : -1;
    case KT_SCYTALE: {
        if (p[0] < 2) return -1;
        int W = (n + p[0] - 1) / p[0]; if (W < 1) W = 1;
        return route_order(n, W, KT_ROUTE_COLUMNS, perm) == n ? 0 : -1;
    }
    case KT_SCYTALE_FACES: {
        // columnarEncryptRaw with the identity order: ct = columns read left to right.
        int K = p[0];
        if (K < 2 || K > n) return -1;
        int R = (n + K - 1) / K, rem = n % K, m = 0;
        for (int c = 0; c < K; c++) {
            int h = (rem == 0 || c < rem) ? R : R - 1;
            for (int r = 0; r < h; r++) perm[m++] = r * K + c;
        }
        return 0;
    }
    case KT_KNIGHT: {
        int rows = p[0], cols = p[1], down = p[2], right = p[3], B = rows * cols;
        if (rows < 2 || cols < 2 || B > MAX_CIPHER_LENGTH) return -1;
        static _Thread_local int walk[MAX_CIPHER_LENGTH], pos[MAX_CIPHER_LENGTH];
        static _Thread_local unsigned char seen[MAX_CIPHER_LENGTH];
        memset(seen, 0, (size_t) B);
        int r = 0, c = 0;
        for (int i = 0; i < B; i++) {
            int cell = r * cols + c;
            if (seen[cell]) return -1;
            seen[cell] = 1; walk[i] = cell;
            r = (r + down) % rows; c = (c + right) % cols;
        }
        // placementPerm(walk, rowMajor, m) per block: plaintext k lands in cell walk[k]; read rows.
        int o = 0;
        for (int base = 0; base < n; base += B) {
            int m = (n - base < B) ? n - base : B;
            for (int cell = 0; cell < B; cell++) pos[cell] = -1;
            for (int k = 0; k < m; k++) pos[walk[k]] = k;
            for (int cell = 0; cell < B; cell++) if (pos[cell] >= 0) perm[o++] = base + pos[cell];
        }
        return 0;
    }
    case KT_INSCRIPTION: {
        int rows1 = p[0], rot1 = p[1], rows2 = p[2], rot2 = p[3];
        if (rows1 < 1 || rows2 < 1 || n % rows1 || n % rows2) return -1;
        int cols1 = n / rows1, cols2 = n / rows2;
        static _Thread_local int a[MAX_CIPHER_LENGTH], g[MAX_CIPHER_LENGTH], t[MAX_CIPHER_LENGTH];
        for (int i = 0; i < n; i++) a[i] = i;
        int R = rows1, C = cols1;
        fill_colmajor(a, R, C, g);
        rotate(g, &R, &C, rot1, t);
        read_colmajor(g, R, C, a);
        R = rows2; C = cols2;
        fill_colmajor(a, R, C, g);
        rotate(g, &R, &C, rot2, t);
        read_colmajor(g, R, C, perm);
        return 0;
    }
    case KT_REVWORDS: {
        int base = 0;
        for (int w = 0; w < nw; w++) {
            for (int j = 0; j < wl[w]; j++) perm[base + j] = base + wl[w] - 1 - j;
            base += wl[w];
        }
        return base == n ? 0 : -1;
    }
    case KT_WORDCOL: {
        int K = p[0], order[16];
        if (K < 2 || K > 8) return -1;
        kt_perm_unrank(K, p[1], order);
        int base = 0;
        for (int w = 0; w < nw; w++) {
            int L = wl[w], R = (L + K - 1) / K, rem = L % K, m = 0;
            for (int jj = 0; jj < K; jj++) {
                int c = order[jj];
                if (c >= L) continue;
                int h = (rem == 0 || c < rem) ? R : R - 1;
                for (int r = 0; r < h; r++) perm[base + m++] = base + r * K + c;
            }
            base += L;
        }
        return base == n ? 0 : -1;
    }
    default:
        return -1;
    }
}
