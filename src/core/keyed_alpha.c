// Variable-length keyword-structured keyed alphabets -- see keyed_alpha.h.

#include "keyed_alpha.h"

void ka_normalize(int alpha[], int n, int k) {
    int used[MAX_ALPHABET_SIZE] = {0};
    for (int i = 0; i < k; i++) used[alpha[i]] = 1;
    int w = k;
    for (int c = 0; c < n; c++) if (!used[c]) alpha[w++] = c;
}

void ka_random(int alpha[], int n, int k) {
    if (k > n) k = n;
    int pool[MAX_ALPHABET_SIZE];
    for (int i = 0; i < n; i++) pool[i] = i;
    for (int i = 0; i < k; i++) {
        int j = i + rand_int(0, n - i);
        int t = pool[i]; pool[i] = pool[j]; pool[j] = t;
        alpha[i] = pool[i];
    }
    ka_normalize(alpha, n, k);
}

void ka_perturb(int alpha[], int n, int *k, int kmin, int kmax) {
    int kk = *k;
    if (kmax > n) kmax = n;
    if (kmin < 0) kmin = 0;
    if (kmax > kmin && frand() < 0.1) {
        if ((frand() < 0.5 && kk < kmax) || kk <= kmin) {
            // Grow: append a tail letter to the keyword.
            int j = kk + rand_int(0, n - kk);
            int t = alpha[j];
            for (int m = j; m > kk; m--) alpha[m] = alpha[m - 1];
            alpha[kk] = t;
            kk++;
        } else {
            // Shrink: drop the last keyword letter back into the tail.
            kk--;
            ka_normalize(alpha, n, kk);
        }
        *k = kk;
        return;
    }
    if (kk <= 0) {                        // straight alphabet: the only move is to grow
        if (kmax > 0) { int j = rand_int(0, n); int t = alpha[j];
            for (int m = j; m > 0; m--) alpha[m] = alpha[m - 1];
            alpha[0] = t; *k = 1; }
        return;
    }
    if (kk >= n) {                        // the whole alphabet is the keyword: swap two cells
        int i = rand_int(0, n), j = rand_int(0, n);
        int t = alpha[i]; alpha[i] = alpha[j]; alpha[j] = t;
        return;
    }
    // The perturbate_keyword move (scoring.c), inlined so primitive tests need not link scoring.c.
    if (frand() < 0.2) {                  // swap two keyword letters
        int i = rand_int(0, kk), j = rand_int(0, kk);
        int t = alpha[i]; alpha[i] = alpha[j]; alpha[j] = t;
    } else {                              // exchange a keyword letter with a tail letter
        int i = rand_int(0, kk), j = rand_int(kk, n);
        alpha[i] = alpha[j];
        ka_normalize(alpha, n, kk);
    }
}

int ka_from_string(const char *kw, int alpha[], int n) {
    int used[MAX_ALPHABET_SIZE] = {0};
    int k = 0;
    for (const char *p = kw; p && *p; p++) {
        int c = toupper((unsigned char) *p) - 'A';
        if (c < 0 || c >= n || used[c]) continue;
        used[c] = 1;
        alpha[k++] = c;
    }
    ka_normalize(alpha, n, k);
    return k;
}

void ka_keyword_string(const int alpha[], int k, char out[]) {
    for (int i = 0; i < k; i++) out[i] = (char) ('A' + alpha[i]);
    out[k] = '\0';
}
