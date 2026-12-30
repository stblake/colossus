// Move-to-Front / Move-to-Back substitution primitives -- see mtf.h.

#include "mtf.h"

static void mtf_move(int list[26], int idx, int mode) {
    int x = list[idx];
    if (mode == MTF_FRONT) { for (int k = idx; k > 0; k--) list[k] = list[k - 1]; list[0] = x; }
    else                   { for (int k = idx; k < 25; k++) list[k] = list[k + 1]; list[25] = x; }
}

void mtf_encrypt(const int pt[], int n, const int alpha[26], int mode, int ct[]) {
    int list[26];
    memcpy(list, alpha, sizeof list);
    for (int i = 0; i < n; i++) {
        int idx = 0;
        while (list[idx] != pt[i]) idx++;
        ct[i] = idx;
        mtf_move(list, idx, mode);
    }
}

void mtf_decrypt(const int ct[], int n, const int alpha[26], int mode, int pt[]) {
    int list[26];
    memcpy(list, alpha, sizeof list);
    for (int i = 0; i < n; i++) {
        int idx = ct[i];
        pt[i] = list[idx];
        mtf_move(list, idx, mode);
    }
}
