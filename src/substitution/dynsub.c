// Dynamic Substitution primitives -- see dynsub.h. Mirrors dynSubEncrypt / dynSubDecrypt of the
// cipher generator exactly (pinned by tests/test_dynsub.c).

#include "dynsub.h"

void dynsub_encrypt(const int pt[], int n, const int T0[26], const int conf[], int L, int ct[]) {
    int T[26];
    memcpy(T, T0, sizeof T);
    for (int i = 0, r = 0; i < n; i++) {
        int x = pt[i], j = conf[r];
        ct[i] = T[x];
        int t = T[x]; T[x] = T[j]; T[j] = t;
        if (++r == L) r = 0;
    }
}

void dynsub_decrypt(const int ct[], int n, const int T0[26], const int conf[], int L, int pt[]) {
    int T[26], inv[26];
    memcpy(T, T0, sizeof T);
    for (int x = 0; x < 26; x++) inv[T[x]] = x;
    for (int i = 0, r = 0; i < n; i++) {
        int x = inv[ct[i]], j = conf[r];
        pt[i] = x;
        int y = T[x], yj = T[j];
        T[x] = yj; T[j] = y;
        inv[yj] = x; inv[y] = j;
        if (++r == L) r = 0;
    }
}
