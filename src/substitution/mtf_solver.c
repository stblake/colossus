#include "mtf_solver.h"
#include "mtf.h"
#include "aristocrat_solver.h"

// =====================================================================
//  Move-to-Front / Move-to-Back substitution (TYPE mtf)
// =====================================================================
//
// mtf.h proves the reduction: decoding with the STRAIGHT starting alphabet gives T = pi(P), a fixed
// monoalphabetic image of the plaintext, because the list moves are position-only. So the solve is
//
//   1. T_mode = mtf_decrypt(C, identity, mode) for MTF and MTB (-mtfmode front|back pins one);
//   2. pick the mode by the IoC of T (the true mode's T is a monoalphabetic English image, IoC
//      ~0.066; the wrong mode scrambles it towards ~0.04);
//   3. solve T as a Patristocrat with the shared Aristocrat core (free 26-permutation, incremental
//      fast path), giving P;
//   4. report the starting keyed alphabet: slot k of the straight decode holds letter k, and the
//      true list held the plaintext letter p with pi(p) = k there, i.e. A[k] = pi^-1(k).
//
// This replaces a cascading self-modifying search with a plain monoalphabetic one, so MTF/MTB is
// exactly as hard as a Patristocrat of the same length (~98% @ 60+ letters). The ">>>" summary
// line is the Aristocrat core's (run_tests parses the LAST ">>>" line), so the MTF mode and
// starting alphabet are printed on a human line before it.

static double ioc26(const int *t, int n) {
    int h[26] = {0};
    for (int i = 0; i < n; i++) h[t[i]]++;
    long s = 0;
    for (int c = 0; c < 26; c++) s += (long) h[c] * (h[c] - 1);
    return n > 1 ? (double) s / ((double) n * (n - 1)) : 0.0;
}

void solve_mtf(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs, SolveResult *result) {

    if (g_alpha != ALPHABET_SIZE) { printf("\n\nERROR: mtf needs the 26-letter alphabet.\n\n"); return; }
    static int letters[MAX_CIPHER_LENGTH], T[2][MAX_CIPHER_LENGTH];
    int n = 0;
    for (int i = 0; i < cipher_len; i++) if (cipher_indices[i] >= 0) letters[n++] = cipher_indices[i];
    if (n < 4) { printf("\n\nERROR: ciphertext too short for mtf.\n\n"); return; }

    int ident[26];
    for (int i = 0; i < 26; i++) ident[i] = i;
    double ioc[2] = { -1, -1 };
    for (int m = 0; m < 2; m++) {
        if (cfg->mtf_mode >= 0 && cfg->mtf_mode != m) continue;
        mtf_decrypt(letters, n, ident, m, T[m]);
        ioc[m] = ioc26(T[m], n);
    }
    int mode = (ioc[MTF_BACK] > ioc[MTF_FRONT]) ? MTF_BACK : MTF_FRONT;
    printf("\nmtf: straight-alphabet decode IoC front=%.4f back=%.4f -> move-to-%s; solving the image as a Patristocrat\n",
        ioc[0], ioc[1], mode == MTF_FRONT ? "front" : "back");

    // Hand T to the Aristocrat core as a Patristocrat (same budget profile; see the registry).
    ColossusConfig sub = *cfg;
    sub.cipher_type = PATRISTOCRAT;
    SolveResult local;
    SolveResult *res = result ? result : &local;
    memset(res, 0, sizeof *res);
    (void) ciphertext_str;
    solve_aristocrat(ciphertext_str, cribtext_str, &sub, shared, T[mode], n,
                     crib_indices, crib_positions, n_cribs, res);
    if (res->solved) res->cipher_type = cfg->cipher_type;

    // Starting keyed alphabet: A[k] = the plaintext letter whose image is k ('?' if never seen).
    if (res->solved && res->decrypted_len == n) {
        char A[27];
        for (int k = 0; k < 26; k++) A[k] = '?';
        A[26] = '\0';
        for (int i = 0; i < n; i++) A[T[mode][i]] = (char) ('A' + res->decrypted[i]);
        printf("mtf: mode=move-to-%s  starting alphabet (? = letter never used) = %s\n",
            mode == MTF_FRONT ? "front" : "back", A);
    }
}
