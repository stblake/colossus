//
// Running Key Cipher
//
// Vigenere-family cipher with a running-TEXT key (key length == message length). See
// running_key.h for the ACA construction and the family sign conventions. The four
// families reuse the exact tableau math of autokey.c / beaufort.c / porta.c, applied
// per position against key_stream[i] (no cycleword wrap).
//

#include "running_key.h"

// Running Key I-IV alphabet tables (setup-time, read-only during the search).
static int g_rkq_AP[26], g_rkq_APinv[26], g_rkq_AC[26], g_rkq_ACinv[26];

void rk_set_quag_alphabets(const int AP[], const int AC[]) {
    for (int i = 0; i < 26; i++) { g_rkq_AP[i] = AP[i]; g_rkq_AC[i] = AC[i]; }
    for (int i = 0; i < 26; i++) { g_rkq_APinv[AP[i]] = i; g_rkq_ACinv[AC[i]] = i; }
}

static inline int rkq_shift(int k, int family) {
    return (family == RK_Q1) ? (k - g_rkq_APinv[0] + 26) % 26 : g_rkq_ACinv[k];
}

// Encipher one plaintext letter p against key letter k.
int rk_encode_char(int p, int k, int family) {
    switch (family) {
    case RK_Q1: case RK_Q2: case RK_Q3: case RK_Q4:   // C = AC[APinv[P] + shift(K)]
        return g_rkq_AC[(g_rkq_APinv[p] + rkq_shift(k, family)) % 26];
    case RK_BEAUFORT:                                   // C = K - P (mod 26)
        return (k - p + g_alpha) % g_alpha;
    case RK_VARIANT:                                    // C = P - K (mod 26)
        return (p - k + g_alpha) % g_alpha;
    case RK_PORTA: {                                    // reciprocal, shift = K/2
        int shift = k / 2;
        if (p < 13) return (p + shift) % 13 + 13;
        return (p - 13 - shift + ALPHABET_SIZE) % 13;
    }
    case RK_VIGENERE:
    default:                                            // C = P + K (mod 26)
        return (p + k) % g_alpha;
    }
}

// Recover one plaintext letter from ciphertext letter c against key letter k.
int rk_decode_char(int c, int k, int family) {
    switch (family) {
    case RK_Q1: case RK_Q2: case RK_Q3: case RK_Q4:   // P = AP[ACinv[C] - shift(K)]
        return g_rkq_AP[(g_rkq_ACinv[c] - rkq_shift(k, family) + 26) % 26];
    case RK_BEAUFORT:                                   // P = K - C (mod 26)
        return (k - c + g_alpha) % g_alpha;
    case RK_VARIANT:                                    // P = C + K (mod 26)
        return (c + k) % g_alpha;
    case RK_PORTA: {                                    // reciprocal (identical to encode)
        int shift = k / 2;
        if (c < 13) return (c + shift) % 13 + 13;
        return (c - 13 - shift + ALPHABET_SIZE) % 13;
    }
    case RK_VIGENERE:
    default:                                            // P = C - K (mod 26)
        return (c - k + g_alpha) % g_alpha;
    }
}

int rk_key_from_pt(int c, int p, int family) {
    switch (family) {
    case RK_Q1: case RK_Q2: case RK_Q3: case RK_Q4: { // shift = ACinv[C] - APinv[P]
        int sh = (g_rkq_ACinv[c] - g_rkq_APinv[p] + 26) % 26;
        return (family == RK_Q1) ? (sh + g_rkq_APinv[0]) % 26 : g_rkq_AC[sh];
    }
    case RK_BEAUFORT:                                   // p = k - c  =>  k = p + c
        return (p + c) % g_alpha;
    case RK_VARIANT:                                    // p = c + k  =>  k = p - c
        return (p - c + g_alpha) % g_alpha;
    case RK_PORTA: {                                    // p = porta(c, k), shift = k/2
        int shift = (c < 13) ? (((p - 13 - c) % 13) + 13) % 13
                             : (((c - 13 - p) % 13) + 13) % 13;
        return 2 * shift;                              // even representative of the /2 fold
    }
    case RK_VIGENERE:
    default:                                            // p = c - k  =>  k = c - p
        return (c - p + g_alpha) % g_alpha;
    }
}

void running_key_encrypt(int out[], const int plain[], int len,
                         const int key_stream[], int family) {
    for (int i = 0; i < len; i++)
        out[i] = rk_encode_char(plain[i], key_stream[i], family);
}

void running_key_decrypt(int out[], const int cipher[], int len,
                         const int key_stream[], int family) {
    for (int i = 0; i < len; i++)
        out[i] = rk_decode_char(cipher[i], key_stream[i], family);
}

const char *rk_family_name(int family) {
    switch (family) {
    case RK_BEAUFORT: return "Beaufort";
    case RK_VARIANT:  return "Variant";
    case RK_PORTA:    return "Porta";
    case RK_Q1:       return "Quagmire I";
    case RK_Q2:       return "Quagmire II";
    case RK_Q3:       return "Quagmire III";
    case RK_Q4:       return "Quagmire IV";
    case RK_VIGENERE:
    default:          return "Vigenere";
    }
}
