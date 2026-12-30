// Position-offset polyalphabetic primitives -- see posoffset.h.

#include "posoffset.h"
#include "keyed_alpha.h"

const PoffScheme POFF_SCHEMES[POFF_N_SCHEMES] = {
    { POFF_BASE_VIG,   POFF_PLACE_CT,  "vigenere"     },
    { POFF_BASE_BEAU,  POFF_PLACE_CT,  "beaufort"     },
    { POFF_BASE_PORTA, POFF_PLACE_KEY, "porta"        },
    { POFF_BASE_AUTO,  POFF_PLACE_CT,  "autokey"      },
    { POFF_BASE_Q1,    POFF_PLACE_CT,  "quagmire1"    },
    { POFF_BASE_Q1,    POFF_PLACE_PT,  "quagmire1_pt" },
    { POFF_BASE_Q2,    POFF_PLACE_CT,  "quagmire2"    },
    { POFF_BASE_Q2,    POFF_PLACE_KEY, "quagmire2_key"},
    { POFF_BASE_Q3,    POFF_PLACE_CT,  "quagmire3"    },
    { POFF_BASE_Q3,    POFF_PLACE_PT,  "quagmire3_pt" },
    { POFF_BASE_Q3,    POFF_PLACE_KEY, "quagmire3_key"},
    { POFF_BASE_Q4,    POFF_PLACE_CT,  "quagmire4"    },
    { POFF_BASE_Q4,    POFF_PLACE_PT,  "quagmire4_pt" },
    { POFF_BASE_Q4,    POFF_PLACE_KEY, "quagmire4_key"},
};

static int mod26(int v) { v %= 26; return v < 0 ? v + 26 : v; }
static int imod(int v, int m) { v %= m; return v < 0 ? v + m : v; }

int posoff_parse(const char *s, PosOffset *o) {
    // Normalise like the generator: drop "mod", '%', parens, whitespace, 'i'/'n'; ',' / ';' -> '+'.
    char buf[256];
    int w = 0;
    for (const char *p = s; p && *p && w < (int) sizeof(buf) - 1; p++) {
        char ch = (char) tolower((unsigned char) *p);
        if (ch == 'm' && p[1] && tolower((unsigned char) p[1]) == 'o' && p[2] &&
            tolower((unsigned char) p[2]) == 'd') { p += 2; continue; }
        if (ch == '%' || ch == '(' || ch == ')' || isspace((unsigned char) ch) ||
            ch == 'i' || ch == 'n') continue;
        if (ch == ',' || ch == ';') ch = '+';
        buf[w++] = ch;
    }
    buf[w] = '\0';
    o->nterms = 0;
    const char *p = buf;
    while (*p) {
        int sign = 1;
        while (*p == '+' || *p == '-') { if (*p == '-') sign = -sign; p++; }
        if (!isdigit((unsigned char) *p)) return -1;
        int a = 0;
        while (isdigit((unsigned char) *p)) a = a * 10 + (*p++ - '0');
        int coef = sign, modulus = a;
        if (*p == '*') {
            p++;
            if (!isdigit((unsigned char) *p)) return -1;
            int b = 0;
            while (isdigit((unsigned char) *p)) b = b * 10 + (*p++ - '0');
            coef = sign * a; modulus = b;
        }
        if (modulus < 2 || mod26(coef) == 0) return -1;
        if (o->nterms >= POFF_MAX_TERMS) return -1;
        o->coef[o->nterms] = coef;
        o->modulus[o->nterms] = modulus;
        o->nterms++;
        if (*p && *p != '+' && *p != '-') return -1;
    }
    return o->nterms > 0 ? 0 : -1;
}

void posoff_format(const PosOffset *o, char *out) {
    int w = 0;
    out[0] = '\0';
    for (int t = 0; t < o->nterms; t++) {
        int a = o->coef[t] < 0 ? -o->coef[t] : o->coef[t];
        if (a == 1) w += sprintf(out + w, "%c%d", o->coef[t] < 0 ? '-' : '+', o->modulus[t]);
        else        w += sprintf(out + w, "%c%d*%d", o->coef[t] < 0 ? '-' : '+', a, o->modulus[t]);
    }
}

void posoff_offsets(const PosOffset *o, int n, int O[]) {
    for (int i = 0; i < n; i++) {
        int v = 0;
        for (int t = 0; t < o->nterms; t++) v += o->coef[t] * imod(i + o->origin, o->modulus[t]);
        O[i] = mod26(v);
    }
}

static const char *BASE_NAMES[POFF_N_BASES] = {
    "vigenere", "beaufort", "porta", "autokey", "quagmire1", "quagmire2", "quagmire3", "quagmire4"
};

int posoff_base_parse(const char *s) {
    if (!s) return -1;
    if (!strcmp(s, "vig") || !strcmp(s, "vigenere")) return POFF_BASE_VIG;
    if (!strcmp(s, "beau") || !strcmp(s, "beaufort")) return POFF_BASE_BEAU;
    if (!strcmp(s, "porta")) return POFF_BASE_PORTA;
    if (!strcmp(s, "auto") || !strcmp(s, "autokey")) return POFF_BASE_AUTO;
    if (!strcmp(s, "q1") || !strcmp(s, "quagmire1")) return POFF_BASE_Q1;
    if (!strcmp(s, "q2") || !strcmp(s, "quagmire2")) return POFF_BASE_Q2;
    if (!strcmp(s, "q3") || !strcmp(s, "quagmire3")) return POFF_BASE_Q3;
    if (!strcmp(s, "q4") || !strcmp(s, "quagmire4")) return POFF_BASE_Q4;
    return -1;
}
const char *posoff_base_name(int base) {
    return (base >= 0 && base < POFF_N_BASES) ? BASE_NAMES[base] : "?";
}
int posoff_place_parse(const char *s) {
    if (!s) return -1;
    if (!strcmp(s, "ct")) return POFF_PLACE_CT;
    if (!strcmp(s, "pt")) return POFF_PLACE_PT;
    if (!strcmp(s, "key")) return POFF_PLACE_KEY;
    return -1;
}
const char *posoff_place_name(int place) {
    return place == POFF_PLACE_PT ? "pt" : place == POFF_PLACE_KEY ? "key" : "ct";
}

int posoff_scheme_index(int base, int place) {
    // Fold equivalent placements (the generator's identity table).
    switch (base) {
    case POFF_BASE_VIG: case POFF_BASE_BEAU: case POFF_BASE_AUTO: place = POFF_PLACE_CT; break;
    case POFF_BASE_PORTA: place = POFF_PLACE_KEY; break;
    case POFF_BASE_Q1: if (place == POFF_PLACE_KEY) place = POFF_PLACE_CT; break;
    case POFF_BASE_Q2: if (place == POFF_PLACE_PT) place = POFF_PLACE_KEY; break;
    default: break;
    }
    for (int i = 0; i < POFF_N_SCHEMES; i++)
        if (POFF_SCHEMES[i].base == base && POFF_SCHEMES[i].place == place) return i;
    return -1;
}

void posoff_decrypt(int out[], const int ct[], int n, int base, int place,
                    const int AP[], const int AC[], const int shifts[], int P, const int O[]) {
    int ACinv[26];
    ka_invert(AC, ACinv, 26);
    if (base == POFF_BASE_AUTO) {
        for (int i = 0; i < n; i++) {
            int k = (i < P) ? shifts[i] : out[i - P];
            out[i] = mod26(ct[i] - O[i] - k);
        }
        return;
    }
    int j = 0;
    for (int i = 0; i < n; i++) {
        out[i] = posoff_dec1(ct[i], shifts[j], O[i], base, place, AP, ACinv);
        if (++j == P) j = 0;
    }
}

void posoff_encrypt(int out[], const int pt[], int n, int base, int place,
                    const int AP[], const int AC[], const int shifts[], int P, const int O[]) {
    int APinv[26];
    ka_invert(AP, APinv, 26);
    for (int i = 0; i < n; i++) {
        int s = (base == POFF_BASE_AUTO) ? (i < P ? shifts[i] : pt[i - P]) : shifts[i % P];
        int p = pt[i], o = O[i];
        switch (base) {
        case POFF_BASE_AUTO: case POFF_BASE_VIG:
            out[i] = mod26(p + s + o); break;
        case POFF_BASE_BEAU:
            out[i] = mod26(s - p + o); break;
        case POFF_BASE_PORTA: {
            int g = mod26(s + o) / 2;
            out[i] = (p < 13) ? 13 + (p + g) % 13 : mod26(((p - 13 - g) % 13 + 13) % 13);
            break;
        }
        default: {
            if (place == POFF_PLACE_PT) p = mod26(p + o);
            int idx = APinv[p] + s + (place == POFF_PLACE_KEY ? o : 0);
            int c = AC[mod26(idx)];
            if (place == POFF_PLACE_CT) c = mod26(c + o);
            out[i] = c;
        }
        }
    }
}

int posoff_key_from_words(int base, const char *kw1, const char *kw2, const char *ind,
                          int AP[], int AC[], int shifts[]) {
    for (int i = 0; i < 26; i++) AP[i] = AC[i] = i;
    int M[26], Minv[26], P = 0;
    switch (base) {
    case POFF_BASE_Q1: {
        ka_from_string(kw1, M, 26); ka_invert(M, Minv, 26);
        for (int i = 0; i < 26; i++) AP[i] = M[i];
        int anchor = Minv[0];
        for (const char *p = ind; *p; p++) if (isalpha((unsigned char) *p))
            shifts[P++] = mod26(toupper((unsigned char) *p) - 'A' - anchor);
        break;
    }
    case POFF_BASE_Q2: case POFF_BASE_Q3: {
        ka_from_string(kw1, M, 26); ka_invert(M, Minv, 26);
        for (int i = 0; i < 26; i++) { AC[i] = M[i]; if (base == POFF_BASE_Q3) AP[i] = M[i]; }
        for (const char *p = ind; *p; p++) if (isalpha((unsigned char) *p))
            shifts[P++] = Minv[toupper((unsigned char) *p) - 'A'];
        break;
    }
    case POFF_BASE_Q4: {
        int M2[26], M2inv[26];
        ka_from_string(kw1, M, 26); ka_from_string(kw2, M2, 26); ka_invert(M2, M2inv, 26);
        for (int i = 0; i < 26; i++) { AP[i] = M[i]; AC[i] = M2[i]; }
        for (const char *p = ind; *p; p++) if (isalpha((unsigned char) *p))
            shifts[P++] = M2inv[toupper((unsigned char) *p) - 'A'];
        break;
    }
    default:
        for (const char *p = ind; *p; p++) if (isalpha((unsigned char) *p))
            shifts[P++] = toupper((unsigned char) *p) - 'A';
        break;
    }
    return P;
}

void posoff_indicator_string(int base, const int AP[], const int AC[], const int shifts[],
                             int P, char out[]) {
    int APinv[26];
    ka_invert(AP, APinv, 26);
    for (int j = 0; j < P; j++) {
        int k;
        switch (base) {
        case POFF_BASE_Q1: k = mod26(shifts[j] + APinv[0]); break;
        case POFF_BASE_Q2: case POFF_BASE_Q3: case POFF_BASE_Q4: k = AC[shifts[j]]; break;
        default: k = shifts[j]; break;
        }
        out[j] = (char) ('A' + k);
    }
    out[P] = '\0';
}
