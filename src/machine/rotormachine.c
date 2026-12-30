// Rotor / pin-and-lug machines -- see rotormachine.h. Exact ports of the cipher generator's typex,
// m209 and SIGABA (pinned by tests/test_rotormachine.c).

#include "rotormachine.h"

static const char *RMN[RM_N_VARIANTS] = { "typex", "m209", "sigaba" };
const char *rm_variant_name(int v) { return (v >= 0 && v < RM_N_VARIANTS) ? RMN[v] : "?"; }
int rm_variant_parse(const char *s) {
    for (int v = 0; v < RM_N_VARIANTS; v++) if (!strcmp(s, RMN[v])) return v;
    if (!strcmp(s, "m-209") || !strcmp(s, "hagelin")) return RM_M209;
    return -1;
}

static inline int m26(int v) { v %= 26; return v < 0 ? v + 26 : v; }

// ------------------------------------------------------------------------ Typex
typedef struct { int map[26], inv[26], step[26], pos; } TxRotor;

void typex_run(const TypexKey *k, const int in[], int n, int out[]) {
    TxRotor R[5];                     // built left to right, used right to left (index 0 = rightmost)
    for (int i = 0; i < 5; i++) {
        TxRotor *r = &R[4 - i];
        int w[26];
        if (k->reversed[i]) {         // typexReverseWiring
            for (int q = 0; q < 26; q++) { int input = m26(26 - k->wiring[i][q]); w[input] = m26(26 - q); }
        } else memcpy(w, k->wiring[i], sizeof w);
        for (int q = 0; q < 26; q++) { r->map[q] = w[q]; r->inv[w[q]] = q; }
        int rs = k->rings[i] - 1;
        memset(r->step, 0, sizeof r->step);
        for (int s = 0; s < k->nsteps[i]; s++) r->step[m26(k->steps[i][s] - rs)] = 1;
        r->pos = m26(k->pos[i] - rs);
    }
    int pmap[26], pinv[26];
    for (int q = 0; q < 26; q++) { pmap[q] = m26(26 - k->plug[q]); pinv[pmap[q]] = q; }
    for (int t = 0; t < n; t++) {
        TxRotor *fast = &R[2], *mid = &R[3], *slow = &R[4];
        fast->pos = (fast->pos + 1) % 26;
        if (fast->step[fast->pos] || mid->step[(mid->pos + 1) % 26]) {
            mid->pos = (mid->pos + 1) % 26;
            if (mid->step[mid->pos]) slow->pos = (slow->pos + 1) % 26;
        }
        int c = pmap[in[t]];
        for (int i = 0; i < 5; i++) c = m26(R[i].map[(c + R[i].pos) % 26] - R[i].pos);
        c = k->reflector[c];
        for (int i = 4; i >= 0; i--) c = m26(R[i].inv[(c + R[i].pos) % 26] - R[i].pos);
        out[t] = pinv[c];
    }
}

static int letters_of(const char *s, int *out, int cap) {
    int n = 0;
    for (const char *p = s; p && *p && n < cap; p++) if (isalpha((unsigned char) *p)) out[n++] = toupper((unsigned char) *p) - 'A';
    return n;
}

int typex_parse(TypexKey *k, const char *rotors, const char *reversed, const char *rings,
                const char *positions, const char *reflector, const char *plugboard) {
    memset(k, 0, sizeof *k);
    // rotors: 5 specs "WIRING<STEPS" separated by commas / newlines / '|'
    const char *p = rotors; int r = 0;
    while (p && *p && r < 5) {
        while (*p && (*p == ',' || *p == '\n' || *p == '|' || *p == ' ')) p++;
        if (!*p) break;
        int wlen = 0, slen = 0, insteps = 0;
        for (; *p && *p != ',' && *p != '\n' && *p != '|'; p++) {
            if (*p == '<') { insteps = 1; continue; }
            if (!isalpha((unsigned char) *p)) continue;
            int v = toupper((unsigned char) *p) - 'A';
            if (insteps) { if (slen < 26) k->steps[r][slen++] = v; }
            else if (wlen < 26) k->wiring[r][wlen++] = v;
        }
        if (wlen != 26) return -1;
        k->nsteps[r] = slen;
        r++;
    }
    if (r != 5) return -1;
    for (int i = 0; i < 5; i++) k->reversed[i] = reversed && (reversed[i] == 'Y' || reversed[i] == 'y' || reversed[i] == '1');
    int nr = 0;
    for (const char *q = rings; q && *q && nr < 5; ) {
        if (isdigit((unsigned char) *q)) { int v = 0; while (isdigit((unsigned char) *q)) v = v * 10 + (*q++ - '0'); k->rings[nr++] = v; }
        else q++;
    }
    for (; nr < 5; nr++) k->rings[nr] = 1;
    if (letters_of(positions, k->pos, 5) != 5) return -1;
    int rp[26];
    if (letters_of(reflector, rp, 26) != 26) return -1;
    for (int i = 0; i < 26; i += 2) { k->reflector[rp[i]] = rp[i + 1]; k->reflector[rp[i + 1]] = rp[i]; }
    if (!plugboard || letters_of(plugboard, k->plug, 26) != 26) for (int i = 0; i < 26; i++) k->plug[i] = i;
    return 0;
}

// ------------------------------------------------------------------------ M-209
const int M209_LEN[6] = { 26, 25, 23, 21, 19, 17 };
static const int M209_GUIDE[6] = { 15, 14, 13, 12, 11, 10 };
static const char *M209_W[6] = { "ABCDEFGHIJKLMNOPQRSTUVWXYZ", "ABCDEFGHIJKLMNOPQRSTUVXYZ", "ABCDEFGHIJKLMNOPQRSTUVX",
                                 "ABCDEFGHIJKLMNOPQRSTU", "ABCDEFGHIJKLMNOPQRS", "ABCDEFGHIJKLMNOPQ" };

void m209_kicks(const M209Key *k, int n, int kicks[]) {
    int pos[6]; memcpy(pos, k->pos, sizeof pos);
    for (int t = 0; t < n; t++) {
        int eff[6];
        for (int i = 0; i < 6; i++) eff[i] = k->pins[i][(pos[i] + M209_GUIDE[i]) % M209_LEN[i]];
        int count = 0;
        for (int b = 0; b < k->nbars; b++) {
            int hit = 0;
            for (int l = 0; l < k->barlen[b]; l++) if (eff[k->bars[b][l]]) hit = 1;
            count += hit;
        }
        kicks[t] = count;
        for (int i = 0; i < 6; i++) pos[i] = (pos[i] + 1) % M209_LEN[i];
    }
}

void m209_run(const M209Key *k, const int in[], int n, int out[]) {
    static _Thread_local int kicks[MAX_CIPHER_LENGTH];
    m209_kicks(k, n, kicks);
    for (int t = 0; t < n; t++) out[t] = m26(kicks[t] - 1 - in[t]);
}

static int m209_letter_index(int wheel, int ch) {
    const char *p = strchr(M209_W[wheel], ch);
    return (ch && p) ? (int) (p - M209_W[wheel]) : -1;
}

int m209_parse(M209Key *k, const char *pins, const char *lugs, const char *positions) {
    memset(k, 0, sizeof *k);
    int w = 0; const char *p = pins;
    while (p && *p && w < 6) {
        while (*p && (*p == ' ' || *p == ',' || *p == '/')) p++;
        if (!*p) break;
        for (; *p && *p != ' ' && *p != ',' && *p != '/'; p++) {
            if (*p == '-') continue;
            int x = m209_letter_index(w, toupper((unsigned char) *p));
            if (x < 0) return -1;
            k->pins[w][x] = 1;
        }
        w++;
    }
    if (w != 6) return -1;
    for (const char *q = lugs; q && *q; ) {
        while (*q == ' ' || *q == ',') q++;
        if (!*q) break;
        int a = 0, b = 0, rep = 1;
        if (!isdigit((unsigned char) *q)) return -1;
        a = *q++ - '0';
        if (*q != '-') return -1;
        q++;
        if (!isdigit((unsigned char) *q)) return -1;
        b = *q++ - '0';
        if (*q == '*') { q++; rep = 0; while (isdigit((unsigned char) *q)) rep = rep * 10 + (*q++ - '0'); }
        for (int r = 0; r < rep && k->nbars < 27; r++) {
            int L = 0;
            if (a) k->bars[k->nbars][L++] = a - 1;
            if (b) k->bars[k->nbars][L++] = b - 1;
            k->barlen[k->nbars++] = L;
        }
    }
    int np = 0;
    for (const char *q = positions; q && *q && np < 6; q++) {
        if (!isalpha((unsigned char) *q)) continue;
        int x = m209_letter_index(np, toupper((unsigned char) *q));
        if (x < 0) return -1;
        k->pos[np++] = x;
    }
    for (; np < 6; np++) k->pos[np] = 0;
    return 0;
}

// ------------------------------------------------------------------------ SIGABA
static const char *SG_WIR[10] = { "YCHLQSUGBDIXNZKERPVJTAWFOM", "INPXBWETGUYSAOCHVLDMQKZJFR", "WNDRIOZPTAXHFJYQBMSVEKUCGL",
    "TZGHOBKRVUXLQDMPNFWCJYEIAS", "YWTAHRQJVLCEXUNGBIPZMSDFOK", "QSLRBTEKOGAICFWYVMHJNXZUDP",
    "CHJDQIGNBSAKVTUOXFWLEPRMZY", "CDFAJXTIMNBEQHSUGRYLWZKVPO", "XHFESZDNRBCGKQIJLTVMUOYAPW",
    "EZJQXMOGYTCSFRIUPVNADLHWBK" };
static const int SG_IDXW[5][10] = { {7,5,9,1,4,8,2,6,3,0}, {3,8,1,0,5,9,2,7,6,4}, {4,0,8,6,1,5,3,2,9,7},
                                    {3,9,8,0,5,2,6,1,7,4}, {6,4,9,7,1,3,5,2,8,0} };
static const int SG_IN889[26] = { 9,1,2,3,3,4,4,4,5,5,5,6,6,6,6,7,7,7,7,7,8,8,8,8,8,8 };
static const int SG_IN2900[26] = { 9,1,2,3,3,4,4,4,5,5,5,6,6,6,6,-1,-1,-1,7,7,0,0,8,8,8,8 };
static const int SG_OUT[10] = { 1,5,5,4,4,3,3,2,2,1 };
static int sg_W[10][26], sg_WI[10][26], sg_ready;

static void sg_init(void) {
    if (sg_ready) return;
    for (int r = 0; r < 10; r++) for (int i = 0; i < 26; i++) { sg_W[r][i] = SG_WIR[r][i] - 'A'; sg_WI[r][sg_W[r][i]] = i; }
    sg_ready = 1;
}
static inline int sg_l2r(int r, int rev, int p, int x) { return !rev ? m26(sg_W[r][(x + p) % 26] - p) : m26(p - sg_WI[r][m26(p - x)]); }
static inline int sg_r2l(int r, int rev, int p, int x) { return !rev ? m26(sg_WI[r][(x + p) % 26] - p) : m26(p - sg_W[r][m26(p - x)]); }
static inline int sg_adv(int rev, int revm, int p) { return (rev ^ revm) ? (p + 1) % 26 : (p + 25) % 26; }

void sigaba_run(const SigabaKey *k, const int in[], int n, int out[], int decrypt) {
    sg_init();
    int cp[5], kp[5];
    memcpy(cp, k->cp, sizeof cp); memcpy(kp, k->kp, sizeof kp);
    for (int t = 0; t < n; t++) {
        int c = in[t];
        if (decrypt) for (int r = 4; r >= 0; r--) c = sg_r2l(k->cr[r], k->crev[r], cp[r], c);
        else for (int r = 0; r <= 4; r++) c = sg_l2r(k->cr[r], k->crev[r], cp[r], c);
        out[t] = c;
        int mv = 0;
        for (int i = (k->model == 889 ? 5 : 3); i <= 8; i++) {
            int o = i;
            for (int r = 4; r >= 0; r--) o = sg_r2l(k->kr[r], k->krev[r], kp[r], o);
            int ii = k->model == 889 ? SG_IN889[o] : SG_IN2900[o];
            if (ii == -1) continue;
            int x = ii;
            for (int r = 0; r < 5; r++) x = (SG_IDXW[k->ir[r]][(x + k->ip[r]) % 10] - k->ip[r] + 10) % 10;
            mv |= 1 << (SG_OUT[x] - 1);
        }
        for (int i = 0; i < 5; i++) if ((mv >> i) & 1) cp[i] = sg_adv(k->crev[i], k->model == 2900 && (i == 1 || i == 3), cp[i]);
        if (kp[2] == 14) { if (kp[3] == 14) kp[1] = sg_adv(k->krev[1], 0, kp[1]); kp[3] = sg_adv(k->krev[3], 0, kp[3]); }
        kp[2] = sg_adv(k->krev[2], 0, kp[2]);
    }
}

int sigaba_parse(SigabaKey *k, const char *key, int model) {
    memset(k, 0, sizeof *k);
    char s[64]; int n = 0;
    for (const char *p = key; p && *p && n < 60; p++) if (!isspace((unsigned char) *p)) s[n++] = (char) toupper((unsigned char) *p);
    s[n] = 0;
    if (n != 40) return -1;
    for (int i = 0; i < 5; i++) {
        k->cr[i] = s[2 * i] - '0'; k->crev[i] = s[2 * i + 1] == 'R';
        k->kr[i] = s[10 + 2 * i] - '0'; k->krev[i] = s[11 + 2 * i] == 'R';
        k->ir[i] = s[20 + i] - '0'; k->cp[i] = s[25 + i] - 'A'; k->kp[i] = s[30 + i] - 'A'; k->ip[i] = s[35 + i] - '0';
    }
    k->model = model == 2900 ? 2900 : 889;
    return 0;
}
