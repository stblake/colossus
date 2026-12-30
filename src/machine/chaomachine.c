// Generic Chaocipher machine + the generator's variants -- see chaomachine.h. Mirrors chaoMachine
// and the composition functions of js/ciphers_variants.js / js/ciphers.js exactly (pinned by
// tests/test_chaomachine.c).

#include "chaomachine.h"

#define BYRNE_L { 0, 1, 13, 1, CHM_SPLICE }
#define BYRNE_R { 1, 2, 13, 1, CHM_SPLICE }
#define SPEC(...) { .L = BYRNE_L, .R = BYRNE_R, .reps_mode = CHM_REPS_FIXED, .reps_n = 1, __VA_ARGS__ }

const ChmVariant CHM_VARIANTS[] = {
    { "chaocipher",        SPEC(.kind = CHM_KIND_PLAIN), 0 },
    { "single_wheel",      SPEC(.kind = CHM_KIND_SINGLE), 0 },
    { "symmetric",         SPEC(.R = { 0, 1, 13, 1, CHM_SPLICE }), 0 },
    { "adjustable_cut",    SPEC(.cut_keyed = true), CHM_NEED_CUT },
    { "double_splice",     SPEC(.reps_n = 2), 0 },
    { "triple_splice",     SPEC(.reps_n = 3), 0 },
    { "double_splice_cut", SPEC(.reps_n = 2, .cut_keyed = true), CHM_NEED_CUT },
    { "left_only",         SPEC(.R = { 1, 2, 13, 0, CHM_SPLICE }), 0 },
    { "right_only",        SPEC(.L = { 0, 1, 13, 0, CHM_SPLICE }), 0 },
    { "swapped_disks",     SPEC(.L = { 1, 2, 13, 1, CHM_SPLICE }, .R = { 0, 1, 13, 1, CHM_SPLICE }), 0 },
    { "counter_step",      SPEC(.R = { -1, 2, 13, 1, CHM_SPLICE }), 0 },
    { "extra_step_2",      SPEC(.R = { 2, 2, 13, 1, CHM_SPLICE }), 0 },
    { "extract_shift",     SPEC(.L = { 0, 2, 13, 1, CHM_SPLICE }, .R = { 1, 3, 13, 1, CHM_SPLICE }), 0 },
    { "reverse_splice",    SPEC(.L = { 0, 13, 1, 1, CHM_SPLICE }, .R = { 1, 13, 2, 1, CHM_SPLICE }), 0 },
    { "alternating_splice",SPEC(.reps_mode = CHM_REPS_ALT), 0 },
    { "pt_parity_splice",  SPEC(.reps_mode = CHM_REPS_PTPARITY), 0 },
    { "keyed_splices",     SPEC(.reps_mode = CHM_REPS_KEYED), CHM_NEED_SPLICES },
    { "keyed_rotation",    SPEC(.rot_keyed = true), CHM_NEED_ROT },
    { "reading_offset",    SPEC(.read_keyed = true), CHM_NEED_READ },
    { "periodic_reset",    SPEC(.reset = true), CHM_NEED_PERIOD },
    { "mtf_wheels",        SPEC(.L = { 0, 1, 13, 1, CHM_MTB }, .R = { 1, 2, 13, 1, CHM_MTF }), 0 },
    { "cascade",           SPEC(.kind = CHM_KIND_CASCADE), CHM_NEED_KEY2 },
    { "vigenere_pre",      SPEC(.reps_n = 2, .kind = CHM_KIND_VIG_PRE), CHM_NEED_KW },
    { "vigenere_post",     SPEC(.reps_n = 2, .kind = CHM_KIND_VIG_POST), CHM_NEED_KW },
    { "progressive_post",  SPEC(.reps_n = 2, .kind = CHM_KIND_PROG_POST), 0 },
    { "ofb_keystream",     SPEC(.reps_n = 2, .kind = CHM_KIND_OFB), CHM_NEED_SEED },
};
const int CHM_N_VARIANTS = (int) (sizeof CHM_VARIANTS / sizeof CHM_VARIANTS[0]);

int chm_variant_parse(const char *name) {
    const char *nm = name;
    if (!strncmp(nm, "chaocipher_", 11)) nm += 11;              // accept the generator ids too
    for (int v = 0; v < CHM_N_VARIANTS; v++) if (!strcmp(nm, CHM_VARIANTS[v].name)) return v;
    if (!strcmp(nm, "ofb")) return chm_variant_parse("ofb_keystream");
    return -1;
}

static inline int m26(int v) { v %= 26; return v < 0 ? v + 26 : v; }

static void wheel_step(int w[26], const ChmDisk *d, int ii, int cut) {
    if (!d->move) return;
    if (d->mode != CHM_SPLICE) {
        int x = w[ii];
        if (d->mode == CHM_MTF) { for (int k = ii; k > 0; k--) w[k] = w[k - 1]; w[0] = x; }
        else                    { for (int k = ii; k < 25; k++) w[k] = w[k + 1]; w[25] = x; }
        return;
    }
    int r[26], sft = m26(ii + d->off);
    for (int k = 0; k < 26; k++) r[k] = w[(k + sft) % 26];          // rotate: index sft -> zenith
    int x = r[d->ex];                                               // remove at ex, insert at cut
    if (d->ex < d->cut) for (int k = d->ex; k < d->cut; k++) r[k] = r[k + 1];
    else                for (int k = d->ex; k > d->cut; k--) r[k] = r[k - 1];
    r[d->cut] = x;
    memcpy(w, r, sizeof r);
}

static int reps_at(const ChmSpec *s, const ChmKey *k, int t, int p) {
    switch (s->reps_mode) {
    case CHM_REPS_ALT:      return 1 + (t % 2);
    case CHM_REPS_PTPARITY: return 1 + (p % 2);
    case CHM_REPS_KEYED:    return k->nsplices > 0 ? k->splices[t % k->nsplices] : 1;
    default:                return s->reps_n;
    }
}

void chm_step(const ChmSpec *s, const ChmKey *k, int L[26], int R[26], int i, int t, int p) {
    int reps = reps_at(s, k, t, p);
    int ii = s->rot_keyed && k->nrot > 0 ? m26(i + k->rot[t % k->nrot]) : i;
    ChmDisk dl = s->L, dr = s->R;
    if (s->cut_keyed) { dl.cut = k->cut; dr.cut = k->cut; }
    for (int r = 0; r < reps; r++) { wheel_step(L, &dl, ii, dl.cut); wheel_step(R, &dr, ii, dr.cut); }
}

static int idxof(const int a[26], int v) { for (int i = 0; i < 26; i++) if (a[i] == v) return i; return 0; }

// One machine pass (plain kinds): enc (dir 0) or dec (dir 1) of a single letter at position t.
typedef struct { int L[26], R[26], t; } ChmRun;

static void run_init(ChmRun *r, const int left[26], const int right[26]) {
    memcpy(r->L, left, sizeof r->L); memcpy(r->R, right, sizeof r->R); r->t = 0;
}

static int run_letter(const ChmSpec *s, const ChmKey *k, ChmRun *r, const int left0[26],
                      const int right0[26], int ch, int decrypt) {
    if (s->reset && r->t > 0 && k->period > 0 && r->t % k->period == 0) {
        memcpy(r->L, left0, sizeof r->L); memcpy(r->R, right0, sizeof r->R);
    }
    int read = s->read + (s->read_keyed ? k->read : 0);
    int i, o, p;
    if (!decrypt) { i = idxof(r->R, ch); o = r->L[m26(i + read)]; p = ch; }
    else          { i = m26(idxof(r->L, ch) - read); o = r->R[i]; p = o; }
    chm_step(s, k, r->L, r->R, i, r->t, p);
    r->t++;
    return o;
}

static void single_wheel(const int w0[26], const int in[], int n, int out[], int decrypt) {
    int w[26];
    memcpy(w, w0, sizeof w);
    ChmDisk d = { 0, 1, 13, 1, CHM_SPLICE };
    for (int t = 0; t < n; t++) {
        int j, o;
        if (!decrypt) { int i = idxof(w, in[t]); j = m26(i + 13); o = w[j]; }
        else          { j = idxof(w, in[t]); o = w[m26(j + 13)]; }
        out[t] = o;
        wheel_step(w, &d, j, 13);
    }
}

static void chm_run(const ChmSpec *s, const ChmKey *k, const int in[], int n, int out[], int decrypt) {
    if (s->kind == CHM_KIND_SINGLE) { single_wheel(k->left, in, n, out, decrypt); return; }
    ChmRun a, b;
    run_init(&a, k->left, k->right);
    switch (s->kind) {
    case CHM_KIND_CASCADE: {
        ChmSpec plain = *s; plain.kind = CHM_KIND_PLAIN;
        run_init(&b, k->left2, k->right2);
        for (int t = 0; t < n; t++)
            out[t] = !decrypt ? run_letter(&plain, k, &b, k->left2, k->right2, run_letter(&plain, k, &a, k->left, k->right, in[t], 0), 0)
                              : run_letter(&plain, k, &a, k->left, k->right, run_letter(&plain, k, &b, k->left2, k->right2, in[t], 1), 1);
        return;
    }
    case CHM_KIND_VIG_PRE:
        for (int t = 0; t < n; t++) {
            int kn = k->nkw ? k->kw[t % k->nkw] : 0;
            out[t] = !decrypt ? run_letter(s, k, &a, k->left, k->right, m26(in[t] + kn), 0)
                              : m26(run_letter(s, k, &a, k->left, k->right, in[t], 1) - kn);
        }
        return;
    case CHM_KIND_VIG_POST:
        for (int t = 0; t < n; t++) {
            int kn = k->nkw ? k->kw[t % k->nkw] : 0;
            out[t] = !decrypt ? m26(run_letter(s, k, &a, k->left, k->right, in[t], 0) + kn)
                              : run_letter(s, k, &a, k->left, k->right, m26(in[t] - kn), 1);
        }
        return;
    case CHM_KIND_PROG_POST:
        for (int t = 0; t < n; t++)
            out[t] = !decrypt ? m26(run_letter(s, k, &a, k->left, k->right, in[t], 0) + t)
                              : run_letter(s, k, &a, k->left, k->right, m26(in[t] - t), 1);
        return;
    case CHM_KIND_OFB: {
        int x = k->seed;
        for (int t = 0; t < n; t++) {
            x = run_letter(s, k, &a, k->left, k->right, x, 0);
            out[t] = m26(in[t] + (decrypt ? -x : x));
        }
        return;
    }
    default:
        for (int t = 0; t < n; t++) out[t] = run_letter(s, k, &a, k->left, k->right, in[t], decrypt);
    }
}

void chm_encrypt(const ChmSpec *s, const ChmKey *k, const int pt[], int n, int ct[]) { chm_run(s, k, pt, n, ct, 0); }
void chm_decrypt(const ChmSpec *s, const ChmKey *k, const int ct[], int n, int pt[]) { chm_run(s, k, ct, n, pt, 1); }
