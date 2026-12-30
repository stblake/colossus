//
//  Primitive tests for the generic Chaocipher machine + the cipher generator's 26 Chaocipher
//  variants (chaomachine.c): byte-for-byte KATs against the generator (cg_oracle kat_chao.js),
//  random round trips for every variant, and the default spec == chaocipher.c (type 96).
//

#include "colossus.h"
#include "chaomachine.h"
#include "chaocipher.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSION";
static const char *L = "HXUCZVAMDSLKPEFJRIGTWOBNYQ", *R = "PTLNBQDEOYSFAVZKGJRIHWXUMC";
static const char *L2 = "QWERTYUIOPASDFGHJKLZXCVBNM", *R2 = "MNBVCXZLKJHGFDSAPOIUYTREWQ";

static const struct { const char *v, *ct; } KAT[] = {
    { "chaocipher", "ZVQZJFNFFMGFSYTKHCQXDAATOKUHNLUOIKHYVMORCACMQQRMBEZMPWELKQHBXUL" },
    { "single_wheel", "SQADLBYEJNZPPANSSUHUVPSAPSMPDDDQVGIVFORBPPXBKKAYAPCYXQWHSTBVJKA" },
    { "symmetric", "ZMXOMMCLNZXUMLWPATCRPCAXWMPZLMCQMDKUTRWXUTMLXWMCNPCQMDKTVUNLTDC" },
    { "adjustable_cut", "ZVQPSDNULXNLHBMYXYFZQNWVXSLWYHPIRWURERTOTYTDXCANMVYHOEJTSOTIYIL" },
    { "double_splice", "ZINXHYNSGPHHTKDIUEFMHYCDALYWWNJZBWTNJGHMIDPFLSSTFCRVRZVJUUGSNAN" },
    { "triple_splice", "ZJLNGXQBIEHMCCXPLPJFYIPSSYPTWNBCHGEZVEPNLHNHHKMDYBMKHOJRAFNWYBJ" },
    { "double_splice_cut", "ZENBNZYOQKKGIGZGLGZINLCJZXGFUSKSUOMYYZRAAJFQKHZBONLNSKOBIDRPUQZ" },
    { "left_only", "ZPFDVYHKDXIWQMGTDISMPVLAOENJHBNYUEKQIDZANQRIDOYQYRGFDUXSFLJQWFC" },
    { "right_only", "ZEMZKQDGHIOPTXAARGZFTJHMEWFENNGJJTPECWWYZEPXRHCZKDUCIRPCZGAKMVY" },
    { "swapped_disks", "ZDCYPELYVRXNMDPJTBKKYLGGPMFOLSTVGHEUUOBGQQNRATYEBKSXOFWDVOODXJZ" },
    { "counter_step", "ZDCYPFKNMQRBTMJPLYWLCFQNLWNAJFTTZEPVURVNSYJRXLRTSYOVLCYKBWVPSAT" },
    { "extra_step_2", "ZANRQBGWPEKTQLRPZOQYYEZOUSHDDXKJYDINFKVDVLALUKNRXLZLRXIMXGWJQOJ" },
    { "extract_shift", "ZMQGCUNUIOAMKTLBVHJGLBXITKRKIGRLUYQDTFKKXWWDSAFYBMNJIAWLYHHLZOY" },
    { "reverse_splice", "ZAQGZCNGCBEEWEOQRCLDGMMPWDHJQIQTRKESMCTDYILMFRNMHRAJBLBBGKAZQKN" },
    { "alternating_splice", "ZVYCEQWOKPRPHFYXKAFISQHKHNVJODEOXWFHWEIYVNSMNYNEODDLVCJQTUGIPWU" },
    { "pt_parity_splice", "ZIYXEQLYPVHUNWFZJZMJQVBDSJALHOJQADLJZNYCKNPFXQZBAUNUULFFTNGEDWP" },
    { "keyed_splices", "ZVNXKYIWDSDODLGDXVOMNNVSDRUGXFPUIGYLVIKVZAFWIBQOVDLNAHUZROIBNFH" },
    { "keyed_rotation", "ZAHGCULCUWAUTBDOTGERQKDXQVHGLRSUFSQVWHRDYNLQJXORLQITNFGTRNTCARH" },
    { "reading_offset", "SBZSTTJWOKMOHFLROQVIKUHMCRIWRHIANWOWLFACUHUVROMKPLUVRBCKOMOSMJT" },
    { "periodic_reset", "ZVQZJFNFFMXXVAAMPEOMPUCQCUASUYCYVVDSFLFSUGVMNRHBCZCYVVDJYMMQTMX" },
    { "mtf_wheels", "ZDCYUHKIHPERFLECQLBFSAGDOYWHIJKKMGYFSALDZUCWPENKSFTABDZYKCGPOJW" },
    { "cascade", "UEBJRUCREONMWSDLVBGXLPUICQZHFFPVNFRYQEORGEYYYPYSUPZHFAIMPNNWVUI" },
    { "vigenere_pre", "VVCHYSJVJKVMCFLJKZGGGRYOEZGJKIMQCAMMQNGKLKRPKYEPZQDACQBZXBBJGZZ" },
    { "vigenere_post", "OIYFTNFWYIWHESPXMIXFWYNLMAQAOGYZMEFCBKZFXDANXHKXXVGVCHHYMYYLCAY" },
    { "progressive_post", "ZJPALDTZOYRSFXRXKVXFBTYAYKYXYQNEHDBWTRTZWSFWDLMOBZPURAXMYZMZVJX" },
    { "ofb_keystream", "KNXEOMZDHMUIBCLSUWNTHTSITFVUCJKMSBSRENDNHIJPRARGEFVHDRPJKFKMPLA" },
};

static void alpha(const char *s, int a[26]) { for (int i = 0; i < 26; i++) a[i] = s[i] - 'A'; }

static void kat_key(ChmKey *k) {
    memset(k, 0, sizeof *k);
    alpha(L, k->left); alpha(R, k->right); alpha(L2, k->left2); alpha(R2, k->right2);
    k->read = 5; k->period = 10; k->seed = 'K' - 'A';
    int sp[4] = { 1, 3, 2, 2 }; memcpy(k->splices, sp, sizeof sp); k->nsplices = 4;
    const char *rw = "KRYPTOS"; for (int i = 0; rw[i]; i++) k->rot[k->nrot++] = rw[i] - 'A';
    const char *kw = "PALIMPSEST"; for (int i = 0; kw[i]; i++) k->kw[k->nkw++] = kw[i] - 'A';
}

int main(void) {
    init_alphabet(NULL);
    rng_state = 2718u;
    int n = (int) strlen(PT), pt[128], ct[128], back[128];
    for (int i = 0; i < n; i++) pt[i] = PT[i] - 'A';

    CHECK(CHM_N_VARIANTS == 26, "26 variants registered (%d)", CHM_N_VARIANTS);
    for (size_t t = 0; t < sizeof KAT / sizeof KAT[0]; t++) {
        int v = chm_variant_parse(KAT[t].v);
        CHECK(v >= 0, "variant %s parses", KAT[t].v);
        if (v < 0) continue;
        ChmKey k; kat_key(&k);
        if (!strcmp(KAT[t].v, "adjustable_cut")) k.cut = 7;
        if (!strcmp(KAT[t].v, "double_splice_cut")) k.cut = 9;
        chm_encrypt(&CHM_VARIANTS[v].spec, &k, pt, n, ct);
        char got[128]; for (int i = 0; i < n; i++) got[i] = 'A' + ct[i]; got[n] = 0;
        CHECK(!strcmp(got, KAT[t].ct), "%s KAT\n  want %s\n  got  %s", KAT[t].v, KAT[t].ct, got);
        chm_decrypt(&CHM_VARIANTS[v].spec, &k, ct, n, back);
        CHECK(!memcmp(back, pt, sizeof(int) * (size_t) n), "%s decrypt", KAT[t].v);
    }
    CHECK(chm_variant_parse("chaocipher_double_splice") == chm_variant_parse("double_splice"), "generator id prefix accepted");

    // Default spec == chaocipher.c, and random round trips for every variant.
    for (int trial = 0; trial < 200; trial++) {
        ChmKey k; memset(&k, 0, sizeof k);
        for (int i = 0; i < 26; i++) { k.left[i] = k.right[i] = k.left2[i] = k.right2[i] = i; }
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), x = k.left[i]; k.left[i] = k.left[j]; k.left[j] = x; }
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), x = k.right[i]; k.right[i] = k.right[j]; k.right[j] = x; }
        for (int i = 25; i > 0; i--) { int j = rand_int(0, i + 1), x = k.left2[i]; k.left2[i] = k.left2[j]; k.left2[j] = x; }
        k.read = rand_int(0, 26); k.cut = 1 + rand_int(0, 24); k.period = 1 + rand_int(0, 30); k.seed = rand_int(0, 26);
        k.nsplices = 1 + rand_int(0, 6); for (int i = 0; i < k.nsplices; i++) k.splices[i] = 1 + rand_int(0, 3);
        k.nrot = 1 + rand_int(0, 8); for (int i = 0; i < k.nrot; i++) k.rot[i] = rand_int(0, 26);
        k.nkw = 1 + rand_int(0, 9); for (int i = 0; i < k.nkw; i++) k.kw[i] = rand_int(0, 26);
        int len = 1 + rand_int(0, 120), p[128], c[128], b[128];
        for (int i = 0; i < len; i++) p[i] = rand_int(0, 26);
        if (trial < 50) {
            chm_encrypt(&CHM_VARIANTS[0].spec, &k, p, len, c);
            chaocipher_encrypt(p, len, k.left, k.right, b);
            CHECK(!memcmp(b, c, sizeof(int) * (size_t) len), "default spec == chaocipher.c (trial %d)", trial);
        }
        int v = trial % CHM_N_VARIANTS;
        chm_encrypt(&CHM_VARIANTS[v].spec, &k, p, len, c);
        chm_decrypt(&CHM_VARIANTS[v].spec, &k, c, len, b);
        CHECK(!memcmp(b, p, sizeof(int) * (size_t) len), "%s round trip (trial %d)", CHM_VARIANTS[v].name, trial);
    }
    printf("test_chaomachine: %d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
