//
//  Primitive tests for the K4-like layered schemes (k4like.c): one generator KAT per scheme
//  (js/ciphers_k4like.js, Kryptos-themed random keys: `node cg_oracle/kat_k4like.js`), every scheme
//  decrypting its KAT, and encrypt/decrypt round trips on every scheme over lengths incl. ragged
//  grids and odd lengths (vertical-pair tails, short last rows).
//

#include "colossus.h"
#include "k4like.h"

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { checks++; \
    if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } } while (0)

static const char *PT = "BETWEENSUBTLESHADINGANDTHEABSENCEOFLIGHTLIESTHENUANCEOFIQLUSIONXXXXX";

// id, then "sN_field=value" pairs, then CT
static const char *KAT[][24] = {
    { "k4l_ct_autokey", "s1_primer=WEBSTER", "s1_alph=PALIMPSEST", "s1_mode=beau", "CT=JPACAPICERLZUYWSCZCBXEVLGITKAKGIXNMZGPNNJARTRIDYTQODXRHMPKNQNWJIQRVR", NULL },
    { "k4l_ct_autokey_vig", "s1_primer=KRYPTOS", "s1_alph=BERLINCLOCK", "s1_mode=beau", "s2_keyword=KRYPTOS", "s2_alph=EASTNORTHEAST", "s2_mode=vig", "CT=NRSGOJCHFSPUCXONQKIBJIUNSNKJYIVOPVSOHCFUIZVZEOMEPPPDBBKAVHETQVWQPQRG", NULL },
    { "k4l_pt_autokey_vig", "s1_primer=WEBSTER", "s1_alph=", "s1_mode=beau", "s2_keyword=SANBORN", "s2_alph=BERLINCLOCK", "s2_mode=var", "CT=LBZWAOWWZHDGOPFFTLQWHRJLBODULPOFRHQVHKVWKSVKBAAWRARXDDRDPXZMNBPEYSVW", NULL },
    { "k4l_grid_autokey_2d", "s1_primer=SHADING", "s1_alph=EASTNORTHEAST", "s1_mode=beau", "s1_leftCol=2", "CT=UHYJINBPYLFXNRFDRYQPOHXTMQMXOOZBQGGKSIALWZKIDULPOJDAUFHPVOHPYSJYADVA", NULL },
    { "k4l_grid_autokey_2d_vig", "s1_primer=ABSENCE", "s1_alph=", "s1_mode=vig", "s1_leftCol=2", "s2_keyword=EMERGED", "s2_alph=EASTNORTHEAST", "s2_mode=vig", "CT=BSLHPGLTVMCVKYAPPJNQYNDIQKQZFOVVCESQKBGOPHUBUNRCLUYWKZHCKGQEOVAHMNGL", NULL },
    { "k4l_chain_route", "s1_primer=M", "s1_alph=BERLINCLOCK", "s1_mode=vig", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "CT=MQXBESEPURCNYNAVGOCZGNHNJYCQCBSZQQJOATRIVFGTRCNGKIXRSDMNYRUNIARYJVYH", NULL },
    { "k4l_chain_route_vig", "s1_primer=A", "s1_alph=PALIMPSEST", "s1_mode=vig", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "s3_keyword=DEGREES", "s3_alph=KRYPTOS", "s3_mode=beau", "CT=RPHMWQSDRGAMZFGMHZHSWJIYRTPABPFXPDCMYHDIHOIDDUTUGEHOVSMMCXZCZRVPCFIX", NULL },
    { "k4l_frac_ct_autokey", "s1_alph=", "s1_shape=2x13", "s1_width=7", "s1_shift=3", "s2_primer=SEVENTY", "s2_alph=KRYPTOS", "s2_mode=var", "CT=ZKLFMALAHLMDQUAONWWNFKOQLTHNFSZMWQGOJHVJWYSVJZUVNRWNFGDVNQYQCXWOTVTI", NULL },
    { "k4l_q3_route", "s1_keyword=BERLINCLOCK", "s1_alph=BERLINCLOCK", "s1_mode=vig", "s2_width=7", "s2_offset=0", "s2_route=snake_rows", "s2_direction=write", "CT=BRVZNCFURLECEVPHMDKTMNHIMUDHYIGGAOGFCZSPONOBTJLKYITHKAFJSNXWAHKYXNLI", NULL },
    { "k4l_route_ct_autokey", "s1_width=14", "s1_offset=0", "s1_route=diag", "s1_direction=write", "s2_primer=DETAILS", "s2_alph=EASTNORTHEAST", "s2_mode=vig", "CT=PEZOLMTPNKVXVLVNMFHZMNMNFLPNNFNYEENLFBYLOAYIGAPDBEHMVWHOHQYVHDBBNEPN", NULL },
    { "k4l_mtf_vig", "s1_keyword=HOMELESS", "s2_keyword=LANGLEY", "s2_alph=PALIMPSEST", "s2_mode=beau", "CT=KVCNRSSJEMPHUHZZPUHJQRVLPZVCJOIGRKEGFPDYPQKGDAQOTGQGEYLCBXLBWUDSPKFA", NULL },
    { "k4l_interrupted_key", "s1_keyword=ABSENCE", "s1_letter=O", "s1_on=pt", "s1_alph=KRYPTOS", "s1_mode=beau", "CT=ZWYHBXMRGXAYXONRVVKVTHXYWBYPRWGYBTULLXOOQMWKAOXMFRGYBTUNFQXPVYHDBGUE", NULL },
    { "k4l_vig_columns_read", "s1_keyword=KRYPTOS", "s1_alph=KRYPTOS", "s1_mode=var", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=read", "CT=BSHNSLEAQXDQSCDHOMJWYSBYLEYANVQRFESEEBPUAGIAAKAREQSSBYKFHAKGKRYSCICG", NULL },
    { "k4l_vig_columns_write", "s1_keyword=SCHEIDT", "s1_alph=", "s1_mode=var", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "CT=JPHGILOCDVYPVAMBBWMALSZMLQGUWPDMMCFBYWTDPVUWXGWYQAEIZKJTSFADBNPUDCLI", NULL },
    { "k4l_vig_columnar", "s1_keyword=REMAINS", "s1_alph=TUVWXYZABCDEFGHIJKLMNOPQRS", "s1_mode=vig", "s2_keyword=TOTALLY", "CT=DAPOJOOLZETACTTITDXMYYAUIFHZIPFLOPTDYWIZQFLQJCYOVMUWMGZMVNQMRZAEHTHM", NULL },
    { "k4l_columns_row_step", "s1_width=7", "s1_offset=0", "s1_route=cols_down", "s1_direction=write", "s2_width=7", "s2_start=0", "s2_across=0", "s2_down=7", "s2_alph=ABSCISSA", "s2_mode=vig", "CT=BTANLNSMTVJKJKFUTUUUCQXNJXJHGKKHVHZOHOVRMEIVPUWFMZBYDKHUYREMYYBLTQIK", NULL },
    { "k4l_vslide_columns", "s1_width=7", "s1_keyword=ABSENCE", "s1_alph=PALIMPSEST", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "CT=MLLTPHOGWJTOGTIKCOPRPAWKRBWWGKCXMZRXLTEPPDZLVJAWZCTTVLKFJOAKXQRGQVWT", NULL },
    { "k4l_columns_vhill", "s1_width=7", "s1_offset=0", "s1_route=cols_down", "s1_direction=write", "s2_width=7", "s2_matrix=3,22,18,7", "s2_tail=22", "CT=NNAFBFWUDNOUOQVSLISIQCQFOQOFWVFXDJDWWYLBQDTDWAMEDWGHEHBDEPMXIQTDQOZW", NULL },
    { "k4l_columns_pt_autokey", "s1_width=7", "s1_offset=0", "s1_route=cols_down", "s1_direction=write", "s2_primer=UNKNOWN", "s2_alph=TUVWXYZABCDEFGHIJKLMNOPQRS", "s2_mode=vig", "CT=CNRHGQMMLUWAWHEWXNTNDWDDZDZIHGHASARPOSXHUBYKLASFBMSIVYIBTCAUOMBCADHB", NULL },
    { "k4l_chain", "s1_primer=P", "s1_alph=BERLINCLOCK", "s1_mode=vig", "CT=PQDCOKHNZZSVWJEDUYLMYLHCTULLVWEOKMBLOTCZRCOZSNCFNJTZBOSWHPDRCHSMGACL", NULL },
    { "k4l_chain_row_step", "s1_primer=A", "s1_alph=ABSCISSA", "s1_mode=vig", "s2_width=7", "s2_start=0", "s2_across=0", "s2_down=7", "s2_alph=PALIMPSEST", "s2_mode=vig", "CT=BFAWSGWSPJCSDHSSBGNBBTZAGNNOPSVXDLZWHMGEWHXFEHZBSGWLCUPCIRJKRSUPXVND", NULL },
    { "k4l_mtb_row_step", "s1_keyword=PAROLEE", "s2_width=7", "s2_start=0", "s2_across=0", "s2_down=15", "s2_alph=", "s2_mode=beau", "CT=UVJHDBMAAWWLWVWDAYPZJWYDACZESMQFLGGLLLJKCCUXRSQXBPEOGOOMLDADVXAZGGGG", NULL },
    { "k4l_mtf_vig_columns", "s1_keyword=BALLYMORE", "s2_keyword=TOTALLY", "s2_alph=EASTNORTHEAST", "s2_mode=vig", "s3_width=7", "s3_offset=0", "s3_route=cols_down", "s3_direction=write", "CT=NIYDLJPGTGHYULXSOZDASYCMCUHGZCIETHAMQTHGIREVACEZNYTIHOWSAOMMTMMKPKHH", NULL },
    { "k4l_chain_colwrite_vig", "s1_primer=T", "s1_alph=BERLINCLOCK", "s1_mode=var", "s2_keyword=SECONDS", "s3_keyword=SANBORN", "s3_alph=PALIMPSEST", "s3_mode=beau", "CT=EHZJPOKWEWTRFVXOOHLHMZRRZDACWUHWIXHKTROUECEDAZBWHPBEHRLCUIEYIVHMTNYQ", NULL },
    { "k4l_chain_route_row_step", "s1_primer=Q", "s1_alph=", "s1_mode=var", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "s3_width=7", "s3_start=0", "s3_across=0", "s3_down=18", "s3_alph=", "s3_mode=beau", "CT=PPFFWIKZSALOIAKGZNKQOGOULKILMBVGTJOQFHPGPVNIJTGLYVKQBHEFVNCCJMIYBOZL", NULL },
    { "k4l_vslide_cols_read", "s1_width=7", "s1_keyword=SCHEIDT", "s1_alph=PALIMPSEST", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=read", "CT=PHFQXDWFRYFKLFUKTJJFVUUXZIWUDTALTCTKPROFZCIRMCJCUEWNOWQAAPAYXLCWQWAX", NULL },
    { "k4l_hslide_columns", "s1_keyword=HILL", "s1_alph=", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "CT=XDCRBUCIBLYSVDOHIHKDTBPOLMPMTPXDWXYPSONEQQHBTVCEEYKITPXPVYTITKFCVDSB", NULL },
    { "k4l_vslidegap_columns", "s1_width=7", "s1_gap=2", "s1_keyword=MESSAGE", "s1_alph=EASTNORTHEAST", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "CT=LONAZINAZQOJJJBKUZQCMFBDPENNTZOURSJAEMDFJXAOGNADZIYSHMLZDACYFWYAISNH", NULL },
    { "k4l_vslide_colwrite", "s1_width=7", "s1_keyword=MINUTES", "s1_alph=ABSCISSA", "s2_keyword=KRYPTOS", "CT=OAHUSPZPUCZTZVMODWELHZAVIFPMTEPUCBJASIYZBOAOPFUELNJGNWOWJSWSJMBFXYZT", NULL },
    { "k4l_pt_autokey_2d_vig", "s1_primer=DIGETAL", "s1_alph=BERLINCLOCK", "s1_mode=beau", "s1_leftCol=5", "s2_keyword=MINUTES", "s2_alph=", "s2_mode=var", "CT=RDGTZGGYGGRWXPBXCSGIIYRDWNHIVSWUUNUAPGZBEWFYGHNULGZUMBQXGJTGQEHIUKBI", NULL },
    { "k4l_pt_fib_autokey_vig", "s1_primer=SHADING", "s1_alph=", "s1_mode=beau", "s2_keyword=DIGETAL", "s2_alph=EASTNORTHEAST", "s2_mode=var", "CT=WXVHXIIYQLGOTPHFUHRBVHQNUMJLZGSNAARDGKCKCBKHKCELIBMFKFSNVHWTGZSQVIZW", NULL },
    { "k4l_pt_autokey_columns", "s1_primer=DIGETAL", "s1_alph=KRYPTOS", "s1_mode=vig", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=write", "CT=MRGWVZLKYAWRGQLVLVYZLBZHFUJBIQPQLOMMYTWYDIDMQKIRNHNISDDTSDZWDTGFXUIM", NULL },
    { "k4l_pt_autokey_cols_read", "s1_primer=FLICKER", "s1_alph=TUVWXYZABCDEFGHIJKLMNOPQRS", "s1_mode=vig", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=read", "CT=NAGBMKWLXUWFBKOTHMFPIBLDNAGCDYFWIWQQVSDWVWFYPEEZDMPPRNVGFZALMZINUJJC", NULL },
    { "k4l_mtf_vig_cols_read", "s1_keyword=GLUTTON", "s2_keyword=EMERGED", "s2_alph=PALIMPSEST", "s2_mode=var", "s3_width=7", "s3_offset=0", "s3_route=cols_down", "s3_direction=read", "CT=TKFIBDTDJOFZYLEGFSPXSEDBTDPYBVIRTRYCQHFBXOIOXQYQUKVEYSFPCYERAWSNWTSM", NULL },
    { "k4l_mtb_row_step_columns", "s1_keyword=DROPS", "s2_width=7", "s2_start=0", "s2_across=0", "s2_down=20", "s2_alph=TUVWXYZABCDEFGHIJKLMNOPQRS", "s2_mode=beau", "s3_width=7", "s3_offset=0", "s3_route=cols_down", "s3_direction=write", "CT=GNFWNZDFUXLNJVVNZRKBXTMENNJAPSBMHJENWDWIHLXAAWGLLCUFWNDLRLYURALNVSVK", NULL },
    { "k4l_colmtf_vig_cols_read", "s1_width=7", "s1_keyword=IDBYROWS", "s2_keyword=LANGLEY", "s2_alph=ABSCISSA", "s2_mode=beau", "s3_width=7", "s3_offset=0", "s3_route=cols_down", "s3_direction=read", "CT=HCYJHUYZRNOIOUVUOFYSTHHKVZKBRPAMDTWFGVWJBVJHLQKSDNVETVSOIQBWUNQKQSXP", NULL },
    { "k4l_vslidegap_cols_read", "s1_width=7", "s1_gap=3", "s1_keyword=SCHEIDT", "s1_alph=", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=read", "CT=VATTKZFSIWBCGGWCVPNUMGZAIKQJBADYDAXMTIWLWWLMTVPWQMXLIHHJQIRIMPGLTNBG", NULL },
    { "k4l_hslide_cols_read", "s1_keyword=DYAHR", "s1_alph=KRYPTOS", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=read", "CT=RAKLDNTVPUMAUYAZGZBLUVRFZPAPOOSAXTPPEPVDTHFUPIOGUFMTQQGOZBZMGCUDRSNV", NULL },
    { "k4l_pt_fib_autokey_cols_read", "s1_primer=SCHEIDT", "s1_alph=BERLINCLOCK", "s1_mode=beau", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=read", "CT=SBNBBUUVTLNHGTSOHQUFUCAQYGYZNLNIFDFCCZWWLRZONATHIJADPIJHNXAJCJEYOVUT", NULL },
    { "k4l_pt_autokey_2d_cols_read", "s1_primer=REMOVED", "s1_alph=KRYPTOS", "s1_mode=var", "s1_leftCol=6", "s2_width=7", "s2_offset=0", "s2_route=cols_down", "s2_direction=read", "CT=AXBOGEQVGTKDFPRTLGXAFTYQIQLOFPMAEZUOKWUMISYMKNAQDCKQQVQGBAJCGRRTPSQT", NULL },
    { "k4l_chain_row_step_columns", "s1_primer=R", "s1_alph=KRYPTOS", "s1_mode=vig", "s2_width=7", "s2_start=0", "s2_across=0", "s2_down=21", "s2_alph=KRYPTOS", "s2_mode=vig", "s3_width=7", "s3_offset=0", "s3_route=cols_down", "s3_direction=write", "CT=CMYWOMZQCJSQRHXQKLKFNUKTVSLFSCMBDPOLJPQXMPDKDCCAREIMVYXZSBNDWNWHUTHZ", NULL },
};

typedef struct { const char *const *kv; } Fields;
static const char *get_field(void *ctx, int layer, const char *field) {
    const Fields *F = ctx;
    char pre[64]; snprintf(pre, sizeof pre, "s%d_%s=", layer + 1, field);
    size_t lp = strlen(pre);
    for (int i = 1; F->kv[i]; i++) if (!strncmp(F->kv[i], pre, lp)) return F->kv[i] + lp;
    return NULL;
}

static int build(const char *const *kv, K4Layer L[]) {
    int s = k4l_scheme_parse(kv[0]);
    if (s < 0) return -1;
    Fields F = { kv };
    const K4Scheme *S = &K4L_SCHEMES[s];
    for (int j = 0; j < S->nlayers; j++) k4l_parse_layer(&L[j], S->kinds[j], S->fb_ct[j], S->left[j], get_field, &F, j);
    return S->nlayers;
}

int main(void) {
    init_alphabet(NULL);
    rng_state = 4242u;
    int n = (int) strlen(PT), p[256], c[256], b[256];
    for (int i = 0; i < n; i++) p[i] = PT[i] - 'A';
    int nk = (int) (sizeof KAT / sizeof KAT[0]);
    CHECK(nk == K4L_N_SCHEMES, "KAT count %d vs schemes %d", nk, K4L_N_SCHEMES);
    for (int t = 0; t < nk; t++) {
        K4Layer L[K4L_MAXLAYERS];
        int nl = build(KAT[t], L);
        CHECK(nl > 0, "%s: unknown scheme", KAT[t][0]);
        if (nl <= 0) continue;
        const char *want = NULL;
        for (int i = 1; KAT[t][i]; i++) if (!strncmp(KAT[t][i], "CT=", 3)) want = KAT[t][i] + 3;
        k4l_encrypt(L, nl, p, n, c);
        char got[256]; for (int i = 0; i < n; i++) got[i] = (char) ('A' + c[i]); got[n] = 0;
        CHECK(want && !strcmp(got, want), "%s KAT\n  want %s\n  got  %s", KAT[t][0], want, got);
        k4l_decrypt(L, nl, c, n, b);
        CHECK(!memcmp(b, p, sizeof(int) * (size_t) n), "%s decrypt", KAT[t][0]);
        // round trips on other lengths (ragged rows, odd tails)
        for (int len = 1; len <= 120; len += 7) {
            int q[256], r[256], s2[256];
            for (int i = 0; i < len; i++) q[i] = rand_int(0, 26);
            k4l_encrypt(L, nl, q, len, r);
            k4l_decrypt(L, nl, r, len, s2);
            CHECK(!memcmp(q, s2, sizeof(int) * (size_t) len), "%s round trip len %d", KAT[t][0], len);
        }
    }
    printf("%d checks, %d failures\n", checks, failures);
    if (failures == 0) printf("ALL TESTS PASSED\n");
    return failures ? 1 : 0;
}
