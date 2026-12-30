
// Parser for cipher types


#include "colossus.h"


// Helper for case-insensitive comparison
int str_eq(const char *a, const char *b) {
    return strcasecmp(a, b) == 0;
}



int parse_cipher_type(const char *arg) {
    // Check if the argument is a pure integer.
    char *endptr;
    long val = strtol(arg, &endptr, 10);
    
    // If endptr points to the null terminator, the whole string was a number.
    if (*arg != '\0' && *endptr == '\0') {
        return (int)val;
    }

    // Check string aliases (case insensitive.)
    
    // Sweep every plausible cipher type (see run_all_types in colossus.c).
    if (str_eq(arg, "all") || str_eq(arg, "any") || str_eq(arg, "sweep")) return TYPE_ALL;

    // Vigenere
    if (str_eq(arg, "vig") || str_eq(arg, "vigenere")) return VIGENERE;

    // Quagmire I
    if (str_eq(arg, "q1") || str_eq(arg, "quag1") || str_eq(arg, "quagmire1")) return QUAGMIRE_1;

    // Quagmire II
    if (str_eq(arg, "q2") || str_eq(arg, "quag2") || str_eq(arg, "quagmire2")) return QUAGMIRE_2;

    // Quagmire III
    if (str_eq(arg, "q3") || str_eq(arg, "quag3") || str_eq(arg, "quagmire3")) return QUAGMIRE_3;
    // Keyed Gronsfeld (cipher-generator "cipher wheel"): digit shifts along ONE keyed alphabet --
    // a Quagmire III whose shifts are restricted to 0..9, so the Q3 search is a superset.
    if (str_eq(arg, "keyedgronsfeld") || str_eq(arg, "gronsfeld-keyed")) return QUAGMIRE_3;

    // Quagmire IV
    if (str_eq(arg, "q4") || str_eq(arg, "quag4") || str_eq(arg, "quagmire4")) return QUAGMIRE_4;

    // Beaufort
    if (str_eq(arg, "beau") || str_eq(arg, "beaufort")) return BEAUFORT;

    // Porta
    if (str_eq(arg, "porta")) return PORTA;

    // Autokey (Vigenere Tableau)
    if (str_eq(arg, "auto") || str_eq(arg, "autokey") || str_eq(arg, "auto0") || str_eq(arg, "autovig")) return AUTOKEY_0;

    // Autokey Variants
    if (str_eq(arg, "auto1") || str_eq(arg, "autokey1") || str_eq(arg, "autoquag1")) return AUTOKEY_1;
    if (str_eq(arg, "auto2") || str_eq(arg, "autokey2") || str_eq(arg, "autoquag2")) return AUTOKEY_2;
    if (str_eq(arg, "auto3") || str_eq(arg, "autokey3") || str_eq(arg, "autoquag3")) return AUTOKEY_3;
    if (str_eq(arg, "auto4") || str_eq(arg, "autokey4") || str_eq(arg, "autoquag4")) return AUTOKEY_4;

    // Autokey with Beaufort and Porta tableau
	if (str_eq(arg, "auto5") || str_eq(arg, "abeau") || str_eq(arg, "autobeau") || str_eq(arg, "autobeaufort")) return AUTOKEY_BEAU;
	if (str_eq(arg, "auto6") || str_eq(arg, "aporta") || str_eq(arg, "autoporta")) return AUTOKEY_PORTA;

    // Transposition ciphers (solved by optimization over the transform parameters)
    if (str_eq(arg, "transmatrix") || str_eq(arg, "tmatrix") || str_eq(arg, "matrix")) return TRANSMATRIX;
    if (str_eq(arg, "transperoffset") || str_eq(arg, "transperiodoffset") ||
        str_eq(arg, "transperoff") || str_eq(arg, "tpo")) return TRANSPEROFFSET;
    if (str_eq(arg, "trans") || str_eq(arg, "transpo") || str_eq(arg, "transposition")) return TRANSPOSITION;

    // Columnar transposition (dedicated solver over the column-order permutation)
    if (str_eq(arg, "transcol") || str_eq(arg, "transpocolumnar") ||
        str_eq(arg, "columnar") || str_eq(arg, "col")) return TRANSCOL;
    if (str_eq(arg, "transcol2") || str_eq(arg, "doublecolumnar") ||
        str_eq(arg, "doublecol") || str_eq(arg, "dcol")) return TRANSCOL2;

    // Columnar with within-column track permutation L (exact seam best-L)
    if (str_eq(arg, "transcol-l") || str_eq(arg, "transcoll") || str_eq(arg, "columnar-track") ||
        str_eq(arg, "coltrack") || str_eq(arg, "transcoltrack")) return TRANSCOL_L;

    // Route + column-key two-stage chain (seam best-L reading)
    if (str_eq(arg, "transroutecol") || str_eq(arg, "routecol") || str_eq(arg, "routecolumnar") ||
        str_eq(arg, "chain")) return TRANSROUTECOL;

    // Sub-grid / tile transposition (uniform h x w tile cell permutation)
    if (str_eq(arg, "transtile") || str_eq(arg, "tile") || str_eq(arg, "subgrid")) return TRANSTILE;

    // Rail fence (covers the variant rail fence via the phase-offset sweep)
    if (str_eq(arg, "railfence") || str_eq(arg, "rail") || str_eq(arg, "rails") ||
        str_eq(arg, "varrailfence")) return RAILFENCE;

    // Route transposition (snake / spiral over an R x C grid)
    if (str_eq(arg, "route") || str_eq(arg, "routetransposition") ||
        str_eq(arg, "routetramp")) return ROUTE;

    // Amsco (alternating 1/2-letter columnar)
    if (str_eq(arg, "amsco")) return AMSCO;

    // Myszkowski (columnar with tied keyword ranks)
    if (str_eq(arg, "myszkowski") || str_eq(arg, "mysz")) return MYSZKOWSKI;

    // Redefence (keyed rail fence)
    if (str_eq(arg, "redefence") || str_eq(arg, "rede")) return REDEFENCE;

    // Cadenus (rotated-column transposition, 25 rows)
    if (str_eq(arg, "cadenus")) return CADENUS;

    // Nihilist transposition (single permutation on rows + columns)
    if (str_eq(arg, "nihilist") || str_eq(arg, "nihilisttransposition") ||
        str_eq(arg, "nihilisttramp")) return NIHILIST;

    // Swagman (N x N Latin-square column transposition)
    if (str_eq(arg, "swagman")) return SWAGMAN;

    // Turning grille
    if (str_eq(arg, "grille") || str_eq(arg, "turninggrille")) return GRILLE;

    // Independent periodic substitution (P independent mixed alphabets)
    if (str_eq(arg, "indep") || str_eq(arg, "indperiodic") || str_eq(arg, "periodicsub")
        || str_eq(arg, "indepperiodic")) return INDEP_PERIODIC;

    // Homophonic substitution (ciphertext alphabet larger than the plaintext alphabet)
    if (str_eq(arg, "homophonic") || str_eq(arg, "homophone") || str_eq(arg, "homo"))
        return HOMOPHONIC;

    // Playfair (digraphic substitution over a 5x5 keyed grid)
    if (str_eq(arg, "playfair") || str_eq(arg, "pf")) return PLAYFAIR;

    // Bifid (Delastelle fractionation over a keyed Polybius square)
    if (str_eq(arg, "bifid") || str_eq(arg, "bf")) return BIFID;

    // Trifid (Delastelle fractionation over a 3x3x3 keyed cube)
    if (str_eq(arg, "trifid") || str_eq(arg, "tf") || str_eq(arg, "tri")) return TRIFID;

    // Hill (polygraphic substitution by a k x k matrix mod 26)
    if (str_eq(arg, "hill")) return HILL;

    // Gronsfeld (Vigenere with a numeric key: per-column shifts 0..9)
    if (str_eq(arg, "gronsfeld") || str_eq(arg, "gron")) return GRONSFELD;

    // Phillips (8-square keyed-Polybius substitution) and its column / row-column variants.
    // Test the variants before the bare "phillips" so the longer aliases win.
    if (str_eq(arg, "phillips-c") || str_eq(arg, "phillipsc") || str_eq(arg, "phillips_c") ||
        str_eq(arg, "phillipscolumn")) return PHILLIPS_C;
    if (str_eq(arg, "phillips-rc") || str_eq(arg, "phillipsrc") || str_eq(arg, "phillips_rc") ||
        str_eq(arg, "phillipsrowcolumn")) return PHILLIPS_RC;
    if (str_eq(arg, "phillips") || str_eq(arg, "phil")) return PHILLIPS;

    // Two-Square (two keyed 5x5 squares). Test the vertical variant before the bare
    // "twosquare"/"ts" so the longer aliases win; the bare name is the ACA horizontal type.
    if (str_eq(arg, "twosquare-v") || str_eq(arg, "twosquarev") || str_eq(arg, "two-square-v") ||
        str_eq(arg, "2square-v") || str_eq(arg, "2sq-v") || str_eq(arg, "tsv") ||
        str_eq(arg, "twosquarevertical")) return TWO_SQUARE_V;
    if (str_eq(arg, "twosquare") || str_eq(arg, "two-square") || str_eq(arg, "2square") ||
        str_eq(arg, "2sq") || str_eq(arg, "ts")) return TWO_SQUARE;

    // Four-Square (two keyed ciphertext squares + two standard plaintext squares)
    if (str_eq(arg, "foursquare") || str_eq(arg, "four-square") || str_eq(arg, "4square") ||
        str_eq(arg, "4sq") || str_eq(arg, "fs")) return FOUR_SQUARE;

    // Tri-Square (three keyed 5x5 squares; digraph -> trigraph). 'ts' is taken by Two-Square,
    // so use 'trisq'/'3sq'.
    if (str_eq(arg, "trisquare") || str_eq(arg, "tri-square") || str_eq(arg, "3square") ||
        str_eq(arg, "3sq") || str_eq(arg, "trisq")) return TRI_SQUARE;

    // ADFGVX / ADFGX (keyed-square fractionation + keyed columnar transposition)
    if (str_eq(arg, "adfgvx") || str_eq(arg, "adfg")) return ADFGVX;
    if (str_eq(arg, "adfgx")) return ADFGX;

    // Nihilist Substitution (periodic additive over a keyed Polybius square). Distinct from
    // the Nihilist TRANSPOSITION above (alias "nihilist"). Test the convention variants before
    // the bare name so the longer aliases win; the bare name is the ACA carry convention.
    if (str_eq(arg, "nihilist-sub-nc") || str_eq(arg, "nihilistsubnc") ||
        str_eq(arg, "nihilist-sub-nocarry") || str_eq(arg, "nihsub-nc")) return NIHILIST_SUB_NC;
    if (str_eq(arg, "nihilist-sub-m100") || str_eq(arg, "nihilistsubm100") ||
        str_eq(arg, "nihilist-sub-mod100") || str_eq(arg, "nihsub-m100")) return NIHILIST_SUB_M100;
    if (str_eq(arg, "nihilist-sub") || str_eq(arg, "nihilistsub") ||
        str_eq(arg, "nihilistsubstitution") || str_eq(arg, "nihsub")) return NIHILIST_SUB;

    // Gromark (keyed-alphabet substitution + chain-addition running key) and its Periodic
    // variant (+ per-group offset). Test the periodic alias before the bare name.
    if (str_eq(arg, "gromark-periodic") || str_eq(arg, "periodicgromark") ||
        str_eq(arg, "gromark-p") || str_eq(arg, "pgromark")) return GROMARK_PERIODIC;
    if (str_eq(arg, "gromark") || str_eq(arg, "gromark-basic") || str_eq(arg, "gm")) return GROMARK;

    // Nicodemus (periodic substitution + per-block columnar). The substitution variant is
    // part of the type: bare = Vigenere, -v = Variant, -b = Beaufort.
    if (str_eq(arg, "nicodemus-variant") || str_eq(arg, "nicodemus-v") || str_eq(arg, "nicov"))
        return NICODEMUS_VARIANT;
    if (str_eq(arg, "nicodemus-beaufort") || str_eq(arg, "nicodemus-b") || str_eq(arg, "nicob"))
        return NICODEMUS_BEAUFORT;
    if (str_eq(arg, "nicodemus") || str_eq(arg, "nico")) return NICODEMUS;

    // Bazeries (keyed-square substitution + digit-grouped reversal, one number key).
    if (str_eq(arg, "bazeries") || str_eq(arg, "baz")) return BAZERIES;

    // Portax (periodic digraphic Porta; vertical pairs over a Porta slide).
    if (str_eq(arg, "portax") || str_eq(arg, "ptx")) return PORTAX;

    // Slidefair (periodic digraphic Vigenere/Variant/Beaufort). Check the variant/beaufort
    // aliases before the bare slidefair so a substring never shadows them.
    if (str_eq(arg, "slidefair-var") || str_eq(arg, "slidefair-v") || str_eq(arg, "sfv"))
        return SLIDEFAIR_VAR;
    if (str_eq(arg, "slidefair-beau") || str_eq(arg, "slidefair-b") || str_eq(arg, "sfb"))
        return SLIDEFAIR_BEAU;
    if (str_eq(arg, "slidefair") || str_eq(arg, "sf")) return SLIDEFAIR;

    // Seriated Playfair (digraphic Playfair over vertical pairs of a two-row seriated
    // layout; the seriation period is swept). 'sf' is taken by Slidefair, so use 'spf'.
    if (str_eq(arg, "seriated-playfair") || str_eq(arg, "seriatedplayfair") ||
        str_eq(arg, "serpf") || str_eq(arg, "spf")) return SERIATED_PLAYFAIR;

    // Digrafid (digraphic fractionation over two keyed 27-symbol alphabets; period swept).
    if (str_eq(arg, "digrafid") || str_eq(arg, "df") || str_eq(arg, "dgf")) return DIGRAFID;

    // CM Bifid (Conjugated Matrix Bifid: Bifid fractionation over two keyed squares; period swept).
    if (str_eq(arg, "cm-bifid") || str_eq(arg, "cmbifid") || str_eq(arg, "cmb")) return CM_BIFID;

    // Twin Bifid / Twin Trifid (ACA): two messages sharing one keyed square/cube at two
    // different periods; the second ciphertext is supplied with -cipher2.
    if (str_eq(arg, "twin-bifid") || str_eq(arg, "twinbifid") || str_eq(arg, "tbf")) return TWIN_BIFID;
    if (str_eq(arg, "twin-trifid") || str_eq(arg, "twintrifid") || str_eq(arg, "ttf")) return TWIN_TRIFID;

    // Enigma rotor machine (ciphertext-only IoC/plugboard attack, or -bombe crib attack).
    if (str_eq(arg, "enigma") || str_eq(arg, "enig")) return ENIGMA;

    // Chaocipher (two sliding alphabets permuted after each enciphered letter).
    if (str_eq(arg, "chaocipher") || str_eq(arg, "chao")) return CHAOCIPHER;
    if (str_eq(arg, "posoffset") || str_eq(arg, "position-offset") || str_eq(arg, "poff"))
        return POSOFFSET;
    if (str_eq(arg, "rktrans") || str_eq(arg, "rk-trans") || str_eq(arg, "runningkey-transposition"))
        return RKTRANS;
    if (str_eq(arg, "transkeyless") || str_eq(arg, "keyless") || str_eq(arg, "tkl"))
        return TRANSKEYLESS;
    if (str_eq(arg, "mtf") || str_eq(arg, "mtb") || str_eq(arg, "move-to-front") || str_eq(arg, "move-to-back"))
        return MTF;
    if (str_eq(arg, "dynsub") || str_eq(arg, "dynamic-substitution") || str_eq(arg, "ritter"))
        return DYNSUB;
    if (str_eq(arg, "stepkey") || str_eq(arg, "stepshift") || str_eq(arg, "sk"))
        return STEPKEY;
    if (str_eq(arg, "chaovariant") || str_eq(arg, "chao-variant") || str_eq(arg, "chaov"))
        return CHAOVARIANT;
    if (str_eq(arg, "keystream") || str_eq(arg, "ks") || str_eq(arg, "additive-keystream"))
        return KEYSTREAM;
    if (str_eq(arg, "deckstream") || str_eq(arg, "solitaire") || str_eq(arg, "deck") || str_eq(arg, "mirdek"))
        return DECKSTREAM;
    if (str_eq(arg, "wheel") || str_eq(arg, "rotor") || str_eq(arg, "kryha") || str_eq(arg, "lc4"))
        return WHEEL;
    if (str_eq(arg, "rotormachine") || str_eq(arg, "typex") || str_eq(arg, "m209") || str_eq(arg, "sigaba"))
        return ROTORMACHINE;
    if (str_eq(arg, "k4like") || str_eq(arg, "k4-like") || str_eq(arg, "k4l") || strncmp(arg, "k4l_", 4) == 0)
        return K4LIKE;
    if (str_eq(arg, "handcode") || str_eq(arg, "hand") || str_eq(arg, "alberti") || str_eq(arg, "twolinepair") ||
        str_eq(arg, "dummygroups") || str_eq(arg, "bookcipher"))
        return HANDCODE;

    // Pair-merge / two-stream unit transposition (the "jarl" grid cipher).
    if (str_eq(arg, "pairmerge") || str_eq(arg, "pair-merge") || str_eq(arg, "twostream") ||
        str_eq(arg, "jarl")) return PAIR_MERGE;

    // Progressive Key (periodic base cipher + per-group constant key drift). Check the
    // variant/beaufort aliases before the bare progkey so a substring never shadows them.
    if (str_eq(arg, "progkey-var") || str_eq(arg, "progkey-v") || str_eq(arg, "pkv"))
        return PROGKEY_VAR;
    if (str_eq(arg, "progkey-beau") || str_eq(arg, "progkey-b") || str_eq(arg, "pkb"))
        return PROGKEY_BEAU;
    if (str_eq(arg, "progkey") || str_eq(arg, "pk") || str_eq(arg, "progressivekey"))
        return PROGKEY;

    // Interrupted Key (periodic keyword that resets to the first key letter at break points).
    // Check the variant/beaufort aliases before the bare intkey so a substring never shadows them.
    if (str_eq(arg, "interrupted-key-var") || str_eq(arg, "intkey-var") || str_eq(arg, "ikv"))
        return INTERRUPTED_KEY_VAR;
    if (str_eq(arg, "interrupted-key-beau") || str_eq(arg, "intkey-beau") || str_eq(arg, "ikb"))
        return INTERRUPTED_KEY_BEAU;
    if (str_eq(arg, "interrupted-key") || str_eq(arg, "interruptedkey") ||
        str_eq(arg, "intkey") || str_eq(arg, "ik"))
        return INTERRUPTED_KEY;

    // Condi (plaintext-feedback substitution over a keyed alphabet).
    if (str_eq(arg, "condi") || str_eq(arg, "cond")) return CONDI;

    // Fractionated Morse (Morse fractionation over a keyed 26-letter alphabet; trigraph substitution).
    if (str_eq(arg, "fractionated-morse") || str_eq(arg, "fracmorse") ||
        str_eq(arg, "fmorse") || str_eq(arg, "fm")) return FRAC_MORSE;

    // Period column order transposition (AZdecrypt's "Period column order"; composable).
    if (str_eq(arg, "period-column") || str_eq(arg, "periodcol") ||
        str_eq(arg, "pcol") || str_eq(arg, "transpercol")) return PERIOD_COLUMN;

    // Period column order, space-robust: inserts searched blank/gap cells to repair a
    // dropped character / re-factorise the grid (spaces kept, never stripped).
    if (str_eq(arg, "period-column-space") || str_eq(arg, "periodcol-space") ||
        str_eq(arg, "pcol-space") || str_eq(arg, "pcolspace") ||
        str_eq(arg, "pcolsp") || str_eq(arg, "transpercolspace")) return PERIOD_COLUMN_SPACE;

    // Double columnar transposition, divide-and-conquer (IDP) solver.
    if (str_eq(arg, "transcol2-dc") || str_eq(arg, "transcol2dc") ||
        str_eq(arg, "dctrans") || str_eq(arg, "doublecol-dc") ||
        str_eq(arg, "dcol")) return TRANSCOL2_DC;

    // Pollux (Morse over a digit -> {dot,dash,x} map; deterministic exhaustive 3^10).
    if (str_eq(arg, "pollux") || str_eq(arg, "pol")) return POLLUX;

    // Morbit (Morse taken in pairs over a pair <-> digit map; deterministic exhaustive 9!).
    if (str_eq(arg, "morbit") || str_eq(arg, "mor")) return MORBIT;

    // Straddling Checkerboard (keyed-board digit fractionation; keyed labels + figure-shift).
    if (str_eq(arg, "straddling-checkerboard") || str_eq(arg, "straddling") ||
        str_eq(arg, "straddle") || str_eq(arg, "strad") || str_eq(arg, "sc"))
        return STRADDLING_CHECKERBOARD;

    // Monome-Dinome (keyed 3x8 box, 24-letter alphabet J->I/Z->Y; monome/dinome digit codes).
    if (str_eq(arg, "monome-dinome") || str_eq(arg, "monome") || str_eq(arg, "monomedinome") ||
        str_eq(arg, "mono-dinome") || str_eq(arg, "md"))
        return MONOME_DINOME;

    // Ragbaby (keyed 24-letter alphabet; per-letter shift = word-position number mod 24).
    if (str_eq(arg, "ragbaby") || str_eq(arg, "rag"))
        return RAGBABY;

    // Aristocrat (simple monoalphabetic substitution, word divisions preserved).
    if (str_eq(arg, "aristocrat") || str_eq(arg, "arist") || str_eq(arg, "aris"))
        return ARISTOCRAT;

    // Patristocrat (the same monoalphabetic substitution without word divisions; 5-letter groups).
    if (str_eq(arg, "patristocrat") || str_eq(arg, "patrist") || str_eq(arg, "patri") ||
        str_eq(arg, "pat") ||
        // cipher-generator "Keyword Substitution": a keyword-mixed monoalphabet, solid letters.
        str_eq(arg, "keywordsub") || str_eq(arg, "keyword-substitution") || str_eq(arg, "simplesub"))
        return PATRISTOCRAT;

    // Tridigital (keyed 3x10 block; digit-per-letter with a word-separator digit).
    if (str_eq(arg, "tridigital") || str_eq(arg, "tridigit") || str_eq(arg, "tridig") ||
        str_eq(arg, "td"))
        return TRIDIGITAL;

    // Checkerboard (keyed 5x5 square; plaintext letter -> row/col label digraph).
    if (str_eq(arg, "checkerboard") || str_eq(arg, "checker") || str_eq(arg, "cb"))
        return CHECKERBOARD;

    if (str_eq(arg, "sequence-transposition") || str_eq(arg, "sequencetransposition") ||
        str_eq(arg, "seqtrans") || str_eq(arg, "seqtransposition") || str_eq(arg, "st"))
        return SEQUENCE_TRANSPOSITION;

    // Grandpre (N x N word square; plaintext letter -> a 2-digit (row,col) code, homophonic).
    if (str_eq(arg, "grandpre") || str_eq(arg, "grandpré") || str_eq(arg, "gp"))
        return GRANDPRE;

    // Syllabary (10x10 square of 100 syllabary tokens; plaintext element -> a 2-digit code).
    if (str_eq(arg, "syllabary") || str_eq(arg, "syll") || str_eq(arg, "sy"))
        return SYLLABARY;

    // Key Phrase (a 26-letter phrase IS the cipher alphabet; ambiguous many-to-one decode).
    if (str_eq(arg, "keyphrase") || str_eq(arg, "key-phrase") || str_eq(arg, "kp"))
        return KEY_PHRASE;

    // Affine (monoalphabetic C = a*P + b mod 26; 312-key exhaustive).
    // Caesar (a = 1) and Atbash (a = 25, b = 25) are affine keys, so the 312-key exhaustive covers them.
    if (str_eq(arg, "affine") || str_eq(arg, "af") || str_eq(arg, "caesar") || str_eq(arg, "atbash"))
        return AFFINE;

    // Layered (Paradigm): outer Quagmire III o inner columnar transposition.
    if (str_eq(arg, "quagtrans") || str_eq(arg, "qtrans") || str_eq(arg, "quag-trans"))
        return QUAG_TRANS;

    // Layered (Paradigm): outer Hill o inner Quagmire III.
    if (str_eq(arg, "hillquag") || str_eq(arg, "hill-quag") || str_eq(arg, "hq"))
        return HILL_QUAG;

    // Running Key (Vigenere-family with a running-TEXT key; no period).
    if (str_eq(arg, "running-key") || str_eq(arg, "runningkey") ||
        str_eq(arg, "running") || str_eq(arg, "rk"))
        return RUNNING_KEY;

    // Baconian (biliteral 5-symbol substitution concealed in cover text).
    if (str_eq(arg, "baconian") || str_eq(arg, "bacon") || str_eq(arg, "bac"))
        return BACONIAN;

    // Compressocrat (fractionation twin of Fractionated Morse; {1,2,3} Huffman code + keyed alphabet).
    if (str_eq(arg, "compressocrat") || str_eq(arg, "compress") || str_eq(arg, "comp"))
        return COMPRESSOCRAT;

    // Return -1 to indicate invalid/unknown type.
    return -1;
}



// Short human-readable name for a cipher-type code (0..76). Returns NULL for a code
// that is not a real cipher type, so callers can skip gaps when iterating.
const char *cipher_type_name(int type) {
    switch (type) {
        case VIGENERE:                return "Vigenere";
        case QUAGMIRE_1:              return "Quagmire I";
        case QUAGMIRE_2:              return "Quagmire II";
        case QUAGMIRE_3:              return "Quagmire III";
        case QUAGMIRE_4:              return "Quagmire IV";
        case BEAUFORT:                return "Beaufort";
        case PORTA:                   return "Porta";
        case AUTOKEY_0:               return "Autokey (Vigenere)";
        case AUTOKEY_1:               return "Autokey (Quagmire I)";
        case AUTOKEY_2:               return "Autokey (Quagmire II)";
        case AUTOKEY_3:               return "Autokey (Quagmire III)";
        case AUTOKEY_4:               return "Autokey (Quagmire IV)";
        case AUTOKEY_BEAU:            return "Autokey (Beaufort)";
        case AUTOKEY_PORTA:           return "Autokey (Porta)";
        case TRANSMATRIX:             return "Transposition (matrix)";
        case TRANSPEROFFSET:          return "Transposition (period+offset)";
        case TRANSPOSITION:           return "Transposition (general)";
        case TRANSCOL:                return "Columnar transposition";
        case TRANSCOL2:               return "Double columnar transposition";
        case RAILFENCE:               return "Rail fence";
        case ROUTE:                   return "Route transposition";
        case AMSCO:                   return "Amsco";
        case MYSZKOWSKI:              return "Myszkowski";
        case REDEFENCE:               return "Redefence";
        case CADENUS:                 return "Cadenus";
        case NIHILIST:                return "Nihilist transposition";
        case SWAGMAN:                 return "Swagman";
        case GRILLE:                  return "Turning grille";
        case INDEP_PERIODIC:          return "Independent periodic substitution";
        case HOMOPHONIC:              return "Homophonic substitution";
        case PLAYFAIR:                return "Playfair";
        case BIFID:                   return "Bifid";
        case TRIFID:                  return "Trifid";
        case HILL:                    return "Hill";
        case GRONSFELD:               return "Gronsfeld";
        case PHILLIPS:                return "Phillips (Row)";
        case PHILLIPS_C:              return "Phillips (Column)";
        case PHILLIPS_RC:             return "Phillips (Row-Column)";
        case TWO_SQUARE:              return "Two-Square (horizontal)";
        case TWO_SQUARE_V:            return "Two-Square (vertical)";
        case FOUR_SQUARE:             return "Four-Square";
        case TRANSCOL_L:              return "Columnar-track (transcol-L)";
        case TRANSROUTECOL:           return "Route + column key";
        case TRANSTILE:               return "Tile transposition";
        case ADFGX:                   return "ADFGX";
        case ADFGVX:                  return "ADFGVX";
        case NIHILIST_SUB:            return "Nihilist Substitution (carry)";
        case NIHILIST_SUB_NC:         return "Nihilist Substitution (no-carry)";
        case NIHILIST_SUB_M100:       return "Nihilist Substitution (mod 100)";
        case GROMARK:                 return "Gromark";
        case GROMARK_PERIODIC:        return "Periodic Gromark";
        case NICODEMUS:               return "Nicodemus (Vigenere)";
        case NICODEMUS_VARIANT:       return "Nicodemus (Variant)";
        case NICODEMUS_BEAUFORT:      return "Nicodemus (Beaufort)";
        case BAZERIES:                return "Bazeries";
        case PORTAX:                  return "Portax";
        case PROGKEY:                 return "Progressive Key (Vigenere)";
        case PROGKEY_VAR:             return "Progressive Key (Variant)";
        case PROGKEY_BEAU:            return "Progressive Key (Beaufort)";
        case SLIDEFAIR:               return "Slidefair (Vigenere)";
        case SLIDEFAIR_VAR:           return "Slidefair (Variant)";
        case SLIDEFAIR_BEAU:          return "Slidefair (Beaufort)";
        case SERIATED_PLAYFAIR:       return "Seriated Playfair";
        case DIGRAFID:                return "Digrafid";
        case CM_BIFID:                return "CM Bifid";
        case TWIN_BIFID:              return "Twin Bifid";
        case TWIN_TRIFID:             return "Twin Trifid";
        case TRI_SQUARE:              return "Tri-Square";
        case INTERRUPTED_KEY:         return "Interrupted Key (Vigenere)";
        case INTERRUPTED_KEY_VAR:     return "Interrupted Key (Variant)";
        case INTERRUPTED_KEY_BEAU:    return "Interrupted Key (Beaufort)";
        case CONDI:                   return "Condi";
        case FRAC_MORSE:              return "Fractionated Morse";
        case PERIOD_COLUMN:           return "Period column order";
        case PERIOD_COLUMN_SPACE:     return "Period column order (space-robust)";
        case TRANSCOL2_DC:            return "Double columnar (divide & conquer)";
        case POLLUX:                  return "Pollux";
        case MORBIT:                  return "Morbit";
        case STRADDLING_CHECKERBOARD: return "Straddling Checkerboard";
        case RAGBABY:                 return "Ragbaby";
        case MONOME_DINOME:           return "Monome-Dinome";
        case ARISTOCRAT:              return "Aristocrat";
        case PATRISTOCRAT:            return "Patristocrat";
        case TRIDIGITAL:              return "Tridigital";
        case CHECKERBOARD:            return "Checkerboard";
        case SEQUENCE_TRANSPOSITION:  return "Sequence Transposition";
        case GRANDPRE:                return "Grandpre";
        case SYLLABARY:               return "Syllabary";
        case KEY_PHRASE:              return "Key Phrase";
        case AFFINE:                  return "Affine";
        case QUAG_TRANS:              return "Quagmire III o columnar transposition (layered)";
        case HILL_QUAG:               return "Hill o Quagmire III (layered)";
        case RUNNING_KEY:             return "Running Key";
        case BACONIAN:                return "Baconian";
        case COMPRESSOCRAT:           return "Compressocrat";
        case ENIGMA:                  return "Enigma";
        case CHAOCIPHER:              return "Chaocipher";
        case POSOFFSET:               return "Position-offset polyalphabetic";
        case RKTRANS:                 return "Running key + columnar transposition";
        case TRANSKEYLESS:            return "Keyless / small-parameter transpositions";
        case MTF:                     return "Move-to-front / move-to-back substitution";
        case DYNSUB:                  return "Dynamic substitution (Ritter)";
        case STEPKEY:                 return "Position-/text-keyed shift ciphers";
        case CHAOVARIANT:             return "Chaocipher variants (generic machine)";
        case KEYSTREAM:               return "Additive keystream (pi/e, LCG, lagged Fibonacci, Rule 30)";
        case DECKSTREAM:              return "Deck / state ciphers (Solitaire, Mirdek, RC4/Spritz-26)";
        case WHEEL:                   return "Small stepping machines (single rotor, Kryha, LC4)";
        case ROTORMACHINE:            return "Rotor / pin-and-lug machines (Typex, M-209, SIGABA)";
        case K4LIKE:                  return "K4-like layered schemes (generator pipelines)";
        case HANDCODE:                return "Hand systems (Alberti, Two-Line Pair, dummy groups, book cipher)";
        case PAIR_MERGE:              return "Pair-merge (two-stream unit) transposition";
        default:                      return NULL;
    }
}



// Comma-separated -type aliases for a cipher-type code, mirroring the alias chains in
// parse_cipher_type() above. Where the same token appears under two types, it is listed
// only under the type parse_cipher_type() resolves it to (the earliest match) -- e.g.
// "dcol" resolves to the double columnar (18), not the divide-&-conquer solver (73).
const char *cipher_type_aliases(int type) {
    switch (type) {
        case VIGENERE:                return "vig, vigenere";
        case QUAGMIRE_1:              return "q1, quag1, quagmire1";
        case QUAGMIRE_2:              return "q2, quag2, quagmire2";
        case QUAGMIRE_3:              return "q3, quag3, quagmire3, keyedgronsfeld";
        case QUAGMIRE_4:              return "q4, quag4, quagmire4";
        case BEAUFORT:                return "beau, beaufort";
        case PORTA:                   return "porta";
        case AUTOKEY_0:               return "auto, autokey, auto0, autovig";
        case AUTOKEY_1:               return "auto1, autokey1, autoquag1";
        case AUTOKEY_2:               return "auto2, autokey2, autoquag2";
        case AUTOKEY_3:               return "auto3, autokey3, autoquag3";
        case AUTOKEY_4:               return "auto4, autokey4, autoquag4";
        case AUTOKEY_BEAU:            return "auto5, abeau, autobeau, autobeaufort";
        case AUTOKEY_PORTA:           return "auto6, aporta, autoporta";
        case TRANSMATRIX:             return "transmatrix, tmatrix, matrix";
        case TRANSPEROFFSET:          return "transperoffset, transperiodoffset, transperoff, tpo";
        case TRANSPOSITION:           return "trans, transpo, transposition";
        case TRANSCOL:                return "transcol, transpocolumnar, columnar, col";
        case TRANSCOL2:               return "transcol2, doublecolumnar, doublecol, dcol";
        case RAILFENCE:               return "railfence, rail, rails, varrailfence";
        case ROUTE:                   return "route, routetransposition, routetramp";
        case AMSCO:                   return "amsco";
        case MYSZKOWSKI:              return "myszkowski, mysz";
        case REDEFENCE:               return "redefence, rede";
        case CADENUS:                 return "cadenus";
        case NIHILIST:                return "nihilist, nihilisttransposition, nihilisttramp";
        case SWAGMAN:                 return "swagman";
        case GRILLE:                  return "grille, turninggrille";
        case INDEP_PERIODIC:          return "indep, indperiodic, periodicsub, indepperiodic";
        case HOMOPHONIC:              return "homophonic, homophone, homo";
        case PLAYFAIR:                return "playfair, pf";
        case BIFID:                   return "bifid, bf";
        case TRIFID:                  return "trifid, tf, tri";
        case HILL:                    return "hill";
        case GRONSFELD:               return "gronsfeld, gron";
        case PHILLIPS:                return "phillips, phil";
        case PHILLIPS_C:              return "phillips-c, phillipsc, phillips_c, phillipscolumn";
        case PHILLIPS_RC:             return "phillips-rc, phillipsrc, phillips_rc, phillipsrowcolumn";
        case TWO_SQUARE:              return "twosquare, two-square, 2square, 2sq, ts";
        case TWO_SQUARE_V:            return "twosquare-v, twosquarev, two-square-v, 2square-v, 2sq-v, tsv";
        case FOUR_SQUARE:             return "foursquare, four-square, 4square, 4sq, fs";
        case TRANSCOL_L:              return "transcol-l, transcoll, columnar-track, coltrack, transcoltrack";
        case TRANSROUTECOL:           return "transroutecol, routecol, routecolumnar, chain";
        case TRANSTILE:               return "transtile, tile, subgrid";
        case ADFGX:                   return "adfgx";
        case ADFGVX:                  return "adfgvx, adfg";
        case NIHILIST_SUB:            return "nihilist-sub, nihilistsub, nihilistsubstitution, nihsub";
        case NIHILIST_SUB_NC:         return "nihilist-sub-nc, nihilistsubnc, nihilist-sub-nocarry, nihsub-nc";
        case NIHILIST_SUB_M100:       return "nihilist-sub-m100, nihilistsubm100, nihilist-sub-mod100, nihsub-m100";
        case GROMARK:                 return "gromark, gromark-basic, gm";
        case GROMARK_PERIODIC:        return "gromark-periodic, periodicgromark, gromark-p, pgromark";
        case NICODEMUS:               return "nicodemus, nico";
        case NICODEMUS_VARIANT:       return "nicodemus-variant, nicodemus-v, nicov";
        case NICODEMUS_BEAUFORT:      return "nicodemus-beaufort, nicodemus-b, nicob";
        case BAZERIES:                return "bazeries, baz";
        case PORTAX:                  return "portax, ptx";
        case PROGKEY:                 return "progkey, pk, progressivekey";
        case PROGKEY_VAR:             return "progkey-var, progkey-v, pkv";
        case PROGKEY_BEAU:            return "progkey-beau, progkey-b, pkb";
        case SLIDEFAIR:               return "slidefair, sf";
        case SLIDEFAIR_VAR:           return "slidefair-var, slidefair-v, sfv";
        case SLIDEFAIR_BEAU:          return "slidefair-beau, slidefair-b, sfb";
        case SERIATED_PLAYFAIR:       return "seriated-playfair, seriatedplayfair, serpf, spf";
        case DIGRAFID:                return "digrafid, df, dgf";
        case CM_BIFID:                return "cm-bifid, cmbifid, cmb";
        case TWIN_BIFID:              return "twin-bifid, twinbifid, tbf  (needs -cipher2)";
        case TWIN_TRIFID:             return "twin-trifid, twintrifid, ttf  (needs -cipher2)";
        case TRI_SQUARE:              return "trisquare, tri-square, 3square, 3sq, trisq";
        case INTERRUPTED_KEY:         return "interrupted-key, interruptedkey, intkey, ik";
        case INTERRUPTED_KEY_VAR:     return "interrupted-key-var, intkey-var, ikv";
        case INTERRUPTED_KEY_BEAU:    return "interrupted-key-beau, intkey-beau, ikb";
        case CONDI:                   return "condi, cond";
        case FRAC_MORSE:              return "fractionated-morse, fracmorse, fmorse, fm";
        case PERIOD_COLUMN:           return "period-column, periodcol, pcol, transpercol";
        case PERIOD_COLUMN_SPACE:     return "period-column-space, periodcol-space, pcol-space, pcolspace, pcolsp, transpercolspace";
        case TRANSCOL2_DC:            return "transcol2-dc, transcol2dc, dctrans, doublecol-dc";
        case POLLUX:                  return "pollux, pol";
        case MORBIT:                  return "morbit, mor";
        case STRADDLING_CHECKERBOARD: return "straddling-checkerboard, straddling, straddle, strad, sc";
        case RAGBABY:                 return "ragbaby, rag";
        case MONOME_DINOME:           return "monome-dinome, monome, mono-dinome, md";
        case ARISTOCRAT:              return "aristocrat, arist, aris";
        case PATRISTOCRAT:            return "patristocrat, patrist, patri, pat, keywordsub";
        case TRIDIGITAL:              return "tridigital, tridigit, tridig, td";
        case CHECKERBOARD:            return "checkerboard, checker, cb";
        case SEQUENCE_TRANSPOSITION:  return "sequence-transposition, seqtrans, st";
        case GRANDPRE:                return "grandpre, gp";
        case SYLLABARY:               return "syllabary, syll, sy";
        case KEY_PHRASE:              return "keyphrase, key-phrase, kp";
        case AFFINE:                  return "affine, af, caesar, atbash";
        case QUAG_TRANS:              return "quagtrans, qtrans, quag-trans";
        case HILL_QUAG:               return "hillquag, hill-quag, hq";
        case RUNNING_KEY:             return "running-key, runningkey, rk";
        case BACONIAN:                return "baconian, bacon, bac";
        case COMPRESSOCRAT:           return "compressocrat, compress, comp";
        case ENIGMA:                  return "enigma, enig";
        case CHAOCIPHER:              return "chaocipher, chao";
        case POSOFFSET:               return "posoffset, position-offset, poff";
        case RKTRANS:                 return "rktrans, rk-trans, runningkey-transposition";
        case TRANSKEYLESS:            return "transkeyless, keyless, tkl";
        case MTF:                     return "mtf, mtb, move-to-front, move-to-back";
        case DYNSUB:                  return "dynsub, dynamic-substitution, ritter";
        case STEPKEY:                 return "stepkey, stepshift, sk";
        case CHAOVARIANT:             return "chaovariant, chao-variant, chaov";
        case KEYSTREAM:               return "keystream, ks, additive-keystream";
        case DECKSTREAM:              return "deckstream, solitaire, deck, mirdek";
        case WHEEL:                   return "wheel, rotor, kryha, lc4";
        case ROTORMACHINE:            return "rotormachine, typex, m209, sigaba";
        case K4LIKE:                  return "k4like, k4-like, k4l, k4l_<scheme>";
        case HANDCODE:                return "handcode, hand, alberti, twolinepair, dummygroups, bookcipher";
        case PAIR_MERGE:              return "pairmerge, pair-merge, twostream, jarl";
        default:                      return NULL;
    }
}




