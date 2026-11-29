#ifndef PAIR_MERGE_SOLVER_H
#define PAIR_MERGE_SOLVER_H

// Pair-merge (two-stream unit) transposition -- e.g. the "jarl" 6 x 28 test cipher.
//
// Cipher model. The plaintext (letters, spaces and punctuation, all of them real cells)
// is cut into units of `unit` characters (2 for jarl). Each unit is dealt, in plaintext
// order, to one of two streams. Stream A owns a subset of the grid rows, stream B the
// rest; each stream is written into its own rows in a fixed reading order:
//   PM_ORDER_COL  unit-column by unit-column, top to bottom within a column (jarl);
//   PM_ORDER_ROW  row by row, left to right.
// There is no key: the recipient knows the row split and reading order, and decides
// from the sense of the text where the plaintext switches between the streams.
//
// Attack. For a fixed grid/unit/order/row split, the plaintext is an order-preserving
// interleave (merge) of the two unit streams. The best merge under a space-inclusive
// character n-gram model is found EXACTLY by Viterbi over (units used from A, units
// used from B, last order-1 emitted characters): the n-gram score of the future depends
// only on that state. A dictionary penalty for each completed non-word is added on top
// (a few hypotheses per state, keyed by the partial word, so it stays near-exact). The
// solver sweeps every two-way row split, both reading orders and unit sizes 1..3, and
// the score picks the winner.
//
// Model selection. The configurations are not equally flexible: in row order a unit-u
// merge is also a unit-1 merge, so a smaller unit can only score higher and would win by
// overfitting. Each configuration's score therefore has log10 C(na+nb, na) -- the
// description length of its merge pattern -- subtracted (MDL / uniform prior over
// patterns), which favours larger units and more lopsided row splits unless the text
// really needs the extra freedom. Punctuation scores as a word break and absorbs a
// following space (". " is one break); other spaces are scored by the table.

#include "colossus.h"
#include "spaces.h"
#include "pair_merge.h"

// Stream symbols: 0..25 letters, SPACES_SYM_SPACE (26) for a space, PM_SYM_PUNCT for any
// other character (scored as a word break; a space straight after it is not re-scored).
#define PM_SYM_PUNCT 27
int pair_merge_sym(char ch);

// Exact best merge of two unit streams. symA/symB hold the streams' characters as
// pair_merge_sym() symbols, na/nb
// units of `unit` characters each. ws may be NULL (no word penalty). Writes the merge
// pattern (na + nb entries) and returns its score: log10 n-gram + -word_penalty per
// completed non-word. Returns -INFINITY if the state space is too large.
double pair_merge_viterbi(const int symA[], int na, const int symB[], int nb, int unit,
                          const SpacesNgramTable *tbl, const WordSet *ws,
                          double word_penalty, unsigned char pattern_out[]);

// Score one given merge pattern under exactly the Viterbi's model (so a test can check
// that the Viterbi optimum is >= the true pattern's score). -INFINITY if the pattern
// overdraws a stream.
double pair_merge_score_pattern(const int symA[], int na, const int symB[], int nb, int unit,
                                const SpacesNgramTable *tbl, const WordSet *ws,
                                double word_penalty, const unsigned char pattern[]);

// Best configuration found by pair_merge_search.
typedef struct {
    double score;
    int width, unit, order, mask;     // mask: bit r set = grid row r (0-based) is in stream A
    long long n_tried, n_skipped;     // configurations scored / skipped as too large
    unsigned char pattern[MAX_CIPHER_LENGTH];   // merge pattern, 1 = unit from stream A
} PMResult;

// Full blind sweep over grid widths wmin..wmax (2..PM_MAX_ROWS rows), the given unit sizes
// and reading orders, and every two-way row split (row 0 in stream A). grid is the
// row-major ciphertext (len characters). Two phases per grid/unit/order: every row split
// is screened by a cheap pass (one hypothesis per state, no dictionary; n_threads workers),
// then the PM_SCREEN best get the full model. Scores include the MDL term, so they are
// comparable across configurations. Deterministic for any n_threads. Returns the best
// score (-INFINITY if nothing fit).
double pair_merge_search(const char *grid, int len, int wmin, int wmax,
                         const int units[], int n_units, const int orders[], int n_orders,
                         const SpacesNgramTable *tbl, const WordSet *ws, double pen,
                         int n_threads, PMResult *best, bool verbose);

void solve_pair_merge(char *ciphertext_str, char *cribtext_str,
    ColossusConfig *cfg, SharedData *shared,
    int cipher_indices[], int cipher_len,
    int crib_indices[], int crib_positions[], int n_cribs);

#endif
