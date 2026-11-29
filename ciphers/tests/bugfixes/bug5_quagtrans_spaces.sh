#!/bin/bash
# Bug 5: quagtrans (type 88) segfaulted on any ciphertext containing spaces or
# punctuation. decode_cipher() encodes those as NEGATIVE sentinels, and the outer
# Quagmire stage (quagmire_decrypt, derive_optimal_cycleword, the period IoC) used
# them as indices into 26-entry tables.
#
# Fix: quagmire_decrypt/encrypt pass sentinels through (the cycleword still advances
# over them, as engine_build_hist assumes), derive_optimal_cycleword's standalone
# histogram and the layered period IoC skip them; the inner columnar keeps them as
# genuine grid cells (as the pure-transposition types do).
# All-letter ciphers are bit-identical (Paradigm PK3/PK4/PK6 outputs unchanged).
#
# bug5_quagtrans_spaces.txt is a 168-char original Da Vinci-themed passage (word spacing
# and periods kept) through a K=7 columnar (order 1 0 2 5 6 4 3), then Quagmire III
# over the stream (alphabet KRYPTOS, cycleword LIGHT; the key is aligned to cipher
# positions, so it advances over spaces too -- the engine-wide convention).
SRC="$(cd "$(dirname "$0")/../../.." && pwd)"
D="$SRC/ciphers/tests/bugfixes"
PT=$("$SRC/colossus" -type quagtrans -depth 1 -plaintextkeyword KRYPTOS -cyclewordlen 5 \
      -mincols 2 -maxcols 8 -nrestarts 1 -seed 1 \
      -cipher "$D/bug5_quagtrans_spaces.txt" \
      -ngramsize 5 -ngramfile "$SRC/ngram_data/english/english_quintgrams.txt" -logprob \
      2>/dev/null | grep '^>>>' | awk -F', ' '{print $NF}')
if [ "$PT" = "$(head -1 "$D/bug5_quagtrans_spaces.solution")" ]; then
    echo "PASS: spaced quagtrans cipher solved exactly (spaces/periods preserved)"
else
    echo "FAIL: got '$PT'"; exit 1
fi
