#!/bin/bash
# Bug 6: plain Quagmire I-IV and Vigenere (all decrypt through quagmire_decrypt) read
# ct_inverse[sentinel] out of bounds on ciphertext with spaces/punctuation, and wrote
# garbage letters into the sentinel cells of the decrypt.
#
# Fix: quagmire_decrypt/encrypt pass sentinels through unchanged; the cycleword still
# advances over them (key aligned to cipher positions, matching engine_build_hist).
# All-letter ciphers are bit-identical.
#
# bug6_quagmire_spaces_{q3,vig}.txt: a 336-char original Da Vinci-themed passage under Quagmire III
# (KRYPTOS alphabet) / Vigenere, cycleword LIGHT. Asserts exact plaintext recovery.
SRC="$(cd "$(dirname "$0")/../../.." && pwd)"
D="$SRC/ciphers/tests/bugfixes"
SOL="$(head -1 "$D/bug6_quagmire_spaces.solution")"
fail=0
for t in "q3:-plaintextkeyword KRYPTOS" "vig:"; do
    type=${t%%:*}; extra=${t#*:}
    out=$("$SRC/colossus" -type $type $extra -cyclewordlen 5 -seed 1 \
          -nrestarts 50 -nhillclimbs 500 \
          -cipher "$D/bug6_quagmire_spaces_$type.txt" \
          -ngramsize 4 -ngramfile "$SRC/ngram_data/english/english_quadgrams.txt" 2>/dev/null)
    if echo "$out" | grep -qxF "$SOL"; then echo "PASS: $type spaced cipher solved exactly"
    else echo "FAIL: $type"; fail=1; fi
done
exit $fail
