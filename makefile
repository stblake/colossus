#
#   makefile
#

# Build with Homebrew GCC (gcc-16), not Apple clang's `gcc` shim. gcc-16 is the
# reference toolchain (matches the Apple Silicon dev box); it is stricter and
# surfaces warnings clang hides. On Apple Silicon it is /opt/homebrew/bin/gcc-16,
# on Intel /usr/local/bin/gcc-16 -- both on PATH as `gcc-16`. `brew install gcc`.
#
# -Werror keeps the build warning-free: every target (the binary, the unit tests, the
# `make testopt` solver regressions, and the tools/*_gen generators) shares this $(CC),
# so a new -Wall warning anywhere fails the build instead of scrolling past. If a future
# gcc release introduces a spurious warning, fix it at the source or drop -Werror here.
CC=gcc-16 -Wall -Werror -O3 -funroll-loops -pthread

# CC=gcc-16 -Wall -Werror -lm -g -O0

# Sources live under src/<cipher-class>/. All local #includes are flat
# (#include "foo.h"), so the compiler finds every header via these -I paths
# regardless of which subdirectory it lives in.
SRC=src
INCLUDES=-I$(SRC)/core -I$(SRC)/polyalphabetic -I$(SRC)/transposition -I$(SRC)/polygraphic -I$(SRC)/substitution -I$(SRC)/machine -I$(SRC)/stream

# Install location for `make install`. The binary goes in $(BINDIR), which is on
# the default macOS/Linux PATH, so `colossus` is runnable from anywhere. Override
# the prefix with e.g. `make install PREFIX=$HOME/.local` (no sudo needed); the
# default /usr/local usually needs `sudo make install`.
PREFIX=/usr/local
BINDIR=$(PREFIX)/bin
# Data dir (n-gram tables + default dictionary) for `make install-data`. The binary
# falls back to it for relative -ngramfile/-dictionary paths not found in cwd (after
# $COLOSSUS_DATA), so an installed colossus works from any experiment directory.
DATADIR=$(PREFIX)/share/colossus

CORE=$(SRC)/core
POLY=$(SRC)/polyalphabetic
TRANS=$(SRC)/transposition
GRAPH=$(SRC)/polygraphic
SUBST=$(SRC)/substitution
MACHINE=$(SRC)/machine
STREAM=$(SRC)/stream

# Cipher primitives (decrypt math, shared by the solvers and the unit tests).
PRIMITIVES=$(CORE)/utils.c $(CORE)/parse.c $(CORE)/dict.c $(CORE)/spaces.c $(TRANS)/transpositions.c $(TRANS)/period_column.c $(TRANS)/pair_merge.c $(CORE)/perioc.c $(POLY)/quagmire.c $(POLY)/vigenere.c $(POLY)/gronsfeld.c $(POLY)/gromark.c $(POLY)/nicodemus.c $(POLY)/porta.c $(POLY)/beaufort.c $(POLY)/autokey.c $(CORE)/optimal_cycleword.c $(GRAPH)/playfair.c $(GRAPH)/bifid.c $(GRAPH)/trifid.c $(GRAPH)/hill.c $(GRAPH)/phillips.c $(GRAPH)/twosquare.c $(GRAPH)/foursquare.c $(GRAPH)/adfgvx.c $(GRAPH)/nihilist_sub.c $(GRAPH)/bazeries.c $(GRAPH)/portax.c $(POLY)/progkey.c $(GRAPH)/slidefair.c $(GRAPH)/seriated_playfair.c $(GRAPH)/digrafid.c $(GRAPH)/cm_bifid.c $(GRAPH)/twin_bifid.c $(GRAPH)/twin_trifid.c $(GRAPH)/trisquare.c $(POLY)/intkey.c $(POLY)/condi.c $(GRAPH)/fracmorse.c $(GRAPH)/pollux.c $(GRAPH)/morbit.c $(GRAPH)/straddling_checkerboard.c $(GRAPH)/monome_dinome.c $(GRAPH)/tridigital.c $(GRAPH)/checkerboard.c $(TRANS)/sequence_transposition.c $(GRAPH)/grandpre.c $(GRAPH)/syllabary.c $(SUBST)/ragbaby.c $(SUBST)/aristocrat.c $(SUBST)/keyphrase.c $(SUBST)/affine.c $(POLY)/running_key.c $(GRAPH)/baconian.c $(GRAPH)/compressocrat.c $(MACHINE)/enigma.c $(MACHINE)/chaocipher.c $(CORE)/keyed_alpha.c $(POLY)/posoffset.c $(TRANS)/keyless_trans.c $(SUBST)/mtf.c $(SUBST)/dynsub.c $(POLY)/stepkey.c $(MACHINE)/chaomachine.c $(STREAM)/keystream.c $(STREAM)/deckstream.c $(MACHINE)/wheel.c $(MACHINE)/rotormachine.c $(POLY)/k4like.c $(SUBST)/handcode.c

# Cipher-agnostic core + per-cipher-type solver modules (split out of colossus.c).
SOLVERS=$(CORE)/engine.c $(CORE)/scoring.c $(TRANS)/trans_common.c $(POLY)/polyalpha_solver.c $(POLY)/gromark_solver.c $(POLY)/nicodemus_solver.c $(TRANS)/transmatrix_solver.c $(TRANS)/permutation_solver.c $(TRANS)/columnar_solver.c $(TRANS)/columnar_track_solver.c $(TRANS)/route_chain_solver.c $(TRANS)/tile_solver.c $(TRANS)/period_column_solver.c $(TRANS)/period_column_space_solver.c $(TRANS)/pair_merge_solver.c $(TRANS)/double_transposition_solver.c $(TRANS)/railfence_solver.c $(TRANS)/route_solver.c $(TRANS)/amsco_solver.c $(TRANS)/myszkowski_solver.c $(TRANS)/redefence_solver.c $(TRANS)/cadenus_solver.c $(TRANS)/nihilist_solver.c $(TRANS)/swagman_solver.c $(TRANS)/grille_solver.c $(SUBST)/indep_solver.c $(SUBST)/homophonic_solver.c $(GRAPH)/playfair_solver.c $(GRAPH)/bifid_solver.c $(GRAPH)/trifid_solver.c $(GRAPH)/hill_solver.c $(GRAPH)/phillips_solver.c $(GRAPH)/twosquare_solver.c $(GRAPH)/foursquare_solver.c $(GRAPH)/adfgvx_solver.c $(GRAPH)/nihilist_sub_solver.c $(GRAPH)/bazeries_solver.c $(GRAPH)/portax_solver.c $(POLY)/progkey_solver.c $(GRAPH)/slidefair_solver.c $(GRAPH)/seriated_playfair_solver.c $(GRAPH)/digrafid_solver.c $(GRAPH)/cm_bifid_solver.c $(GRAPH)/twin_bifid_solver.c $(GRAPH)/twin_trifid_solver.c $(GRAPH)/trisquare_solver.c $(POLY)/intkey_solver.c $(POLY)/condi_solver.c $(GRAPH)/fracmorse_solver.c $(GRAPH)/pollux_solver.c $(GRAPH)/morbit_solver.c $(GRAPH)/straddling_checkerboard_solver.c $(GRAPH)/monome_dinome_solver.c $(GRAPH)/tridigital_solver.c $(GRAPH)/checkerboard_solver.c $(TRANS)/sequence_transposition_solver.c $(GRAPH)/grandpre_solver.c $(GRAPH)/syllabary_solver.c $(SUBST)/ragbaby_solver.c $(SUBST)/aristocrat_solver.c $(SUBST)/keyphrase_solver.c $(SUBST)/affine_solver.c $(POLY)/layered_solver.c $(GRAPH)/hill_quag_solver.c $(POLY)/running_key_solver.c $(GRAPH)/baconian_solver.c $(GRAPH)/compressocrat_solver.c $(MACHINE)/enigma_solver.c $(MACHINE)/enigma_bombe.c $(MACHINE)/chaocipher_solver.c $(POLY)/posoffset_solver.c $(POLY)/rktrans_solver.c $(TRANS)/transkeyless_solver.c $(SUBST)/mtf_solver.c $(SUBST)/dynsub_solver.c $(POLY)/stepkey_solver.c $(MACHINE)/chaovariant_solver.c $(STREAM)/keystream_solver.c $(STREAM)/deckstream_solver.c $(MACHINE)/wheel_solver.c $(MACHINE)/rotormachine_solver.c $(POLY)/k4like_solver.c $(SUBST)/handcode_solver.c

# The full solver translation-unit set (everything but the test harnesses).
SOLVER_SRC=$(PRIMITIVES) $(SOLVERS) $(CORE)/colossus.c

all:
	$(CC) $(INCLUDES) -DCOLOSSUS_DATADIR=\"$(DATADIR)\" $(SOLVER_SRC) -o colossus

# Install the built binary somewhere on PATH so `colossus` runs from any directory.
# Builds first, then copies ./colossus into $(BINDIR). Use `sudo make install` for the
# default /usr/local, or point PREFIX at a user-writable dir (e.g. PREFIX=$HOME/.local).
# NOTE: ciphertext/crib files resolve against the CURRENT directory; relative n-gram and
# dictionary paths fall back to $COLOSSUS_DATA, then $(DATADIR) (see install-data).
install: all
	install -d $(DESTDIR)$(BINDIR)
	install -m 755 colossus $(DESTDIR)$(BINDIR)/colossus

uninstall:
	rm -f $(DESTDIR)$(BINDIR)/colossus

# Install the n-gram tables + default dictionary into $(DATADIR) (~7 GB; separate from
# `install` so a binary-only reinstall stays fast). rsync only copies what changed.
install-data:
	install -d $(DESTDIR)$(DATADIR)
	rsync -a --exclude .DS_Store ngram_data $(DESTDIR)$(DATADIR)/
	install -m 644 OxfordEnglishWords.txt $(DESTDIR)$(DATADIR)/OxfordEnglishWords.txt

uninstall-data:
	rm -rf $(DESTDIR)$(DATADIR)

# Fast unit tests of the primitives (sub-second). Add -lm on Linux.
#   test_transpositions   : the transposition primitives (transpositions.c)
#   test_ciphers          : the cipher primitives (vigenere/beaufort/porta/quagmire/autokey)
#   test_optimal_cycleword : deterministic optimal-cycleword recovery
#   test_playfair         : the Playfair primitives (grid build / encrypt / decrypt / prepare)
test:
	$(CC) $(INCLUDES) tests/test_transpositions.c $(CORE)/utils.c $(TRANS)/transpositions.c -o tests/test_transpositions
	./tests/test_transpositions
	$(CC) $(INCLUDES) tests/test_ciphers.c $(CORE)/utils.c $(POLY)/quagmire.c $(POLY)/vigenere.c $(POLY)/porta.c $(POLY)/beaufort.c $(POLY)/autokey.c -o tests/test_ciphers
	./tests/test_ciphers
	$(CC) $(INCLUDES) tests/test_gronsfeld.c $(CORE)/utils.c $(POLY)/gronsfeld.c $(POLY)/vigenere.c $(POLY)/quagmire.c -o tests/test_gronsfeld
	./tests/test_gronsfeld
	$(CC) $(INCLUDES) tests/test_optimal_cycleword.c $(CORE)/utils.c $(POLY)/quagmire.c $(POLY)/vigenere.c $(POLY)/porta.c $(POLY)/beaufort.c $(CORE)/optimal_cycleword.c -o tests/test_optimal_cycleword
	./tests/test_optimal_cycleword
	$(CC) $(INCLUDES) tests/test_held_karp.c $(TRANS)/trans_common.c $(CORE)/scoring.c $(CORE)/utils.c $(CORE)/dict.c $(CORE)/spaces.c -o tests/test_held_karp
	./tests/test_held_karp
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_layered.c $(SOLVER_SRC) -o tests/test_layered
	./tests/test_layered
	$(CC) $(INCLUDES) tests/test_playfair.c $(CORE)/utils.c $(GRAPH)/playfair.c -o tests/test_playfair
	./tests/test_playfair
	$(CC) $(INCLUDES) tests/test_bifid.c $(CORE)/utils.c $(GRAPH)/bifid.c -o tests/test_bifid
	./tests/test_bifid
	$(CC) $(INCLUDES) tests/test_trifid.c $(CORE)/utils.c $(GRAPH)/trifid.c -o tests/test_trifid
	./tests/test_trifid
	$(CC) $(INCLUDES) tests/test_hill.c $(CORE)/utils.c $(GRAPH)/hill.c -o tests/test_hill
	./tests/test_hill
	$(CC) $(INCLUDES) tests/test_phillips.c $(CORE)/utils.c $(GRAPH)/phillips.c -o tests/test_phillips
	./tests/test_phillips
	$(CC) $(INCLUDES) tests/test_twosquare.c $(CORE)/utils.c $(GRAPH)/twosquare.c $(GRAPH)/playfair.c -o tests/test_twosquare
	./tests/test_twosquare
	$(CC) $(INCLUDES) tests/test_foursquare.c $(CORE)/utils.c $(GRAPH)/foursquare.c -o tests/test_foursquare
	./tests/test_foursquare
	$(CC) $(INCLUDES) tests/test_trisquare.c $(CORE)/utils.c $(GRAPH)/trisquare.c $(GRAPH)/bifid.c -o tests/test_trisquare
	./tests/test_trisquare
	$(CC) $(INCLUDES) tests/test_adfgvx.c $(CORE)/utils.c $(GRAPH)/adfgvx.c $(GRAPH)/bifid.c $(TRANS)/transpositions.c -o tests/test_adfgvx
	./tests/test_adfgvx
	$(CC) $(INCLUDES) tests/test_nihilist_sub.c $(CORE)/utils.c $(GRAPH)/nihilist_sub.c -o tests/test_nihilist_sub
	./tests/test_nihilist_sub
	$(CC) $(INCLUDES) tests/test_gromark.c $(CORE)/utils.c $(POLY)/gromark.c -o tests/test_gromark
	./tests/test_gromark
	$(CC) $(INCLUDES) tests/test_nicodemus.c $(CORE)/utils.c $(POLY)/nicodemus.c $(POLY)/quagmire.c $(POLY)/vigenere.c $(POLY)/beaufort.c -o tests/test_nicodemus
	./tests/test_nicodemus
	$(CC) $(INCLUDES) tests/test_bazeries.c $(CORE)/utils.c $(GRAPH)/bazeries.c $(GRAPH)/bifid.c -o tests/test_bazeries
	./tests/test_bazeries
	$(CC) $(INCLUDES) tests/test_portax.c $(CORE)/utils.c $(GRAPH)/portax.c -o tests/test_portax
	./tests/test_portax
	$(CC) $(INCLUDES) tests/test_progkey.c $(CORE)/utils.c $(POLY)/progkey.c $(POLY)/vigenere.c $(POLY)/beaufort.c $(POLY)/quagmire.c -o tests/test_progkey
	./tests/test_progkey
	$(CC) $(INCLUDES) tests/test_intkey.c $(CORE)/utils.c $(POLY)/intkey.c $(POLY)/vigenere.c $(POLY)/beaufort.c $(POLY)/quagmire.c -o tests/test_intkey
	./tests/test_intkey
	$(CC) $(INCLUDES) tests/test_condi.c $(CORE)/utils.c $(POLY)/condi.c -o tests/test_condi
	./tests/test_condi
	$(CC) $(INCLUDES) tests/test_slidefair.c $(CORE)/utils.c $(GRAPH)/slidefair.c -o tests/test_slidefair
	./tests/test_slidefair
	$(CC) $(INCLUDES) tests/test_seriated_playfair.c $(CORE)/utils.c $(GRAPH)/seriated_playfair.c $(GRAPH)/playfair.c -o tests/test_seriated_playfair
	./tests/test_seriated_playfair
	$(CC) $(INCLUDES) tests/test_digrafid.c $(CORE)/utils.c $(GRAPH)/digrafid.c $(GRAPH)/bifid.c -o tests/test_digrafid
	./tests/test_digrafid
	$(CC) $(INCLUDES) tests/test_cm_bifid.c $(CORE)/utils.c $(GRAPH)/cm_bifid.c $(GRAPH)/bifid.c -o tests/test_cm_bifid
	./tests/test_cm_bifid
	$(CC) $(INCLUDES) tests/test_pair_merge.c $(CORE)/utils.c $(TRANS)/pair_merge.c -o tests/test_pair_merge
	./tests/test_pair_merge
	$(CC) $(INCLUDES) tests/test_posoffset.c $(CORE)/utils.c $(CORE)/keyed_alpha.c $(POLY)/posoffset.c -o tests/test_posoffset
	./tests/test_posoffset
	$(CC) $(INCLUDES) tests/test_keyless_trans.c $(CORE)/utils.c $(TRANS)/keyless_trans.c -o tests/test_keyless_trans
	./tests/test_keyless_trans
	$(CC) $(INCLUDES) tests/test_mtf.c $(CORE)/utils.c $(SUBST)/mtf.c -o tests/test_mtf
	./tests/test_mtf
	$(CC) $(INCLUDES) tests/test_dynsub.c $(CORE)/utils.c $(SUBST)/dynsub.c -o tests/test_dynsub
	./tests/test_dynsub
	$(CC) $(INCLUDES) tests/test_stepkey.c $(CORE)/utils.c $(POLY)/stepkey.c -o tests/test_stepkey
	./tests/test_stepkey
	$(CC) $(INCLUDES) tests/test_chaomachine.c $(CORE)/utils.c $(MACHINE)/chaomachine.c $(MACHINE)/chaocipher.c -o tests/test_chaomachine
	./tests/test_chaomachine
	$(CC) $(INCLUDES) tests/test_keystream.c $(CORE)/utils.c $(STREAM)/keystream.c -o tests/test_keystream
	./tests/test_keystream
	$(CC) $(INCLUDES) tests/test_deckstream.c $(CORE)/utils.c $(STREAM)/deckstream.c -o tests/test_deckstream
	./tests/test_deckstream
	$(CC) $(INCLUDES) tests/test_wheel.c $(CORE)/utils.c $(MACHINE)/wheel.c -o tests/test_wheel
	./tests/test_wheel
	$(CC) $(INCLUDES) tests/test_rotormachine.c $(CORE)/utils.c $(MACHINE)/rotormachine.c -o tests/test_rotormachine
	./tests/test_rotormachine
	$(CC) $(INCLUDES) tests/test_k4like.c $(CORE)/utils.c $(POLY)/k4like.c $(SUBST)/mtf.c -o tests/test_k4like
	./tests/test_k4like
	$(CC) $(INCLUDES) tests/test_handcode.c $(CORE)/utils.c $(CORE)/keyed_alpha.c $(SUBST)/handcode.c -o tests/test_handcode
	./tests/test_handcode
	$(CC) $(INCLUDES) tests/test_twin_bifid.c $(CORE)/utils.c $(GRAPH)/twin_bifid.c $(GRAPH)/bifid.c -o tests/test_twin_bifid
	./tests/test_twin_bifid
	$(CC) $(INCLUDES) tests/test_twin_trifid.c $(CORE)/utils.c $(GRAPH)/twin_trifid.c $(GRAPH)/trifid.c -o tests/test_twin_trifid
	./tests/test_twin_trifid
	$(CC) $(INCLUDES) tests/test_fracmorse.c $(CORE)/utils.c $(GRAPH)/fracmorse.c -o tests/test_fracmorse
	./tests/test_fracmorse
	$(CC) $(INCLUDES) tests/test_period_column.c $(CORE)/utils.c $(TRANS)/period_column.c -o tests/test_period_column
	./tests/test_period_column
	$(CC) $(INCLUDES) tests/test_pollux.c $(CORE)/utils.c $(GRAPH)/pollux.c -o tests/test_pollux
	./tests/test_pollux
	$(CC) $(INCLUDES) tests/test_morbit.c $(CORE)/utils.c $(GRAPH)/morbit.c -o tests/test_morbit
	./tests/test_morbit
	$(CC) $(INCLUDES) tests/test_straddling_checkerboard.c $(CORE)/utils.c $(GRAPH)/straddling_checkerboard.c -o tests/test_straddling_checkerboard
	./tests/test_straddling_checkerboard
	$(CC) $(INCLUDES) tests/test_monome_dinome.c $(CORE)/utils.c $(GRAPH)/monome_dinome.c -o tests/test_monome_dinome
	./tests/test_monome_dinome
	$(CC) $(INCLUDES) tests/test_tridigital.c $(CORE)/utils.c $(GRAPH)/tridigital.c -o tests/test_tridigital
	./tests/test_tridigital
	$(CC) $(INCLUDES) tests/test_checkerboard.c $(CORE)/utils.c $(GRAPH)/checkerboard.c $(GRAPH)/bifid.c -o tests/test_checkerboard
	./tests/test_checkerboard
	$(CC) $(INCLUDES) tests/test_ragbaby.c $(CORE)/utils.c $(SUBST)/ragbaby.c -o tests/test_ragbaby
	./tests/test_ragbaby
	$(CC) $(INCLUDES) tests/test_aristocrat.c $(CORE)/utils.c $(SUBST)/aristocrat.c -o tests/test_aristocrat
	./tests/test_aristocrat
	$(CC) $(INCLUDES) tests/test_sequence_transposition.c $(CORE)/utils.c $(TRANS)/sequence_transposition.c $(POLY)/gromark.c -o tests/test_sequence_transposition
	./tests/test_sequence_transposition
	$(CC) $(INCLUDES) tests/test_grandpre.c $(CORE)/utils.c $(GRAPH)/grandpre.c -o tests/test_grandpre
	./tests/test_grandpre
	$(CC) $(INCLUDES) tests/test_running_key.c $(CORE)/utils.c $(POLY)/running_key.c -o tests/test_running_key
	./tests/test_running_key
	$(CC) $(INCLUDES) tests/test_syllabary.c $(CORE)/utils.c $(GRAPH)/syllabary.c -o tests/test_syllabary
	./tests/test_syllabary
	$(CC) $(INCLUDES) tests/test_keyphrase.c $(CORE)/utils.c $(SUBST)/keyphrase.c -o tests/test_keyphrase
	./tests/test_keyphrase
	$(CC) $(INCLUDES) tests/test_affine.c $(CORE)/utils.c $(SUBST)/affine.c -o tests/test_affine
	./tests/test_affine
	$(CC) $(INCLUDES) tests/test_baconian.c $(CORE)/utils.c $(GRAPH)/baconian.c -o tests/test_baconian
	./tests/test_baconian
	$(CC) $(INCLUDES) tests/test_compressocrat.c $(CORE)/utils.c $(GRAPH)/compressocrat.c -o tests/test_compressocrat
	./tests/test_compressocrat
	$(CC) $(INCLUDES) tests/test_enigma.c $(CORE)/utils.c $(MACHINE)/enigma.c -o tests/test_enigma
	./tests/test_enigma
	$(CC) $(INCLUDES) tests/test_chaocipher.c $(CORE)/utils.c $(MACHINE)/chaocipher.c -o tests/test_chaocipher
	./tests/test_chaocipher
	$(CC) $(INCLUDES) tests/test_double_transposition.c $(TRANS)/double_transposition_solver.c $(TRANS)/transpositions.c $(CORE)/scoring.c $(CORE)/utils.c $(CORE)/dict.c $(CORE)/spaces.c -o tests/test_double_transposition
	./tests/test_double_transposition
	$(CC) $(INCLUDES) tests/test_ngram_bin.c $(CORE)/scoring.c $(CORE)/utils.c $(CORE)/spaces.c -o tests/test_ngram_bin
	./tests/test_ngram_bin

# Slow optimizer regression suite (~30s): planted-cipher recovery through the
# full solve_cipher hill climber at fixed seeds and budgets. Kept separate from
# `make test` so the fast primitive checks stay in the quick edit/build loop.
testopt:
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_solver.c $(SOLVER_SRC) -o tests/test_solver
	./tests/test_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_gronsfeld_solver.c $(SOLVER_SRC) -o tests/test_gronsfeld_solver
	./tests/test_gronsfeld_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_playfair_solver.c $(SOLVER_SRC) -o tests/test_playfair_solver
	./tests/test_playfair_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_bifid_solver.c $(SOLVER_SRC) -o tests/test_bifid_solver
	./tests/test_bifid_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_trifid_solver.c $(SOLVER_SRC) -o tests/test_trifid_solver
	./tests/test_trifid_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_hill_solver.c $(SOLVER_SRC) -o tests/test_hill_solver
	./tests/test_hill_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_phillips_solver.c $(SOLVER_SRC) -o tests/test_phillips_solver
	./tests/test_phillips_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_twosquare_solver.c $(SOLVER_SRC) -o tests/test_twosquare_solver
	./tests/test_twosquare_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_foursquare_solver.c $(SOLVER_SRC) -o tests/test_foursquare_solver
	./tests/test_foursquare_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_trisquare_solver.c $(SOLVER_SRC) -o tests/test_trisquare_solver
	./tests/test_trisquare_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_adfgvx_solver.c $(SOLVER_SRC) -o tests/test_adfgvx_solver
	./tests/test_adfgvx_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_nihilist_sub_solver.c $(SOLVER_SRC) -o tests/test_nihilist_sub_solver
	./tests/test_nihilist_sub_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_gromark_solver.c $(SOLVER_SRC) -o tests/test_gromark_solver
	./tests/test_gromark_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_nicodemus_solver.c $(SOLVER_SRC) -o tests/test_nicodemus_solver
	./tests/test_nicodemus_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_bazeries_solver.c $(SOLVER_SRC) -o tests/test_bazeries_solver
	./tests/test_bazeries_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_portax_solver.c $(SOLVER_SRC) -o tests/test_portax_solver
	./tests/test_portax_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_progkey_solver.c $(SOLVER_SRC) -o tests/test_progkey_solver
	./tests/test_progkey_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_posoffset_solver.c $(SOLVER_SRC) -o tests/test_posoffset_solver
	./tests/test_posoffset_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_rktrans_solver.c $(SOLVER_SRC) -o tests/test_rktrans_solver
	./tests/test_rktrans_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_transkeyless_solver.c $(SOLVER_SRC) -o tests/test_transkeyless_solver
	./tests/test_transkeyless_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_dynsub_solver.c $(SOLVER_SRC) -o tests/test_dynsub_solver
	./tests/test_dynsub_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_stepkey_solver.c $(SOLVER_SRC) -o tests/test_stepkey_solver
	./tests/test_stepkey_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_chaovariant_solver.c $(SOLVER_SRC) -o tests/test_chaovariant_solver
	./tests/test_chaovariant_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_keystream_solver.c $(SOLVER_SRC) -o tests/test_keystream_solver
	./tests/test_keystream_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_deckstream_solver.c $(SOLVER_SRC) -o tests/test_deckstream_solver
	./tests/test_deckstream_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_wheel_solver.c $(SOLVER_SRC) -o tests/test_wheel_solver
	./tests/test_wheel_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_rotormachine_solver.c $(SOLVER_SRC) -o tests/test_rotormachine_solver
	./tests/test_rotormachine_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_k4like_solver.c $(SOLVER_SRC) -o tests/test_k4like_solver
	./tests/test_k4like_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_handcode_solver.c $(SOLVER_SRC) -o tests/test_handcode_solver
	./tests/test_handcode_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_intkey_solver.c $(SOLVER_SRC) -o tests/test_intkey_solver
	./tests/test_intkey_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_condi_solver.c $(SOLVER_SRC) -o tests/test_condi_solver
	./tests/test_condi_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_slidefair_solver.c $(SOLVER_SRC) -o tests/test_slidefair_solver
	./tests/test_slidefair_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_seriated_playfair_solver.c $(SOLVER_SRC) -o tests/test_seriated_playfair_solver
	./tests/test_seriated_playfair_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_digrafid_solver.c $(SOLVER_SRC) -o tests/test_digrafid_solver
	./tests/test_digrafid_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_cm_bifid_solver.c $(SOLVER_SRC) -o tests/test_cm_bifid_solver
	./tests/test_cm_bifid_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_twin_bifid_solver.c $(SOLVER_SRC) -o tests/test_twin_bifid_solver
	./tests/test_twin_bifid_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_twin_trifid_solver.c $(SOLVER_SRC) -o tests/test_twin_trifid_solver
	./tests/test_twin_trifid_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_fracmorse_solver.c $(SOLVER_SRC) -o tests/test_fracmorse_solver
	./tests/test_fracmorse_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_period_column_solver.c $(SOLVER_SRC) -o tests/test_period_column_solver
	./tests/test_period_column_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_period_column_space_solver.c $(SOLVER_SRC) -o tests/test_period_column_space_solver
	./tests/test_period_column_space_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_pair_merge_solver.c $(SOLVER_SRC) -o tests/test_pair_merge_solver
	./tests/test_pair_merge_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_double_transposition_solver.c $(SOLVER_SRC) -o tests/test_double_transposition_solver
	./tests/test_double_transposition_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_pollux_solver.c $(SOLVER_SRC) -o tests/test_pollux_solver
	./tests/test_pollux_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_morbit_solver.c $(SOLVER_SRC) -o tests/test_morbit_solver
	./tests/test_morbit_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_straddling_checkerboard_solver.c $(SOLVER_SRC) -o tests/test_straddling_checkerboard_solver
	./tests/test_straddling_checkerboard_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_monome_dinome_solver.c $(SOLVER_SRC) -o tests/test_monome_dinome_solver
	./tests/test_monome_dinome_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_tridigital_solver.c $(SOLVER_SRC) -o tests/test_tridigital_solver
	./tests/test_tridigital_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_checkerboard_solver.c $(SOLVER_SRC) -o tests/test_checkerboard_solver
	./tests/test_checkerboard_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_ragbaby_solver.c $(SOLVER_SRC) -o tests/test_ragbaby_solver
	./tests/test_ragbaby_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_aristocrat_solver.c $(SOLVER_SRC) -o tests/test_aristocrat_solver
	./tests/test_aristocrat_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_engine_methods.c $(SOLVER_SRC) -o tests/test_engine_methods
	./tests/test_engine_methods
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_sequence_transposition_solver.c $(SOLVER_SRC) -o tests/test_sequence_transposition_solver
	./tests/test_sequence_transposition_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_grandpre_solver.c $(SOLVER_SRC) -o tests/test_grandpre_solver
	./tests/test_grandpre_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_running_key_solver.c $(SOLVER_SRC) -o tests/test_running_key_solver
	./tests/test_running_key_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_syllabary_solver.c $(SOLVER_SRC) -o tests/test_syllabary_solver
	./tests/test_syllabary_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_keyphrase_solver.c $(SOLVER_SRC) -o tests/test_keyphrase_solver
	./tests/test_keyphrase_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_affine_solver.c $(SOLVER_SRC) -o tests/test_affine_solver
	./tests/test_affine_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_baconian_solver.c $(SOLVER_SRC) -o tests/test_baconian_solver
	./tests/test_baconian_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_compressocrat_solver.c $(SOLVER_SRC) -o tests/test_compressocrat_solver
	./tests/test_compressocrat_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_enigma_solver.c $(SOLVER_SRC) -o tests/test_enigma_solver
	./tests/test_enigma_solver
	$(CC) $(INCLUDES) -DCOLOSSUS_NO_MAIN tests/test_chaocipher_solver.c $(SOLVER_SRC) -o tests/test_chaocipher_solver
	./tests/test_chaocipher_solver

# Everything.
testall: test testopt

# Standalone test-data generator for homophonic ciphers (not part of the solver
# build). Emits a comma-separated homophonic ciphertext + its plaintext solution;
# used to mint ciphers/tests/homophonic_test.*.
homophonic_gen:
	$(CC) $(INCLUDES) tools/homophonic_gen.c -o tools/homophonic_gen

# Standalone test-data generator for Playfair ciphers. Reuses the real cipher code
# (playfair.c + utils.c) so the generator and solver can never drift in convention.
playfair_gen:
	$(CC) $(INCLUDES) tools/playfair_gen.c $(GRAPH)/playfair.c $(CORE)/utils.c -o tools/playfair_gen

# Standalone test-data generator for Bifid ciphers. Reuses the real cipher code
# (bifid.c + utils.c) so the generator and solver can never drift in convention.
bifid_gen:
	$(CC) $(INCLUDES) tools/bifid_gen.c $(GRAPH)/bifid.c $(CORE)/utils.c -o tools/bifid_gen

# Standalone test-data generator for Trifid ciphers. Reuses the real cipher code
# (trifid.c + utils.c) so the generator and solver can never drift in convention.
trifid_gen:
	$(CC) $(INCLUDES) tools/trifid_gen.c $(GRAPH)/trifid.c $(CORE)/utils.c -o tools/trifid_gen

# Standalone test-data generator for Hill ciphers. Reuses the real cipher code
# (hill.c + utils.c) so the generator and solver can never drift in convention.
hill_gen:
	$(CC) $(INCLUDES) tools/hill_gen.c $(GRAPH)/hill.c $(CORE)/utils.c -o tools/hill_gen

# Standalone test-data generator for Gronsfeld ciphers. Reuses the real cipher code
# (gronsfeld.c + utils.c) so the generator and solver can never drift in convention.
gronsfeld_gen:
	$(CC) $(INCLUDES) tools/gronsfeld_gen.c $(POLY)/gronsfeld.c $(CORE)/utils.c -o tools/gronsfeld_gen

# Standalone test-data generator for Phillips ciphers. Reuses the real cipher code
# (phillips.c + utils.c) so the generator and solver can never drift in convention.
phillips_gen:
	$(CC) $(INCLUDES) tools/phillips_gen.c $(GRAPH)/phillips.c $(CORE)/utils.c -o tools/phillips_gen

# Standalone test-data generators for Two-Square / Four-Square ciphers. Reuse the real
# cipher code (twosquare.c / foursquare.c + playfair.c keyword build + utils.c) so the
# generators and the solver can never drift in convention.
twosquare_gen:
	$(CC) $(INCLUDES) tools/twosquare_gen.c $(GRAPH)/twosquare.c $(GRAPH)/playfair.c $(CORE)/utils.c -o tools/twosquare_gen

foursquare_gen:
	$(CC) $(INCLUDES) tools/foursquare_gen.c $(GRAPH)/foursquare.c $(GRAPH)/playfair.c $(CORE)/utils.c -o tools/foursquare_gen

trisquare_gen:
	$(CC) $(INCLUDES) tools/trisquare_gen.c $(GRAPH)/trisquare.c $(GRAPH)/bifid.c $(GRAPH)/playfair.c $(CORE)/utils.c -o tools/trisquare_gen

# Standalone test-data generator for ADFGVX / ADFGX ciphers. Reuses the real cipher code
# (adfgvx.c + bifid.c keyed-square build/inverse + transpositions.c columnar + utils.c)
# so the generator and the solver can never drift in convention.
adfgvx_gen:
	$(CC) $(INCLUDES) tools/adfgvx_gen.c $(GRAPH)/adfgvx.c $(GRAPH)/bifid.c $(TRANS)/transpositions.c $(CORE)/utils.c -o tools/adfgvx_gen

# Standalone test-data generator for Nihilist Substitution ciphers. Reuses the real cipher
# code (nihilist_sub.c + bifid.c keyed-square build/inverse + utils.c) so the generator and
# the solver can never drift in convention.
nihilist_sub_gen:
	$(CC) $(INCLUDES) tools/nihilist_sub_gen.c $(GRAPH)/nihilist_sub.c $(GRAPH)/bifid.c $(CORE)/utils.c -o tools/nihilist_sub_gen

# Standalone test-data generator for Gromark / Periodic Gromark ciphers. Reuses the real
# cipher code (gromark.c + utils.c) so the generator and the solver can never drift.
gromark_gen:
	$(CC) $(INCLUDES) tools/gromark_gen.c $(POLY)/gromark.c $(CORE)/utils.c -o tools/gromark_gen

# Standalone test-data generator for Nicodemus ciphers. Reuses the real cipher code
# (nicodemus.c + utils.c) so the generator and the solver can never drift.
nicodemus_gen:
	$(CC) $(INCLUDES) tools/nicodemus_gen.c $(POLY)/nicodemus.c $(CORE)/utils.c -o tools/nicodemus_gen

# Standalone test-data generator for Bazeries ciphers. Reuses the real cipher code
# (bazeries.c + bifid.c keyed-square build/inverse + utils.c) so the generator and the
# solver can never drift in convention.
bazeries_gen:
	$(CC) $(INCLUDES) tools/bazeries_gen.c $(GRAPH)/bazeries.c $(GRAPH)/bifid.c $(CORE)/utils.c -o tools/bazeries_gen

# Standalone test-data generator for Portax ciphers. Reuses the real cipher code
# (portax.c + utils.c) so the generator and the solver can never drift in convention.
portax_gen:
	$(CC) $(INCLUDES) tools/portax_gen.c $(GRAPH)/portax.c $(CORE)/utils.c -o tools/portax_gen

# Standalone test-data generator for Progressive Key ciphers. Reuses the real cipher code
# (progkey.c + utils.c) so the generator and the solver can never drift in convention.
progkey_gen:
	$(CC) $(INCLUDES) tools/progkey_gen.c $(POLY)/progkey.c $(CORE)/utils.c -o tools/progkey_gen

intkey_gen:
	$(CC) $(INCLUDES) tools/intkey_gen.c $(POLY)/intkey.c $(CORE)/utils.c -o tools/intkey_gen

condi_gen:
	$(CC) $(INCLUDES) tools/condi_gen.c $(POLY)/condi.c $(CORE)/utils.c -o tools/condi_gen

# Standalone test-data generator for Slidefair ciphers. Reuses the real cipher code
# (slidefair.c + utils.c) so the generator and the solver can never drift in convention.
slidefair_gen:
	$(CC) $(INCLUDES) tools/slidefair_gen.c $(GRAPH)/slidefair.c $(CORE)/utils.c -o tools/slidefair_gen

# Standalone test-data generator for Seriated Playfair ciphers. Reuses the real cipher
# code (seriated_playfair.c + playfair.c keyword/grid build + utils.c) so the generator
# and the solver can never drift in convention.
seriated_playfair_gen:
	$(CC) $(INCLUDES) tools/seriated_playfair_gen.c $(GRAPH)/seriated_playfair.c $(GRAPH)/playfair.c $(CORE)/utils.c -o tools/seriated_playfair_gen

# Standalone test-data generator for Digrafid ciphers. Reuses the real cipher code
# (digrafid.c + bifid.c build-inverse + utils.c) so the generator and the solver can never
# drift in convention.
digrafid_gen:
	$(CC) $(INCLUDES) tools/digrafid_gen.c $(GRAPH)/digrafid.c $(GRAPH)/bifid.c $(CORE)/utils.c -o tools/digrafid_gen

# Standalone test-data generator for CM Bifid ciphers. Reuses the real cipher code
# (cm_bifid.c + bifid.c build-inverse/keyword + utils.c) so the generator and the solver
# can never drift in convention.
cm_bifid_gen:
	$(CC) $(INCLUDES) tools/cm_bifid_gen.c $(GRAPH)/cm_bifid.c $(GRAPH)/bifid.c $(CORE)/utils.c -o tools/cm_bifid_gen

# Twin Bifid / Twin Trifid generators: emit TWO ciphertexts from ONE key at two periods,
# sharing a common plaintext phrase. Reuse the real cipher code so they can never drift.
twin_bifid_gen:
	$(CC) $(INCLUDES) tools/twin_bifid_gen.c $(GRAPH)/twin_bifid.c $(GRAPH)/bifid.c $(CORE)/utils.c -o tools/twin_bifid_gen

twin_trifid_gen:
	$(CC) $(INCLUDES) tools/twin_trifid_gen.c $(GRAPH)/twin_trifid.c $(GRAPH)/trifid.c $(CORE)/utils.c -o tools/twin_trifid_gen

# Standalone test-data generator for Fractionated Morse ciphers. Reuses the real cipher code
# (fracmorse.c + utils.c) so the generator and the solver can never drift in convention.
fracmorse_gen:
	$(CC) $(INCLUDES) tools/fracmorse_gen.c $(GRAPH)/fracmorse.c $(CORE)/utils.c -o tools/fracmorse_gen

# Pair-merge (two-stream unit) generator (links the real primitive; spaces are grid cells).
pair_merge_gen:
	$(CC) $(INCLUDES) tools/pair_merge_gen.c $(TRANS)/pair_merge.c -o tools/pair_merge_gen

# Period column order generator (links the real primitive; carries spaces as grid cells).
period_column_gen:
	$(CC) $(INCLUDES) tools/period_column_gen.c $(TRANS)/period_column.c -o tools/period_column_gen

# Standalone Pollux generator. Reuses the real primitive (pollux.c + utils.c) so the
# generator and the solver can never drift in convention.
pollux_gen:
	$(CC) $(INCLUDES) tools/pollux_gen.c $(GRAPH)/pollux.c $(CORE)/utils.c -o tools/pollux_gen

# Standalone Morbit generator. Reuses the real primitive (morbit.c + utils.c) so the
# generator and the solver can never drift in convention.
morbit_gen:
	$(CC) $(INCLUDES) tools/morbit_gen.c $(GRAPH)/morbit.c $(CORE)/utils.c -o tools/morbit_gen

# Standalone Straddling Checkerboard generator. Reuses the real primitive
# (straddling_checkerboard.c + utils.c) so the generator and solver never drift.
straddling_checkerboard_gen:
	$(CC) $(INCLUDES) tools/straddling_checkerboard_gen.c $(GRAPH)/straddling_checkerboard.c $(CORE)/utils.c -o tools/straddling_checkerboard_gen

# Standalone Monome-Dinome generator. Reuses the real primitive (monome_dinome.c + utils.c)
# so the generator and the solver can never drift in convention.
monome_dinome_gen:
	$(CC) $(INCLUDES) tools/monome_dinome_gen.c $(GRAPH)/monome_dinome.c $(CORE)/utils.c -o tools/monome_dinome_gen

# Standalone Tridigital generator. Reuses the real primitive (tridigital.c + utils.c)
# so the generator and the solver can never drift in convention.
tridigital_gen:
	$(CC) $(INCLUDES) tools/tridigital_gen.c $(GRAPH)/tridigital.c $(CORE)/utils.c -o tools/tridigital_gen

# Standalone Checkerboard generator. Reuses the real primitive (checkerboard.c + bifid.c keyed-square
# build + utils.c) so the generator and the solver can never drift in convention. The complex
# (two-keyword) case's 2x2 label choice is randomized inside the primitive under a fixed seed.
checkerboard_gen:
	$(CC) $(INCLUDES) tools/checkerboard_gen.c $(GRAPH)/checkerboard.c $(GRAPH)/bifid.c $(CORE)/utils.c -o tools/checkerboard_gen

# Standalone test-data generator for double columnar transposition ciphers. Reuses the
# real columnar primitive (transpositions.c) so the generator and the solver can never
# drift in convention.
double_transposition_gen:
	$(CC) $(INCLUDES) tools/double_transposition_gen.c $(TRANS)/transpositions.c $(CORE)/utils.c -o tools/double_transposition_gen

# Standalone Ragbaby generator. Reuses the real primitive (ragbaby.c + utils.c) so the
# generator and the solver can never drift in convention.
ragbaby_gen:
	$(CC) $(INCLUDES) tools/ragbaby_gen.c $(SUBST)/ragbaby.c $(CORE)/utils.c -o tools/ragbaby_gen

# Standalone Aristocrat / Patristocrat generator. Reuses the real primitive (aristocrat.c + utils.c)
# so the generator and the solver can never drift in convention.
aristocrat_gen:
	$(CC) $(INCLUDES) tools/aristocrat_gen.c $(SUBST)/aristocrat.c $(CORE)/utils.c -o tools/aristocrat_gen

# Standalone Sequence Transposition generator. Reuses the real primitive
# (sequence_transposition.c + gromark.c chain-addition + utils.c) so the generator and the
# solver can never drift in convention.
sequence_transposition_gen:
	$(CC) $(INCLUDES) tools/sequence_transposition_gen.c $(TRANS)/sequence_transposition.c $(POLY)/gromark.c $(CORE)/utils.c -o tools/sequence_transposition_gen

# Standalone Grandpre generator. Reuses the real primitive (grandpre.c + utils.c) so the
# generator and the solver can never drift. Homophone choice is random (isolog); -seed fixes it.
grandpre_gen:
	$(CC) $(INCLUDES) tools/grandpre_gen.c $(GRAPH)/grandpre.c $(CORE)/utils.c -o tools/grandpre_gen

# Standalone Syllabary generator. Reuses the real primitive (syllabary.c + utils.c) so the
# generator and the solver can never drift. The square is a reproducible random scramble (-sqseed).
syllabary_gen:
	$(CC) $(INCLUDES) tools/syllabary_gen.c $(GRAPH)/syllabary.c $(CORE)/utils.c -o tools/syllabary_gen

# Standalone Key Phrase generator. Reuses the real primitive (keyphrase.c + utils.c) so the
# generator and the solver can never drift in convention.
keyphrase_gen:
	$(CC) $(INCLUDES) tools/keyphrase_gen.c $(SUBST)/keyphrase.c $(CORE)/utils.c -o tools/keyphrase_gen

# Standalone Affine generator. Reuses the real primitive (affine.c + utils.c) so the
# generator and the solver can never drift in convention.
affine_gen:
	$(CC) $(INCLUDES) tools/affine_gen.c $(SUBST)/affine.c $(CORE)/utils.c -o tools/affine_gen

# Standalone Running Key generator. Reuses the real primitive (running_key.c + utils.c) so the
# generator and the solver can never drift. Self-keyed (default) or independent (with a keyfile).
running_key_gen:
	$(CC) $(INCLUDES) tools/running_key_gen.c $(POLY)/running_key.c $(CORE)/utils.c -o tools/running_key_gen

# Standalone Baconian generator. Reuses the real primitive (baconian.c + utils.c) so the
# generator and solver can never drift.
baconian_gen:
	$(CC) $(INCLUDES) tools/baconian_gen.c $(GRAPH)/baconian.c $(CORE)/utils.c -o tools/baconian_gen

# Standalone Compressocrat generator. Reuses the real primitive (compressocrat.c + utils.c) so
# the generator and solver can never drift.
compressocrat_gen:
	$(CC) $(INCLUDES) tools/compressocrat_gen.c $(GRAPH)/compressocrat.c $(CORE)/utils.c -o tools/compressocrat_gen

# Standalone Enigma generator. Reuses the real primitive (enigma.c + utils.c).
enigma_gen:
	$(CC) $(INCLUDES) tools/enigma_gen.c $(MACHINE)/enigma.c $(CORE)/utils.c -o tools/enigma_gen

# Standalone Chaocipher generator. Reuses the real primitive (chaocipher.c + utils.c).
chaocipher_gen:
	$(CC) $(INCLUDES) tools/chaocipher_gen.c $(MACHINE)/chaocipher.c $(CORE)/utils.c -o tools/chaocipher_gen

clean:
	rm -f colossus tests/test_handcode tests/test_handcode_solver tests/test_k4like tests/test_k4like_solver tests/test_rotormachine tests/test_rotormachine_solver tests/test_wheel tests/test_wheel_solver tests/test_deckstream tests/test_deckstream_solver tests/test_keystream tests/test_keystream_solver tests/test_chaomachine tests/test_chaovariant_solver tests/test_stepkey tests/test_stepkey_solver tests/test_dynsub tests/test_dynsub_solver tests/test_mtf tests/test_keyless_trans tests/test_transkeyless_solver tests/test_posoffset tests/test_posoffset_solver tests/test_rktrans_solver tests/test_transpositions tests/test_ciphers tests/test_optimal_cycleword tests/test_held_karp tests/test_solver tests/test_playfair tests/test_playfair_solver tests/test_bifid tests/test_bifid_solver tests/test_trifid tests/test_trifid_solver tests/test_hill tests/test_hill_solver tests/test_gronsfeld tests/test_gronsfeld_solver tests/test_phillips tests/test_phillips_solver tests/test_twosquare tests/test_twosquare_solver tests/test_foursquare tests/test_foursquare_solver tests/test_adfgvx tests/test_adfgvx_solver tests/test_nihilist_sub tests/test_nihilist_sub_solver tests/test_gromark tests/test_gromark_solver tests/test_nicodemus tests/test_nicodemus_solver tests/test_bazeries tests/test_bazeries_solver tests/test_portax tests/test_portax_solver tests/test_progkey tests/test_progkey_solver tests/test_slidefair tests/test_slidefair_solver tests/test_seriated_playfair tests/test_seriated_playfair_solver tests/test_digrafid tests/test_digrafid_solver tests/test_cm_bifid tests/test_cm_bifid_solver tests/test_twin_bifid tests/test_twin_bifid_solver tests/test_twin_trifid tests/test_twin_trifid_solver tests/test_trisquare tests/test_trisquare_solver tests/test_intkey tests/test_intkey_solver tests/test_condi tests/test_condi_solver tests/test_fracmorse tests/test_fracmorse_solver tests/test_period_column tests/test_period_column_solver tests/test_period_column_space_solver tests/test_pair_merge tests/test_pair_merge_solver tests/test_double_transposition tests/test_double_transposition_solver tests/test_pollux tests/test_pollux_solver tests/test_morbit tests/test_morbit_solver tests/test_straddling_checkerboard tests/test_straddling_checkerboard_solver tests/test_monome_dinome tests/test_monome_dinome_solver tests/test_tridigital tests/test_tridigital_solver tests/test_checkerboard tests/test_checkerboard_solver tests/test_ragbaby tests/test_ragbaby_solver tests/test_aristocrat tests/test_aristocrat_solver tests/test_engine_methods tests/test_sequence_transposition tests/test_sequence_transposition_solver tests/test_grandpre tests/test_grandpre_solver tests/test_syllabary tests/test_syllabary_solver tests/test_keyphrase tests/test_keyphrase_solver tests/test_affine tests/test_affine_solver tests/test_running_key tests/test_running_key_solver tests/test_baconian tests/test_baconian_solver tests/test_compressocrat tests/test_compressocrat_solver tests/test_enigma tests/test_enigma_solver tests/test_chaocipher tests/test_chaocipher_solver tools/enigma_gen tools/chaocipher_gen tools/running_key_gen tools/baconian_gen tools/compressocrat_gen tools/sequence_transposition_gen tools/grandpre_gen tools/syllabary_gen tools/keyphrase_gen tools/affine_gen tools/ragbaby_gen tools/aristocrat_gen tools/monome_dinome_gen tools/tridigital_gen tools/checkerboard_gen tools/straddling_checkerboard_gen tools/period_column_gen tools/pair_merge_gen tools/double_transposition_gen tools/pollux_gen tools/morbit_gen tools/fracmorse_gen tools/trisquare_gen tools/intkey_gen tools/condi_gen tools/homophonic_gen tools/digrafid_gen tools/cm_bifid_gen tools/twin_bifid_gen tools/twin_trifid_gen tools/seriated_playfair_gen tools/slidefair_gen tools/progkey_gen tools/portax_gen tools/bazeries_gen tools/nihilist_sub_gen tools/playfair_gen tools/bifid_gen tools/trifid_gen tools/hill_gen tools/gronsfeld_gen tools/phillips_gen tools/twosquare_gen tools/foursquare_gen tools/adfgvx_gen tools/gromark_gen tools/nicodemus_gen
