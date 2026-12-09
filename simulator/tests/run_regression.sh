#!/usr/bin/env bash
# Regression test for the C simulator.
#
# Builds small configurations of every model, generates start sequences, runs
# short fixed-seed simulations and compares the checksums of all output files
# with tests/golden.md5.
#
# The golden checksums were produced on Linux/glibc and were verified to be
# byte-identical to the outputs of the original (pre-consolidation) programs
# (see docs/verification.md). They depend on glibc's rand()/drand48() and on
# libm's exp()/pow(); on other platforms the simulation is still correct but
# the trajectories (and thus the checksums) can differ.
#
# Usage:  tests/run_regression.sh            # check against golden.md5
#         tests/run_regression.sh --update   # rewrite golden.md5
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$HERE/../src"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

make -s -C "$SRC" tools >/dev/null

# name | make-args | LC NT | par (eta or ec) | generator flag
CASES=(
  "activation_smooth|MODEL=activation|6 4|1|"
  "activation_synergy|MODEL=activation|6 4|3|"
  "activation_repressor|MODEL=activation NREP=1|6 4|1|"
  "dimer_approx|MODEL=dimer_approx|12 4|-4|--homodimer"
  "dimer_full|MODEL=dimer_full|12 4|-4|--homodimer"
)

: > "$TMP/checksums.txt"
for c in "${CASES[@]}"; do
  IFS='|' read -r name margs dims par genflag <<<"$c"
  read -r LC NT <<<"$dims"

  make -s -B -C "$SRC" $margs LC="$LC" NT="$NT" >/dev/null
  bin="$(ls -t "$SRC"/build/grn_* | head -1)"

  seqdir="$TMP/$name/seq"
  "$SRC/build/generate_start_sequences" "$LC" 256 "$NT" "$seqdir" --count 3 $genflag >/dev/null

  for rep in 0 1; do
    out="$TMP/$name/out$rep"
    # T alpha Npop delta eps mu PAR cmax R fitLevel index seed outdir seqdir
    "$bin" 1 1 100 4 3 1.4 "$par" 0.1 2 0.99 "$rep" $((rep + 7)) "$out" "$seqdir"
    (cd "$out" && find . -type f | sort | xargs md5sum | sed "s|  \./|  $name/rep$rep/|") >> "$TMP/checksums.txt"
  done
done

if [[ "${1:-}" == "--update" ]]; then
  cp "$TMP/checksums.txt" "$HERE/golden.md5"
  echo "golden.md5 updated ($(wc -l < "$HERE/golden.md5") files)"
  exit 0
fi

if diff -u "$HERE/golden.md5" "$TMP/checksums.txt"; then
  echo "OK: all $(wc -l < "$HERE/golden.md5") output files match the golden checksums"
else
  echo "FAILED: outputs differ from tests/golden.md5 (different libc/libm? see header of this script)" >&2
  exit 1
fi
