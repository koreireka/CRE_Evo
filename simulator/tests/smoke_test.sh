#!/usr/bin/env bash
# Smoke test of the whole simulator chain (about 10 s):
#   build every model -> start sequences -> parameter table -> runs -> scan file -> table from a scan
# and two checks: a given seed gives identical output twice, and a run with good parameters adapts.
#
# Usage:  tests/smoke_test.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SIM="$HERE/.."
SRC="$SIM/src"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
export PYTHONPATH="$SIM/python"

echo "build"
make -s -C "$SRC" tools
for args in "MODEL=activation LC=6 NT=9" "MODEL=activation LC=6 NT=10 NREP=1" \
            "MODEL=dimer_approx LC=12 NT=9" "MODEL=dimer_full LC=12 NT=9"; do
  make -s -C "$SRC" $args
done
make -s -C "$SRC" MODEL=activation LC=6 NT=9 EXTRA="-DSAVE_FITNESS_ONLY"
make -s -C "$SRC" MODEL=activation LC=6 NT=11 NREP=3 EXTRA="-DSAVE_RHO"
ls "$SRC"/build/creevo_* >/dev/null

echo "same seed -> same output"
"$SRC/build/generate_start_sequences" 6 256 9 "$TMP/start" --count 4
BIN="$SRC/build/creevo_activation_l6_L256_NT9"
#          T alpha Npop delta eps mu par cmax R fitLevel index seed outdir seqdir
for run in a b; do
  "$BIN" 20 1 100 4 3 1.41 1 3.2 2 0.99 0 7 "$TMP/$run" "$TMP/start"
done
for f in fitness/fitness_0.dat expression/expression_0.dat selection/selection_0.dat sequences/sequence_0.dat params.txt; do
  cmp "$TMP/a/$f" "$TMP/b/$f"
done

echo "k repressors: TFs 1..k have a negative regulatory input, the others a positive one"
"$SRC/build/generate_start_sequences" 6 256 11 "$TMP/start11" --count 1
"$SRC/build/creevo_activation_l6_L256_NT11_rep3_SAVE_RHO" 5 1 100 4 3 1.41 1 3.2 2 2 0 7 "$TMP/rep" "$TMP/start11"
grep -q "^NREP.3" "$TMP/rep/params.txt"
python3 - "$TMP/rep/rho/rho_0.dat" <<'PY'
import sys
import numpy as np
r = np.loadtxt(sys.argv[1], ndmin=2)[:, 1:].reshape(-1, 2, 11)      # (events, environment, TF)
assert (r[:, :, 0] >= 0).all() and (r[:, :, 1:4] <= 0).all() and (r[:, :, 4:] >= 0).all() and (r[:, :, 1:4] < 0).any()
PY

echo "parameter table, runs, scan file"
python3 "$SIM/workflows/make_param_table.py" --out "$TMP/table.dat" --eps 3 --l 6 --par 1 --nt 9 --alpha 1 --npop 100 --tsim 20 \
        --mu list:1.2,1.41 --cmax list:2,3.2 --replicates 0:4 >/dev/null
mkdir -p "$TMP/starts" && "$SRC/build/generate_start_sequences" 6 256 9 "$TMP/starts/l6_L256_NT9" --count 4
python3 "$SIM/workflows/run_local.py" --params "$TMP/table.dat" --model activation --delta 4 --start-root "$TMP/starts" \
        --outroot "$TMP/runs" -j 2
"$SIM/workflows/collect_scan.py" --runs "$TMP"/runs/Npop100_eta1_noncog8_alpha1_delta4 --table "$TMP/table.dat" --delta 4 --out "$TMP/scan.dat"

python3 - "$TMP/scan.dat" <<'PY'
import sys
import numpy as np
from creevo.scans import scan_info
info = scan_info(sys.argv[1])
d = np.loadtxt(sys.argv[1], ndmin=2)
assert info["model"] == "activation" and info["noncog"] == 8 and info["ns"] == 4 and info["NT"] == 9, info
assert d.shape[1] == len(info["columns"]) == 12 and len(d) >= 1, d.shape
assert (d[:, 9] > 0).all() and np.isfinite(d[:, 5]).all()
print("scan:", len(d), "grid points,", int(d[:, 9].sum()), "of", 4 * len(d), "replicates adapted; best log10 time %.2f" % d[:, 5].min())
PY

echo "table from a scan"
python3 "$SIM/workflows/make_param_table.py" --from-scan "$TMP/scan.dat" --out "$TMP/table2.dat" --replicates 0:3 > "$TMP/table2.log"
head -1 "$TMP/table2.log"
python3 "$SIM/workflows/make_param_table.py" --from-scan "$TMP/scan.dat" --points best --out "$TMP/table3.dat" --replicates 0:2 >/dev/null
test "$(grep -vc '^#' "$TMP/table3.dat")" = 2
python3 - "$TMP/table.dat" "$TMP/table2.dat" <<'PY'
import sys
from creevo.params import read_row
a, b = read_row(sys.argv[1], 1), read_row(sys.argv[2], 1)
assert all(float(a[k]) == float(b[k]) for k in ("eps", "l", "par", "alpha", "npop", "fitLevel", "nt")), (a, b)
PY
echo "all good"
