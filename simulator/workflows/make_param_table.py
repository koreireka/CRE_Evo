#!/usr/bin/env python3
"""Generate a parameter table (one simulation per line).

(1) A new scan over (cmax, mu). Example (smooth activation, l = 6, 1 activator + 8 noncognate TFs; 30 x 35 grid, 100 replicates):

  workflows/make_param_table.py --out tables/smooth_l6.dat \
      --eps 3 --l 6 --par 1 --nt 9 --alpha 1 --npop 100 --tsim 100 \
      --mu logspace:-0.3:1:30 --cmax logspace:-1.5:1.75:35

Grid specs: logspace:START:STOP:NUM (exponents, like numpy.logspace), linspace:START:STOP:NUM,
list:a,b,c or a single number.  --band b,lower,upper restricts the scan to a band around the
ridge of optimal parameters: b*log10(mu) - lower <= log10(cmax) <= b*log10(mu) + upper.
--replicates START:STOP gives the replicate indices (default 0:100); the start sequence of
replicate j is start_j.dat.

(2) A re-run of a shipped scan: the grid points and the parameters are read from the scan file itself,

  workflows/make_param_table.py --from-scan ../figures/data/smooth_threshold/rate_Npop100_eps3_eta1_noncog8_alpha1_delta4_NS100_l6.dat \
      --out tables/smooth_l6.dat

--points best re-runs only the grid point with the highest adaptation rate; --points 309-311 the grid points with these labels (default: all).
--tsim auto (default in this mode) gives every grid point a maximal time of 4 standard deviations above its mean first-hit time
(at least 100). The command that runs the table is printed.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from creevo.params import COLUMNS, make_rows, num, parse_spec, write_table  # noqa: E402
from creevo.scans import rows_from_scan  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--from-scan", help="shipped (or processed) scan file whose grid points and parameters are used")
    ap.add_argument("--eps", help="mismatch energy")
    ap.add_argument("--l", type=int, help="motif length (dimers: compound site length)")
    ap.add_argument("--par", help="eta (activation models) or ec (dimer models)")
    ap.add_argument("--nt", type=int, help="total number of TFs")
    ap.add_argument("--alpha", default="1")
    ap.add_argument("--npop", default="100")
    ap.add_argument("--tsim", default=None, help="maximal simulated time (1/u), or 'auto' (default for --from-scan, else 100)")
    ap.add_argument("--mu", help="grid spec for the threshold mu")
    ap.add_argument("--cmax", help="grid spec for the maximal concentration")
    ap.add_argument("--replicates", default="0:100")
    ap.add_argument("--points", default="all",
                    help="with --from-scan: which grid points to re-run: 'all' (default), 'best' (highest adaptation rate) or labels like '309-311'")
    ap.add_argument("--band", default=None, help="b,lower,upper (smart scan)")
    ap.add_argument("--fitlevel", default=None, help="override the stopping fitness (default: from alpha)")
    a = ap.parse_args()

    r0, r1 = (int(x) for x in a.replicates.split(":"))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    if a.from_scan:
        tsim = None if a.tsim in (None, "auto") else float(a.tsim)
        rows, info = rows_from_scan(a.from_scan, range(r0, r1), tsim, a.points)
        comments = [f"creevo parameter table of the scan {os.path.basename(a.from_scan)}", "columns: " + " ".join(COLUMNS)]
        write_table(a.out, rows, comments)
        print(f"{a.out}: {len(rows)} simulations = {len(rows) // (r1 - r0)} grid points x {r1 - r0} replicates")
        hom = " --homodimer" if info["homodimer"] else ""
        print(f"run it with:  workflows/run_local.py --params {a.out} --model {info['model']} --delta {info['delta']}"
              f" --nrep {info['nrep']}{hom} --build -j 4")
        return
    missing = [k for k in ("eps", "l", "par", "nt", "mu", "cmax") if getattr(a, k) is None]
    if missing:
        ap.error("without --from-scan the options --" + ", --".join(missing) + " are required")
    rows = make_rows(num(a.eps), a.l, num(a.par), parse_spec(a.cmax), parse_spec(a.mu), num(a.alpha),
                     num(a.npop), num(a.tsim or 100), a.nt, range(r0, r1),
                     tuple(float(x) for x in a.band.split(",")) if a.band else None,
                     None if a.fitlevel is None else float(a.fitlevel))
    write_table(a.out, rows, ["creevo parameter table", "columns: " + " ".join(COLUMNS)])
    print(f"{a.out}: {len(rows)} simulations = {len(rows) // (r1 - r0)} grid points x {r1 - r0} replicates")


if __name__ == "__main__":
    main()
