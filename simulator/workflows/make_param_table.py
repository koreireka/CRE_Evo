#!/usr/bin/env python3
"""Generate a parameter table (one simulation per line) for a scan over (cmax, mu).

Example (smooth activation, l = 6, 1 activator + 8 crosstalking TFs; 30 x 35 grid, 100 replicates):

  workflows/make_param_table.py --out tables/smooth_l6.dat \
      --eps 3 --l 6 --par 1 --nt 9 --alpha 1 --npop 100 --tsim 100 \
      --mu logspace:-0.3:1:30 --cmax logspace:-1.5:1.75:35

Grid specs: logspace:START:STOP:NUM (exponents, like numpy.logspace), linspace:START:STOP:NUM,
list:a,b,c or a single number.  --band b,lower,upper restricts the scan to a band around the
ridge of optimal parameters: b*log10(mu) - lower <= log10(cmax) <= b*log10(mu) + upper.
--replicates START:STOP gives the replicate indices (default 0:100); the start sequence of
replicate j is sequencesStart_j.dat.

Writes OUT and OUT.labels (one line per grid point, without the replicate column), the latter
is what the analysis notebooks use to attach parameters to a label.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from creevo.params import make_rows, num, parse_spec, write_table  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", required=True, help="mismatch energy")
    ap.add_argument("--l", required=True, type=int, help="motif length (dimers: compound site length)")
    ap.add_argument("--par", required=True, help="eta (activation models) or ec (dimer models)")
    ap.add_argument("--nt", required=True, type=int, help="total number of TFs")
    ap.add_argument("--alpha", default="1")
    ap.add_argument("--npop", default="100")
    ap.add_argument("--tsim", default="100", help="maximal simulated time (1/u)")
    ap.add_argument("--mu", required=True, help="grid spec for the threshold mu")
    ap.add_argument("--cmax", required=True, help="grid spec for the maximal concentration")
    ap.add_argument("--replicates", default="0:100")
    ap.add_argument("--band", default=None, help="b,lower,upper (smart scan)")
    ap.add_argument("--fitlevel", default=None, help="override the stopping fitness (default: from alpha)")
    a = ap.parse_args()

    r0, r1 = (int(x) for x in a.replicates.split(":"))
    band = tuple(float(x) for x in a.band.split(",")) if a.band else None
    rows, labels = make_rows(num(a.eps), a.l, num(a.par), parse_spec(a.cmax), parse_spec(a.mu), num(a.alpha),
                             num(a.npop), num(a.tsim), a.nt, range(r0, r1), band,
                             None if a.fitlevel is None else float(a.fitlevel))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    write_table(a.out, rows)
    write_table(a.out + ".labels", labels)
    print(f"{a.out}: {len(rows)} simulations = {len(labels)} grid points x {r1 - r0} replicates")


if __name__ == "__main__":
    main()
