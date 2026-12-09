#!/usr/bin/env python3
"""Information content D* of the STLC limit for a grid of (n, l, eps) from random CREs.

For every combination the minimum over the expression threshold of  -log2 P[rho_ON > t and rho_OFF <= t]  is estimated from
`--nsamples` random CREs (C sampler `simulator/src/tools/neutral_sampler.c`, built on demand by `make -C simulator/src tools`), together with the threshold at
which it is reached. This is the quantity behind the prediction of the adaptation rate in Fig. 3 and Figs. S3, S13.

    python tools/information_tables.py --n 1 2 3 --l 6 8 10 --eps 2 3 --nsamples 10000000 --out cache/information_STLC.dat
    python tools/information_tables.py --n 2 3 --l 8 --eps 3 --nrep 1 --out cache/information_STLC_repressor.dat   # one repressor

(run from `figures/`)

Output columns: n  l  eps  nrep  D*(bits)  optimal threshold  nsamples.   Time: about a minute per 1e7 samples on two cores.
"""
import argparse
import itertools
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "python"))                      # figures/python (creevo_figures)
sys.path.insert(0, str(HERE.parent.parent / "simulator" / "python"))  # simulator/python (creevo); not needed after pip install
from creevo_figures import stlc  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--n", type=int, nargs="+", required=True, help="numbers of noncognate TFs")
    ap.add_argument("--l", type=int, nargs="+", required=True, help="motif lengths")
    ap.add_argument("--eps", type=float, nargs="+", required=True, help="mismatch energies")
    ap.add_argument("--nrep", type=int, default=0, help="number of repressors (0 or 1)")
    ap.add_argument("--cmax", type=float, default=0.1)
    ap.add_argument("--nsamples", type=float, default=1e7)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)

    rows = []
    for n, l, eps in itertools.product(a.n, a.l, a.eps):
        r = stlc.info_curve(n, l, eps, cmax=a.cmax, nsamples=int(a.nsamples), jobs=a.jobs, seed=a.seed, nrepress=a.nrep)
        rows.append((n, l, eps, a.nrep, float(r["Dstar"]), float(r["optThr"]), int(a.nsamples)))
        print(f"n={n} l={l} eps={eps:g}  D* = {r['Dstar']:.3f} bits at threshold {r['optThr']:.4g}", file=sys.stderr)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w") as f:
        f.write("# n l eps nrep Dstar_bits optThr nsamples\n")
        for n, l, eps, nrep, d, t, ns in rows:
            f.write(f"{n} {l} {eps:g} {nrep} {d:.6g} {t:.6g} {ns}\n")


if __name__ == "__main__":
    main()
