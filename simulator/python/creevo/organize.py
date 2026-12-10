"""Raw simulation output -> scan file (the processed table that the figure notebooks load, see ``creevo.scans``).

One run folder (``runs/<run>``) holds one sub-folder per grid point, ``eps<EPS>_l<L>_label<LABEL>/``, with the replicates'
``fitness/fitness_<j>.dat`` (columns: time, fitness). For every grid point of the parameter table that produced the runs this module
computes the time of the first fitness above the stopping threshold in every replicate and averages over the replicates that got there:

    eps  l  par  cmax  mu  <log10 t>  std(log10 t)  <log10 rate>  std  N  N/NS  label

with ``t`` the first-hit time plus 1e-5 (so that a hit at t = 0 can be logged), the rate ``-log10 t`` of every replicate
(hence the same std), ``N`` the number of replicates that reached the threshold and ``NS`` the number of replicates started.
Grid points without any replicate that reached the threshold are skipped; ``keep_nan=True`` writes them with NaN means.

Command line::

    python -m creevo.organize --runs runs/<run> --table tables/<table>.dat --delta 4 --out scans/<scan>.dat [--model activation] [--nrep 0]
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np

from .params import COLUMNS, data_lines, fit_level
from .scans import RATE_COLUMNS, write_scan


def grid_points(table):
    """Distinct grid points of a parameter table: list of dicts (eps, l, par, cmax, mu, label, alpha, npop, nt, ns)."""
    pts = {}
    for line in data_lines(table):
        t = dict(zip(COLUMNS, line.split()))
        key = (t["eps"], t["l"], t["label"])
        if key not in pts:
            pts[key] = dict(eps=float(t["eps"]), l=int(t["l"]), par=float(t["par"]), cmax=float(t["cmax"]), mu=float(t["mu"]),
                            label=int(t["label"]), alpha=float(t["alpha"]), npop=int(t["npop"]), nt=int(t["nt"]), ns=0)
        pts[key]["ns"] += 1
    return list(pts.values())


def first_hit_times(folder, ns, thr):
    """First time with fitness > thr in each of the `ns` replicates (NaN where it never got there)."""
    out = np.full(ns, np.nan)
    for j in range(ns):
        f = Path(folder) / "fitness" / f"fitness_{j}.dat"
        if not f.exists():
            continue
        r = np.loadtxt(f)
        r = r[None] if r.ndim == 1 else r
        hit = np.where(r[:, 1] > thr)[0]
        if len(hit):
            out[j] = r[hit[0], 0]
    return out


def scan_rows(runs, table, thr=None, keep_nan=False):
    """Rows of the scan (see the module docstring) from the run folder `runs` and the parameter table that produced it."""
    rows, pts = [], grid_points(table)
    for p in pts:
        folder = Path(runs) / f"eps{p['eps']:g}_l{p['l']}_label{p['label']}"
        if not folder.is_dir():
            continue
        t = first_hit_times(folder, p["ns"], fit_level(p["alpha"]) if thr is None else thr)
        ok = ~np.isnan(t)
        if not ok.any() and not keep_nan:
            continue
        logt = np.log10(t[ok] + 1e-5) if ok.any() else np.array([np.nan])
        m, s = float(np.mean(logt)), float(np.std(logt))
        rows.append([p["eps"], p["l"], p["par"], p["cmax"], p["mu"], m, s, -m, s, ok.sum(), ok.sum() / p["ns"], p["label"]])
    return np.array(rows), pts


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--runs", required=True, help="run folder holding eps<EPS>_l<L>_label<LABEL>/ sub-folders")
    ap.add_argument("--table", required=True, help="the parameter table of the runs")
    ap.add_argument("--delta", required=True, help="activation steepness delta of the runs (goes into the header)")
    ap.add_argument("--model", default="activation", choices=["activation", "dimer_approx", "dimer_full"])
    ap.add_argument("--homodimer", action="store_true")
    ap.add_argument("--nrep", type=int, default=0, help="number of repressors")
    ap.add_argument("--thr", type=float, default=None, help="stopping fitness (default: from alpha)")
    ap.add_argument("--keep-nan", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    rows, pts = scan_rows(a.runs, a.table, a.thr, a.keep_nan)
    if not len(rows):
        sys.exit("no finished grid point found in " + a.runs)
    p0 = pts[0]
    values = lambda key: ", ".join(f"{x:g}" for x in sorted({p[key] for p in pts}))
    params = dict(model=a.model, homodimer="yes" if a.homodimer else "no", Npop=p0["npop"], eps=values("eps"),
                  **{"ec" if a.model != "activation" else "eta": f"{p0['par']:g}"}, n_noncognate=p0["nt"] - 1 - a.nrep,
                  n_repressors=a.nrep, alpha=f"{p0['alpha']:g}", delta=a.delta, NS=p0["ns"], l=values("l"), L=256)
    write_scan(a.out, rows, params, RATE_COLUMNS)
    print(f"{len(rows)} grid points -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
