"""Raw simulation output -> processed scan table (the ``to_1e-5_*.dat`` files that the figure notebooks load).

One run folder (``data_out/<run>``) holds one sub-folder per grid point, ``eps<EPS>_l<L>_label<LABEL>/``, with the
replicates' ``fitness/out_fitness<j>.dat`` (columns: time, fitness). For every grid point of a *label table* (one line per
grid point: ``eps l par cmax mu label ...``) this module computes the time of the first fitness above the stopping threshold
in every replicate and averages over the replicates that got there:

    eps  l  par  cmax  mu  <log10 t>  std(log10 t)  <log10 rate>  std  N  N/NS  label

with ``t`` the first-hit time plus 1e-5 (so that a hit at t = 0 can be logged), the rate ``-log10 t`` of every replicate
(hence the same std), ``N`` the number of replicates that reached the threshold and ``NS`` the number of replicates started.
Grid points without any replicate that reached the threshold are skipped (the ``noNaNs`` files); ``keep_nan=True`` writes them
with NaN means.

The STLC scans of the paper use a shorter row without ``cmax`` and ``par`` (``stlc_format=True``):
``eps  l  mu  <log10 t>  std  <log10 rate>  std  N  N/NS  label``.

Command line::

    python -m creevo.organize --runs data_out/<run> --table <label table> --alpha 1 --out scan.dat [--ns 100] [--stlc]
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np

from .params import fit_level


def read_label_table(path):
    """Rows (eps, l, par, cmax, mu, label) of a label table (further columns are ignored)."""
    rows = []
    with open(path) as f:
        for line in f:
            t = line.split()
            if len(t) >= 6:
                rows.append((float(t[0]), int(t[1]), float(t[2]), float(t[3]), float(t[4]), int(t[5])))
    return rows


def first_hit_times(folder, ns, thr):
    """First time with fitness > thr in each of the `ns` replicates (NaN where it never got there)."""
    out = np.full(ns, np.nan)
    for j in range(ns):
        f = Path(folder) / "fitness" / f"out_fitness{j}.dat"
        if not f.exists():
            continue
        r = np.loadtxt(f)
        r = r[None] if r.ndim == 1 else r
        hit = np.where(r[:, 1] > thr)[0]
        if len(hit):
            out[j] = r[hit[0], 0]
    return out


def scan_rows(runs, label_table, alpha=1.0, ns=100, thr=None, keep_nan=False, stlc_format=False):
    """Processed scan table from the run folder `runs` (see the module docstring). Returns a float array."""
    thr = fit_level(alpha) if thr is None else thr
    rows = []
    for eps, l, par, cmax, mu, label in read_label_table(label_table):
        folder = Path(runs) / f"eps{eps:g}_l{l}_label{label}"
        if not folder.is_dir():
            continue
        t = first_hit_times(folder, ns, thr)
        ok = ~np.isnan(t)
        if not ok.any() and not keep_nan:
            continue
        logt = np.log10(t[ok] + 1e-5) if ok.any() else np.array([np.nan])
        m, s = float(np.mean(logt)), float(np.std(logt))
        frac = ok.sum() / ns
        if stlc_format:
            rows.append([eps, l, mu, m, s, -m, s, ok.sum(), frac, label])
        else:
            rows.append([eps, l, par, cmax, mu, m, s, -m, s, ok.sum(), frac, label])
    return np.array(rows)


def write_scan(path, rows):
    fmt = "%.10g"
    np.savetxt(path, rows, fmt=fmt)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--runs", required=True, help="run folder holding eps<EPS>_l<L>_label<LABEL>/ sub-folders")
    ap.add_argument("--table", required=True, help="label table (eps l par cmax mu label ...)")
    ap.add_argument("--alpha", type=float, default=1.0, help="selection strength (sets the stopping fitness)")
    ap.add_argument("--thr", type=float, default=None, help="stopping fitness (default: from alpha)")
    ap.add_argument("--ns", type=int, default=100, help="replicates per grid point")
    ap.add_argument("--stlc", action="store_true", help="row format of the STLC scans (no cmax, par columns)")
    ap.add_argument("--keep-nan", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    rows = scan_rows(a.runs, a.table, a.alpha, a.ns, a.thr, a.keep_nan, a.stlc)
    write_scan(a.out, rows)
    print(f"{len(rows)} grid points -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
