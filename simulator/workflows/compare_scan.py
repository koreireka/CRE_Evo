#!/usr/bin/env python3
"""Compare a re-run scan with a shipped one, grid point by grid point (matched on the label column).

    python workflows/compare_scan.py scans/smooth_l6.dat ../figures/data/smooth_threshold/rate_Npop100_eps3_eta1_noncog8_alpha1_delta4_NS100_l6.dat

A re-run is a new sample of the same stochastic process (new start sequences and seeds), so the two scans agree statistically: the
differences of the mean log10 time scatter around zero with the standard error of the two samples. The report lists mean and rms of
the z-scores (expected for two independent estimates of the same quantity: mean about 0, rms about 1) and the number of grid points
with |z| > 3. Columns are read from the headers of the files (``creevo.scans``).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from creevo.scans import read_header  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("new")
    ap.add_argument("ref")
    a = ap.parse_args(argv)
    cols = read_header(a.ref)[1] or read_header(a.new)[1]
    if not cols:
        sys.exit("no '# columns:' header found in either file")
    ilog, istd, iN, ilab = (cols.index(c) for c in ("log10_time_mean", "log10_time_std", "n_reached", "label"))
    new, ref = np.atleast_2d(np.loadtxt(a.new)), np.atleast_2d(np.loadtxt(a.ref))
    rn = {int(r[ilab]): r for r in new}
    rr = {int(r[ilab]): r for r in ref}
    common = sorted(set(rn) & set(rr))
    print(f"{len(new)} grid points in {a.new}, {len(ref)} in {a.ref}, {len(common)} in common")
    if not common:
        return
    d = np.array([rn[k][ilog] - rr[k][ilog] for k in common])
    se = np.array([np.hypot(rn[k][istd] / np.sqrt(max(rn[k][iN], 1)), rr[k][istd] / np.sqrt(max(rr[k][iN], 1))) for k in common])
    z = d / np.where(se > 0, se, np.nan)
    print(f"mean difference of the log10 time: {d.mean():.3g}   max |difference|: {np.abs(d).max():.3g}")
    zz = z[np.isfinite(z)]
    if len(zz):
        print(f"z-scores: mean {zz.mean():.2f}, rms {np.sqrt(np.mean(zz**2)):.2f}, |z| > 3 in {np.sum(np.abs(zz) > 3)} of {len(zz)} grid points")


if __name__ == "__main__":
    main()
