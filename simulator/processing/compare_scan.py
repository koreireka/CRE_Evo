#!/usr/bin/env python3
"""Compare a regenerated scan table with the shipped one, row by row (matched on the label column).

    python processing/compare_scan.py regenerated.dat ../figures/data/plotting_data/<project>/<shipped scan>.dat [--stlc]

Exact reproduction (smooth-threshold, cooperative and repression scans): every row agrees, `max |d logt|` is ~1e-9.
Statistical reproduction (STLC scans, newly drawn start sequences): the differences of the mean log10 time scatter around zero with the
standard error  std/sqrt(N);  the report lists mean and rms of the z-scores (expected: mean ~0, rms ~sqrt(2) for two independent
estimates of the same quantity).  Row format as in `creevo.organize` (`--stlc`: eps l mu logt std rate std N succ label).
"""
import argparse

import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("new")
    ap.add_argument("ref")
    ap.add_argument("--stlc", action="store_true", help="short row format of the STLC scans")
    a = ap.parse_args(argv)
    ilog, istd, iN, ilab = (3, 4, 7, 9) if a.stlc else (5, 6, 9, 11)
    new, ref = np.atleast_2d(np.loadtxt(a.new)), np.atleast_2d(np.loadtxt(a.ref))
    rn = {int(r[ilab]): r for r in new}
    rr = {int(r[ilab]): r for r in ref}
    common = sorted(set(rn) & set(rr))
    print(f"{len(new)} rows in {a.new}, {len(ref)} rows in {a.ref}, {len(common)} labels in common")
    if not common:
        return
    d = np.array([rn[k][ilog] - rr[k][ilog] for k in common])
    se = np.array([np.hypot(rn[k][istd] / np.sqrt(max(rn[k][iN], 1)), rr[k][istd] / np.sqrt(max(rr[k][iN], 1))) for k in common])
    z = d / np.where(se > 0, se, np.nan)
    print(f"max |d logt| = {np.abs(d).max():.3g}   mean d logt = {d.mean():.3g}")
    zz = z[np.isfinite(z)]
    if len(zz):
        print(f"z-scores of d logt: mean {zz.mean():.2f}, rms {np.sqrt(np.mean(zz**2)):.2f}, |z|>3 in {np.sum(np.abs(zz) > 3)} of {len(zz)}")
    print("identical" if np.abs(d).max() < 1e-6 else "differences (fine for STLC re-runs; see ../figures/docs/verification.md)")


if __name__ == "__main__":
    main()
