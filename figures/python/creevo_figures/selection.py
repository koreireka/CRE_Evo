"""Selection strength of the fixed mutations along adaptation trajectories (SI Fig. S1).

Definition (as in the paper): at every fixation event of a trajectory,  N*s = N * (F_new - F_old) / F_old,  with the
fitness values F that the simulator writes to `fitness/out_fitness<replicate>.dat` (one line per fixation: time and
fitness; the first line is the initial sequence). Only the part of the trajectory up to the first fitness above the
stopping threshold F_thr(alpha) is used; replicates that never get there are left out.

Per replicate we keep a handful of numbers (`COLUMNS`); the figure notebook only needs those, so they are stored in a
small table instead of the raw trajectories. Two ways to make the table of a scan (a `to_1e-5_*.dat` file of
figures/data/plotting_data):

  python -m creevo_figures.selection from-runs   <scan> --run-dir <folder with eps<e>_l<l>_label<L>/ run folders>
      reads the fitness files of runs that exist already (e.g. the output of the HPC scan);
  python -m creevo_figures.selection regenerate  <scan> [--labels 1 2 3] [--jobs N]
      re-runs the grid points with the C simulator first, checks each against the shipped scan row, and deletes the
      raw output again (a slow grid point takes minutes, the whole scan hours; run it on a cluster). Where the archived
      tables do not reproduce a row bit-for-bit (the alpha = 0.1 and 10 scans), the re-run is accepted if it is
      statistically consistent with the row; `reproduced_exactly` in the output flags which grid points are which.

Both write figures/data/plotting_data/<project>/selection_stats_<alpha>... .npz, which `figures/notebooks/si/figS01_*.ipynb` reads.
By default only grid points where all replicates reach the threshold (success rate 1) are used, as in the paper.
"""
import argparse
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import warnings

from scipy.stats import skew

from .paths import plotting_data
from creevo.params import fit_level

# one row per replicate; NaN everywhere if the replicate did not reach the threshold
COLUMNS = ("time", "n_fix", "n_pos", "n_nonpos", "mean", "std", "skew", "sum_pos", "sum_neg")


def fixation_series(fitness_file, npop, thr):
    """(time, fitness, Ns) of the fixations up to the first fitness > thr, or None if it is never reached.

    `time` is shifted by 1e-5 like in the scan files (the first line of the file is the initial sequence at t=0).
    """
    r = np.loadtxt(fitness_file, dtype=float, ndmin=2)
    idx = np.where(r[:, 1] > thr)[0]
    if idx.size == 0:
        return None
    idx = idx[0]
    fit = r[1:idx + 1, 1]
    sel = npop * (r[1:idx + 1, 1] / r[:idx, 1] - 1)
    return r[1:idx + 1, 0] + 1e-5, fit, sel


def replicate_stats(fitness_file, npop, thr):
    """The `COLUMNS` of one replicate (all NaN if the threshold is never reached)."""
    out = np.full(len(COLUMNS), np.nan)
    s = fixation_series(fitness_file, npop, thr)
    if s is None or len(s[2]) == 0:
        return out
    time, _, sel = s
    with warnings.catch_warnings():       # skew of a constant / single value is NaN, as in the original analysis
        warnings.simplefilter("ignore")
        sk = skew(sel)
    out[:] = [time[-1], sel.size, np.sum(sel > 0), np.sum(sel <= 0), np.mean(sel), np.std(sel),
              sk, np.sum(sel[sel > 0]), np.sum(sel[sel < 0])]
    return out


def label_stats(run_dir, npop, thr, ns=100):
    """(ns, len(COLUMNS)) array for the replicates in `<run_dir>/fitness/out_fitness<s>.dat`."""
    run_dir = Path(run_dir)
    return np.array([replicate_stats(run_dir / "fitness" / f"out_fitness{s}.dat", npop, thr) for s in range(ns)])


def _scan_info(scan):
    from .optimum import parse_scan_name, _resolve_scan
    path = _resolve_scan(scan, None)
    return path, parse_scan_name(path.name)


def output_name(path, info):
    return Path(path).parent / (f"selection_stats_{info['kind']}_eps{info['eps']:g}_l{info['l']}_T{info['T']}_alpha{info['alpha']:g}"
                                f"_Npop{info['npop']}_delta{info['delta']}_{info['partype']}{info['par']}.npz")


def stats_path(scan):
    """Where the statistics of a scan are stored (next to the scan file)."""
    path, info = _scan_info(scan)
    return output_name(path, info)


def _select_labels(data, labels, min_success):
    if labels is not None:
        return [int(x) for x in labels]
    return [int(x) for x in data[data[:, 10] >= min_success, 11]]


def stats_from_runs(scan, run_dir, labels=None, min_success=1.0, ns=None, verbose=True):
    """Statistics of the run folders `<run_dir>/eps<e>_l<l>_label<L>` of a scan; returns a dict ready for np.savez."""
    path, info = _scan_info(scan)
    data = np.loadtxt(path)
    ns = ns or info["ns"]
    thr = fit_level(info["alpha"])
    labels = _select_labels(data, labels, min_success)
    stats = np.full((len(labels), ns, len(COLUMNS)), np.nan)
    for i, lab in enumerate(labels):
        folder = Path(run_dir) / f"eps{info['eps']:g}_l{info['l']}_label{lab}"
        stats[i] = label_stats(folder, info["npop"], thr, ns)
        if verbose:
            print(f"{i + 1}/{len(labels)} label {lab}", end="\r", file=sys.stderr)
    return _pack(path, info, data, labels, stats)


def stats_by_regeneration(scan, labels=None, min_success=1.0, jobs=None, keep_runs=False, verbose=True, cache_dir=None):
    """Like stats_from_runs, but re-runs every grid point with the simulator (and verifies it against the scan row)."""
    from .optimum import reproduce_grid_point
    from .paths import cache_path
    path, info = _scan_info(scan)
    data = np.loadtxt(path)
    thr = fit_level(info["alpha"])
    labels = _select_labels(data, labels, min_success)
    cache = Path(cache_dir) if cache_dir else cache_path("selection", path.stem[-70:])
    stats = np.full((len(labels), info["ns"], len(COLUMNS)), np.nan)
    exact = np.zeros(len(labels), dtype=bool)
    for i, lab in enumerate(labels):
        f = cache / f"label{lab}.npz"
        if f.exists():                      # lets an interrupted regeneration resume
            z = np.load(f)
            stats[i], exact[i] = z["stats"], bool(z["exact"])
            continue
        r = reproduce_grid_point(path, lab, jobs=jobs, verbose=verbose, run_tag="selection", allow_statistical=True)
        stats[i], exact[i] = label_stats(r["run_dir"], info["npop"], thr, info["ns"]), r["exact"]
        np.savez(f, stats=stats[i], exact=exact[i])
        if not keep_runs:
            shutil.rmtree(r["run_dir"].parent, ignore_errors=True)
    return _pack(path, info, data, labels, stats, exact)


def _pack(path, info, data, labels, stats, exact=None):
    rows = np.array([data[data[:, 11] == lab][0] for lab in labels])
    return dict(labels=np.array(labels), stats=stats, columns=np.array(COLUMNS), scan=path.name,
                eps=rows[:, 0], l=rows[:, 1], par=rows[:, 2], cmax=rows[:, 3], mu=rows[:, 4], scan_rate=rows[:, 7],
                scan_success=rows[:, 10], reproduced_exactly=(np.full(len(labels), True) if exact is None else exact),
                alpha=info["alpha"], npop=info["npop"], threshold=fit_level(info["alpha"]))


def load_stats(scan_or_file, project=None):
    """Load a selection-statistics table (`selection_stats_*.npz`) as a dict of arrays."""
    p = Path(scan_or_file)
    if not p.is_file() and project:
        p = Path(plotting_data(project)) / p.name
    z = np.load(p, allow_pickle=False)
    return {k: z[k] for k in z.files}


def per_label(stats, column):
    """Replicate values of one column as an (n_labels, ns) array."""
    cols = [str(c) for c in stats["columns"]]
    return stats["stats"][:, :, cols.index(column)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("from-runs", "regenerate"):
        p = sub.add_parser(name)
        p.add_argument("scan", help="path of a to_1e-5_*.dat scan file")
        p.add_argument("--labels", type=int, nargs="*", help="grid-point labels (default: all with success rate >= --min-success)")
        p.add_argument("--min-success", type=float, default=1.0)
        p.add_argument("-o", "--output", help="output .npz (default: next to the scan file)")
        if name == "from-runs":
            p.add_argument("--run-dir", required=True, help="folder holding eps<e>_l<l>_label<L>/fitness/out_fitness<s>.dat")
        else:
            p.add_argument("--jobs", type=int)
            p.add_argument("--keep-runs", action="store_true")
    a = ap.parse_args()
    path, info = _scan_info(a.scan)
    if a.cmd == "from-runs":
        res = stats_from_runs(a.scan, a.run_dir, a.labels, a.min_success)
    else:
        res = stats_by_regeneration(a.scan, a.labels, a.min_success, a.jobs, a.keep_runs)
    out = Path(a.output) if a.output else output_name(path, info)
    np.savez_compressed(out, **res)
    print(f"\nwrote {out} ({len(res['labels'])} grid points)")


if __name__ == "__main__":
    main()
