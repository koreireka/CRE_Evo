"""Binding-site statistics at the optimum of a scan, regenerated from the simulator.

The figure notebooks need to know what the evolved CREs at the optimal (mu, cmax) of a scan look like. Storing the sequences of all
replicates would take hundreds of GB; they are cheap to regenerate instead: one grid point is 100 replicates of ~0.1 s each.
`optimum_mismatches` does that

  1. takes the optimum row (highest adaptation rate) of a shipped scan file (figures/data/<project>/rate_*.dat); the model and the
     parameters (alpha, N, delta, number of TFs, ...) are read from the file's header,
  2. runs the 100 replicates of that grid point with the C simulator (builds it if needed), from freshly drawn start sequences,
  3. checks that mean and std of log10(time to the fitness threshold) agree with the shipped row (mean within 4 standard errors,
     std within 40 %) -- the runs are new samples of the same process, not the authors' replicates,
  4. counts the mismatches of every TF motif against the CRE at the first time the fitness threshold is reached
     (the sequence "at the optimum" of the paper) and caches the result in figures/cache/bs/<project>__<scan>.npz.

Command line:  python -m creevo_figures.optimum <scan file or its name> [--project P] [--jobs N]
"""
import argparse
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

from creevo import runner
from creevo.params import fit_level, write_table
from creevo.scans import auto_tsim, scan_info
from .bs import count_mismatches, count_mismatches_dimer
from .paths import BUILD_DIR, SRC_DIR, cache_path, data_dir

# columns of a rate scan
EPS, L_, PAR, CMAX, MU, LOGT, LOGT_STD, _RATE, _RATE_STD, N, _SUCC, LABEL = range(12)


@dataclass
class OptimumResult:
    """Everything the notebooks need about the optimum of one scan."""
    mismatches: np.ndarray     # (replicates, 1+T, windows) or (replicates, 1+T, windows, 2) for dimers
    label: int                 # grid-point label in the scan file
    cmax: float
    mu: float
    eps: float
    l: int
    par: float                 # eta (monomer/synergy) or Ec (dimers)
    log_times: np.ndarray      # log10(time + 1e-5) of the replicates that reached the threshold
    model: str = ""
    info: dict = field(default_factory=dict)
    fitness: Optional[np.ndarray] = None   # fitness of every replicate at the first time it reached the threshold


def _resolve_scan(scan, project=None):
    p = Path(scan)
    if p.is_file():
        return p
    if project is None:
        raise FileNotFoundError(f"{scan} not found; pass the full path or the file name together with project=")
    q = Path(data_dir(project)) / p.name
    if not q.is_file():
        raise FileNotFoundError(q)
    return q


def _ensure_start_sequences(lc, lx, nt, homodimer):
    exe = BUILD_DIR / "generate_start_sequences"
    if not exe.exists():
        subprocess.run(["make", "-C", str(SRC_DIR), "tools"], check=True, stdout=sys.stderr)
    d = Path(runner.start_dir(lc, lx, nt, homodimer, root=str(cache_path("start_sequences"))))
    if not (d / "start_0.dat").exists():
        subprocess.run([str(exe), str(lc), str(lx), str(nt), str(d)] + (["--homodimer"] if homodimer else []),
                       check=True, stdout=subprocess.DEVNULL)
    return d


def _run_one(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _log_times(run_dir, ns, thr):
    """log10(time of the first fitness > thr + 1e-5) per replicate that got there, and (replicate, index in the fitness file)."""
    times, first = [], []
    for s in range(ns):
        r = np.loadtxt(run_dir / "fitness" / f"fitness_{s}.dat")
        if r.ndim == 1:
            r = r[None]
        g = np.where(r[:, 1] > thr)[0]
        if len(g):
            times.append(r[g[0], 0])
            first.append((s, int(g[0])))
    return np.log10(np.array(times) + 1e-5), first


def _mismatches_at_first_hit(run_dir, first, dimer):
    count = count_mismatches_dimer if dimer else count_mismatches
    out = []
    for s, ii in first:
        with open(run_dir / "sequences" / f"sequence_{s}.dat") as f:
            line = f.readlines()[ii]
        tok = line.split()
        out.append(np.array([count(tok[i], tok[-1]) for i in range(len(tok) - 1)], dtype=np.int8))
    return np.array(out)


def _fitness_at_first_hit(run_dir, first):
    out = []
    for s, ii in first:
        with open(run_dir / "fitness" / f"fitness_{s}.dat") as f:
            out.append(float(f.readlines()[ii].split()[1]))
    return np.array(out)


def consistent(logt, row, n_sigma=4.0, std_tol=0.4):
    """Is a new sample of first-hit log10 times consistent with the shipped row (mean within `n_sigma` standard errors of the difference,
    std within `std_tol`)?"""
    if len(logt) < 2:
        return False
    se = np.sqrt(2.0) * row[LOGT_STD] / np.sqrt(len(logt))
    return bool(abs(logt.mean() - row[LOGT]) < n_sigma * se and abs(logt.std() - row[LOGT_STD]) < std_tol * row[LOGT_STD])


def reproduce_grid_point(scan, label=None, project=None, jobs=None, verbose=True, run_tag="optimum", fitlevel=None, tsim=None,
                         extra_flags="", nreps=None):
    """Re-run the replicates of one grid point of a scan from new start sequences and check them against the shipped scan row.

    label=None takes the optimum (highest adaptation rate) of the scan. The parameters come from the scan header; the cmax, mu, eps, l, par of
    the grid point from its row. The maximal simulated time is `tsim` (default: 4 standard deviations above the shipped mean first-hit time,
    at least 100). `fitlevel` replaces the stopping fitness of the runs (fitlevel > 1 runs every replicate until tsim; the first-hit times
    that are checked against the shipped row do not change), `extra_flags` are added to the compile flags (e.g. "-DSAVE_FITNESS_ONLY"),
    `nreps` simulates only the first nreps replicates (cheaper, then no check).

    Returns dict(run_dir, log_times, first, row, info, project, path); `first` lists (replicate, line index of the first fitness > threshold),
    `run_dir` holds the raw output. Raises RuntimeError when the new sample is not consistent with the shipped row."""
    path = _resolve_scan(scan, project)
    project = project or path.parent.name
    info = scan_info(path)
    data = np.loadtxt(path, ndmin=2)
    row = data[int(np.nanargmax(data[:, 7]))] if label is None else data[data[:, LABEL] == label][0]
    lab = int(row[LABEL])
    ns = nreps or info["ns"]
    thr = fit_level(info["alpha"])
    T = auto_tsim(row[LOGT], row[LOGT_STD]) if tsim is None else tsim
    seqdir = _ensure_start_sequences(info["l"], info["L"], info["NT"], info["homodimer"])

    table = cache_path("tables") / f"{path.parent.name}__{path.stem}.label{lab}{f'.fl{fitlevel:g}' if fitlevel is not None else ''}.dat"
    write_table(table, [[row[EPS], int(row[L_]), row[PAR], row[CMAX], row[MU], j, lab, info["alpha"], info["npop"], T,
                         thr if fitlevel is None else fitlevel, info["NT"]] for j in range(info["ns"])],
                [f"re-run of grid point {lab} of {path.name}"])
    tag = f"{run_tag}_{path.stem[-60:]}" + (f"_{extra_flags.replace('-D', '').strip().replace(' ', '_')}" if extra_flags.strip() else "") \
        + (f"_first{nreps}reps" if nreps else "")
    if verbose:
        print(f"[{run_tag}] {path.name[-70:]}: label {lab}, {ns} runs", file=sys.stderr)
    cmds, run_dir = [], None
    for j in range(ns):
        cmd, run_dir = runner.task_command(str(table), j + 1, info["model"], info["delta"], R=2, lx=info["L"], nrep=info["nrep"],
                                           extra=extra_flags.strip(), seqdir=str(seqdir), outroot=str(cache_path("runs")), run_name=tag,
                                           homodimer=info["homodimer"], seed_offset=1000 * lab, auto_build=True)
        cmds.append(cmd)
    with ProcessPoolExecutor(jobs) as ex:
        list(ex.map(_run_one, cmds))
    run_dir = Path(run_dir)
    logt, first = _log_times(run_dir, ns, thr)
    if not nreps and not consistent(logt, row):
        shutil.rmtree(run_dir.parent, ignore_errors=True)
        raise RuntimeError(f"re-run of grid point {lab} of {path.name} is not consistent with the shipped row: log10 time "
                           f"{logt.mean():.4f} (shipped {row[LOGT]:.4f}), std {logt.std():.4f} (shipped {row[LOGT_STD]:.4f}), "
                           f"n = {len(logt)} (shipped {int(row[N])})")
    return dict(run_dir=run_dir, log_times=logt, first=first, row=row, info=info, project=project, path=path)


def optimum_mismatches(scan, project=None, jobs=None, refresh=False, verbose=True, need_fitness=False):
    """Mismatch statistics of the CREs at the optimum of a scan; see the module docstring.

    scan: path of a rate_*.dat file, or its file name together with `project`.
    Returns an OptimumResult. The result is cached in figures/cache/bs/; `refresh=True` recomputes it.
    `need_fitness=True` also returns `result.fitness` (fitness at the first hit); a cache written without it is recomputed.
    """
    path = _resolve_scan(scan, project)
    cache = _cache_name(path)
    info = scan_info(path)
    if cache.exists() and not refresh and need_fitness and "fitness" not in np.load(cache).files:
        refresh = True
    if cache.exists() and not refresh:
        z = np.load(cache)
        return OptimumResult(mismatches=z["mismatches"].astype(int), label=int(z["label"]), cmax=float(z["cmax"]), mu=float(z["mu"]),
                             eps=info["eps"], l=info["l"], par=info["par"], log_times=z["log_times"], model=str(z["model"]), info=info,
                             fitness=z["fitness"] if "fitness" in z.files else None)
    r = reproduce_grid_point(path, None, project, jobs, verbose)
    row = r["row"]
    mm = _mismatches_at_first_hit(r["run_dir"], r["first"], info["model"].startswith("dimer"))
    fit = _fitness_at_first_hit(r["run_dir"], r["first"])
    shutil.rmtree(r["run_dir"].parent, ignore_errors=True)
    np.savez_compressed(cache, mismatches=mm, label=int(row[LABEL]), cmax=row[CMAX], mu=row[MU], fitness=fit, log_times=r["log_times"],
                        model=info["model"])
    return OptimumResult(mismatches=mm.astype(int), label=int(row[LABEL]), cmax=float(row[CMAX]), mu=float(row[MU]), eps=info["eps"],
                         l=info["l"], par=info["par"], log_times=r["log_times"], model=info["model"], info=info, fitness=fit)


def grid_mismatches(scan, label, project=None, jobs=None, verbose=False, refresh=False, nreps=None):
    """Mismatch statistics of the evolved CREs at one grid point (`label`) of a scan, not only at its optimum.

    Returns an int array (replicates that reached the fitness threshold, 1 + n TFs, windows) and caches it in figures/cache/bs/.
    `nreps`: simulate only the first `nreps` of the grid point's replicates (e.g. 20 instead of 100): 5 times cheaper, the statistics
    are those of a smaller sample."""
    path = _resolve_scan(scan, project)
    cache = _cache_name(path).with_name("grid__" + _cache_name(path).stem + f"__label{int(label)}" + (f"__first{nreps}" if nreps else "") + ".npz")
    if cache.exists() and not refresh:
        return np.load(cache)["mismatches"].astype(int)
    r = reproduce_grid_point(path, label, project, jobs, verbose, run_tag="grid", nreps=nreps)
    mm = _mismatches_at_first_hit(r["run_dir"], r["first"], r["info"]["model"].startswith("dimer"))
    shutil.rmtree(Path(r["run_dir"]).parent, ignore_errors=True)
    np.savez_compressed(cache, mismatches=mm)
    return mm.astype(int)


def stationary_fitness(scan, project=None, jobs=None, refresh=False, verbose=True, thr=None, tsim=100.0):
    """Fitness values of the evolved CREs in the *stationary* part of the optimum's trajectories (the sample behind D_fit).

    The replicates of the optimum are run past the first hit until `tsim` (1/u). For every replicate the fitness after each fixed
    mutation from the first time F >= thr (0.99 for alpha = 1) on is collected, as in the paper (Supplement, "Fitness-level
    information"). Time spent at a fitness value is returned too, so that the time-weighted distribution can be formed.

    Returns a dict(fitness, dwell, replicate, thr, label, cmax, mu): flat arrays over all samples.
    Cached in figures/cache/bs/. The runs write only fitness trajectories (SAVE_FITNESS_ONLY), about 100 MB, removed afterwards."""
    path = _resolve_scan(scan, project)
    info = scan_info(path)
    thr = fit_level(info["alpha"]) if thr is None else thr
    cache = _cache_name(path)
    cache = cache.with_name("stationary__" + cache.name)
    if cache.exists() and not refresh:
        z = np.load(cache)
        return {k: z[k] for k in z.files}
    r = reproduce_grid_point(path, None, project, jobs, verbose, run_tag="stationary", fitlevel=2.0, tsim=tsim,
                             extra_flags="-DSAVE_FITNESS_ONLY")
    run_dir, ns = Path(r["run_dir"]), info["ns"]
    fit, dwell, rep = [], [], []
    for s_ in range(ns):
        d = np.loadtxt(run_dir / "fitness" / f"fitness_{s_}.dat")
        if d.ndim == 1:
            d = d[None]
        hit = np.where(d[:, 1] >= thr)[0]
        if not len(hit):
            continue
        t, f = d[hit[0]:, 0], d[hit[0]:, 1]
        fit.append(f)
        dwell.append(np.diff(np.append(t, max(tsim, t[-1]))))
        rep.append(np.full(len(f), s_))
    out = dict(fitness=np.concatenate(fit), dwell=np.concatenate(dwell), replicate=np.concatenate(rep), thr=thr,
               label=int(r["row"][LABEL]), cmax=float(r["row"][CMAX]), mu=float(r["row"][MU]))
    np.savez_compressed(cache, **out)
    shutil.rmtree(run_dir.parent, ignore_errors=True)
    return out


def _cache_name(path):
    return cache_path("bs") / (path.parent.name + "__" + path.stem + ".npz")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("scan")
    ap.add_argument("--project")
    ap.add_argument("--jobs", type=int)
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args()
    r = optimum_mismatches(a.scan, a.project, a.jobs, a.refresh)
    print(f"label {r.label}  cmax {r.cmax:.6g}  mu {r.mu:.6g}  mismatches {r.mismatches.shape}")


if __name__ == "__main__":
    main()
