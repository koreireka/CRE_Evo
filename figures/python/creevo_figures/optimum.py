"""Binding-site statistics at the optimum of a scan, regenerated from the simulator.

The figure notebooks need to know what the evolved CREs at the optimal (mu, cmax) of a scan look like. Those
sequences used to be read from the raw run folders (hundreds of GB for the whole project). They are cheap to
regenerate instead: one grid point is 100 replicates of ~0.1 s each. `optimum_mismatches` does that

  1. finds the optimum row of a shipped scan file (figures/data/plotting_data/<project>/to_1e-5_*.dat),
  2. finds the label table (simulator/data/input_tables) it came from and the lines (= random seeds) of that grid point,
  3. runs those lines with the C simulator (builds it if needed),
  4. checks that the mean/std of log10(time to fitness threshold) reproduce the shipped row,
  5. counts the mismatches of every TF motif against the CRE at the first time the fitness threshold is reached
     (the sequence "at the optimum" of the paper) and caches the result in figures/cache/bs/<scan>.npz.

Command line:  python -m creevo_figures.optimum <scan file or its name> [--project P] [--jobs N]
"""
import argparse
import re
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from typing import Optional
from pathlib import Path

import numpy as np

from creevo import runner
from .bs import count_mismatches, count_mismatches_dimer
from creevo.params import fit_level, fmt
from .paths import BUILD_DIR, SRC_DIR, cache_path, plotting_data
from creevo.tables import big_table_rows, load_recipes, read_label_table

_NAME = re.compile(r"(?P<kind>coop|repr|homoDimer|dimer)_data(?:_(?P<variant>approx|full|aroundOptima))?_eps_l_(?:eta|ec)_.*?"
                   r"(?:_Npop(?P<npop>\d+))?_2env_L(?P<L>\d+)_eps(?P<eps>[\d.]+)_(?P<partype>eta|ec)(?P<par>-?\d+)"
                   r"(?:_act1(?:_repr(?P<nrep>\d+))?)?_xtalkingTFs(?P<T>\d+)_alpha(?P<alpha>[\d.]+)_delta(?P<delta>[\de.]+)_NS(?P<ns>\d+)_l(?P<l>\d+)")

# columns of a to_1e-5_*.dat scan row
EPS, L_, PAR, CMAX, MU, LOGT, LOGT_STD, _RATE, _RATE_STD, N, _SUCC, LABEL = range(12)


@dataclass
class OptimumResult:
    """Everything the notebooks need about the optimum of one scan."""
    mismatches: np.ndarray     # (replicates, 1+T, windows) or (replicates, 1+T, windows, 2) for dimers
    label: int                 # grid-point label in the label table
    cmax: float
    mu: float
    eps: float
    l: int
    par: float                 # eta (monomer/synergy) or Ec (dimers)
    log_times: np.ndarray      # log10(time + 1e-5) of the replicates that reached the threshold
    model: str = ""
    info: dict = field(default_factory=dict)
    exact: bool = True         # False: statistically consistent re-run of the optimum, not the author's exact replicates
    fitness: Optional[np.ndarray] = None   # fitness of every replicate at the first time it reached the threshold


def parse_scan_name(name):
    m = _NAME.search(Path(name).name)
    if not m:
        raise ValueError(f"cannot read run parameters from the file name {name!r}")
    d = m.groupdict()
    kind, variant = d["kind"], d["variant"]
    if kind in ("coop", "repr"):          # repr: activator + `nrep` repressors (TFs 1..nrep) + T noncognate TFs
        model = "activation"
    else:  # (hetero|homo)dimer: *_approx -> approximate partition function, otherwise the full one
        model = "dimer_approx" if variant == "approx" else "dimer_full"
    return dict(kind=kind, model=model, homodimer=(kind == "homoDimer"), npop=int(d["npop"] or 100), L=int(d["L"]),
                eps=float(d["eps"]), partype=d["partype"], par=int(d["par"]), T=int(d["T"]), alpha=float(d["alpha"]),
                delta=d["delta"], ns=int(d["ns"]), l=int(d["l"]), nrep=int(d["nrep"] or 0),
                NT=int(d["T"]) + 1 + int(d["nrep"] or 0))


def _resolve_scan(scan, project=None):
    p = Path(scan)
    if p.is_file():
        return p
    if project is None:
        raise FileNotFoundError(f"{scan} not found; pass the full path or the file name together with project=")
    q = Path(plotting_data(project)) / p.name
    if not q.is_file():
        raise FileNotFoundError(q)
    return q


def _same(a, b, tol=1e-9):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(a)), abs(float(b)))


def _candidate_tables(info, row, project):
    """Label tables with a grid point that matches the scan row (eps, l, par, cmax, mu, label; and alpha, N, T
    when the table lists them)."""
    out = _candidate_tables_(info, row, project, True)
    if not out:   # the threshold width is passed on the command line: a table of the same grid that lists another delta also works
        out = _candidate_tables_(info, row, project, False)
    return out


def _candidate_tables_(info, row, project, match_delta):
    out = []
    recipes = load_recipes()
    projects = [project] + [k.split("/")[0] for k in recipes if k.split("/")[0] != project]
    for key in sorted(recipes, key=lambda k: projects.index(k.split("/")[0])):
        for line in read_label_table(key):
            t = line.split()
            if len(t) < 6:
                continue
            try:   # label table columns: eps l par cmax mu label [alpha npop tsim nt]
                ok = (int(t[5]) == int(row[LABEL]) and _same(t[0], row[EPS]) and int(t[1]) == int(row[L_])
                      and _same(t[2], row[PAR]) and _same(t[3], row[CMAX]) and _same(t[4], row[MU]))
                if ok and len(t) >= 10:   # (tables of other formats, e.g. the STLC ones, never match here)
                    ok = _same(t[6], info["alpha"]) and int(t[7]) == info["npop"] and int(t[9]) == info["NT"]
                    if ok and match_delta and len(t) >= 11:   # delta scans list the threshold width as the last column
                        ok = _same(t[10], info["delta"])
            except ValueError:
                continue
            if ok:
                out.append(key)
                break
    return out


def _complete_row(line, info):
    """Older tables did not list alpha, N, T and the stopping fitness (they were hard-coded in the run scripts)."""
    parts = line.split()
    if len(parts) == 12:
        return line
    if len(parts) == 7:   # eps l par cmax mu index label (alpha, N, Tsim, stopping fitness hard-coded in the run script)
        parts += [repr(info["alpha"]) if not float(info["alpha"]).is_integer() else str(int(info["alpha"])),
                  str(info["npop"]), "100", repr(fit_level(info["alpha"])), str(info["NT"])]
        return " ".join(parts) + " \n"
    if len(parts) == 13:  # ... fitLevel nt delta: delta is passed on the command line, not through the table
        return " ".join(parts[:12]) + " \n"
    if len(parts) == 11:  # ... fitLevel, without the number of TFs (compiled into the binary)
        return " ".join(parts + [str(info["NT"])]) + " \n"
    if len(parts) != 8:  # eps l par cmax mu index label alpha
        raise ValueError(f"unexpected table row with {len(parts)} columns: {line!r}")
    parts += [str(info["npop"]), "100", repr(fit_level(info["alpha"])), str(info["NT"])]
    return " ".join(parts) + " \n"


def _ensure_start_sequences(lc, lx, nt, homodimer):
    exe = BUILD_DIR / "generate_start_sequences"
    if not exe.exists():
        subprocess.run(["make", "-C", str(SRC_DIR), "tools"], check=True, stdout=sys.stderr)
    d = cache_path("start_sequences") / f"{'homodimer_' if homodimer else ''}l{lc}_L{lx}_NT{nt}"
    if not (d / "sequencesStart_0.dat").exists():
        subprocess.run([str(exe), str(lc), str(lx), str(nt), str(d)] + (["--homodimer"] if homodimer else []),
                       check=True, stdout=subprocess.DEVNULL)
    return d


def _run_one(args):
    cmd = args
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _log_times(run_dir, ns, thr):
    """Time of the first fitness > thr per replicate, and its index in the fitness file."""
    times, first = [], []
    for s in range(ns):
        r = np.loadtxt(run_dir / "fitness" / f"out_fitness{s}.dat")
        if r.ndim == 1:
            r = r[None]
        g = np.where(r[:, 1] > thr)[0]
        if len(g):
            times.append(r[g[0], 0])
            first.append((s, int(g[0])))
    t = np.array(times) + 1e-5
    return np.log10(t), first


def _mismatches_at_first_hit(run_dir, first, dimer):
    count = count_mismatches_dimer if dimer else count_mismatches
    out = []
    for s, ii in first:
        with open(run_dir / "sequences" / f"out_sequence{s}.dat") as f:
            line = f.readlines()[ii]
        tok = line.split()
        out.append(np.array([count(tok[i], tok[-1]) for i in range(len(tok) - 1)], dtype=np.int8))
    return np.array(out)


def _fitness_at_first_hit(run_dir, first):
    out = []
    for s, ii in first:
        with open(run_dir / "fitness" / f"out_fitness{s}.dat") as f:
            out.append(float(f.readlines()[ii].split()[1]))
    return np.array(out)


def reproduce_grid_point(scan, label=None, project=None, jobs=None, tol=1e-6, verbose=True, run_tag="optimum",
                         keep_failed=False, allow_statistical=False, fitlevel=None, only=None, extra_flags="", nreps=None):
    """Re-run the 100 replicates of one grid point of a scan and check them against the shipped scan row.

    label=None takes the optimum (highest adaptation rate) of the scan. Looks for the label table (and the recipe and
    compile flags) under which the mean/std of log10(time to the fitness threshold) match the shipped row to `tol`.

    With `allow_statistical=True` a re-run that is only statistically consistent with the shipped row (mean within 4
    standard errors, spread within 40%) is accepted when no exact reproduction exists: some scans (the alpha != 1
    ones of the N*s figure) were run with random streams that the archived tables do not reproduce. The returned dict
    then has exact=False.

    `fitlevel` replaces the stopping fitness of the runs (fitlevel > 1 runs every replicate until Tsim; the first-hit
    times that are checked against the shipped row do not change). `only=(table key, compile flags)` restricts the
    search to a combination that is already known to reproduce the row (long runs are expensive), and `extra_flags`
    are added to the compile flags (e.g. "-DSAVE_FITNESS_ONLY").

    Returns a dict(run_dir, log_times, first, row, info, table, recipe, extra, project, exact) where `first` lists
    (replicate, line index of the first fitness > threshold) and `run_dir` holds the raw output of the replicates.
    Raises RuntimeError (listing everything it tried) when no combination reproduces the row.
    """
    path = _resolve_scan(scan, project)
    project = project or path.parent.name
    info = parse_scan_name(path.name)
    scandata = np.loadtxt(path)
    if label is None:
        row = scandata[int(np.nanargmax(scandata[:, 7]))]
    else:
        row = scandata[scandata[:, LABEL] == label][0]

    nt = info["NT"]
    lc = info["l"]
    seqdir = _ensure_start_sequences(lc, info["L"], nt, info["homodimer"])
    extras = [""] if info["model"] != "dimer_approx" else ["", "-DLEGACY_SEED_MINUS_EC"]
    thr = fit_level(info["alpha"])
    tried = []
    statistical = None

    for key in _candidate_tables(info, row, project):
        if only is not None and key != only[0]:
            continue
        for rec_i in range(len(load_recipes()[key])):
            rows, rec = big_table_rows(key, row[LABEL], rec_i)
            if len(rows[0][1].split()) >= 8 and not _same(rows[0][1].split()[7], info["alpha"]):
                continue   # a big table of the same grid with another selection strength
            if rows and len(rows[0][1].split()) == 13:   # tables of the delta scans: the last column is the threshold width
                rows = [(seed, r) for seed, r in rows if _same(r.split()[12], info["delta"])] or rows   # (or: another delta's table)
            rows = [(seed, _complete_row(r, info)) for seed, r in rows]
            if fitlevel is not None:   # replace the stopping fitness (column 11)
                rows = [(seed, " ".join(r.split()[:10] + [repr(float(fitlevel))] + r.split()[11:]) + " \n") for seed, r in rows]
            # a label can occur in several blocks of one table (other eps or number of TFs): keep this scan's block
            rows = [(seed, r) for seed, r in rows
                    if _same(r.split()[0], info["eps"]) and int(r.split()[1]) == info["l"] and int(r.split()[11]) == info["NT"]]
            if len(rows) != info["ns"]:
                continue
            if nreps:   # only the first `nreps` replicates (same seeds as in the full grid point); cheaper, not checked against the row
                rows = rows[:nreps]
            table = cache_path("tables") / (key.replace("/", "__") + f".label{int(row[LABEL])}.rec{rec_i}"
                                             + (f".fl{fitlevel:g}" if fitlevel is not None else "") + ".dat")
            # one small table with only the lines of this grid point; the seed is the *original* line number,
            # so keep the numbering by padding the file with empty lines
            lines = [""] * max(seed for seed, _ in rows)
            for seed, r in rows:
                lines[seed - 1] = r.rstrip("\n")
            with open(table, "w") as f:
                f.write("\n".join(lines) + "\n")
            for extra0 in extras:
                if only is not None and extra0 != only[1]:
                    continue
                extra = (extra0 + " " + extra_flags).strip()
                run_name = (f"{run_tag}_" + path.stem[-60:] + (f"_{extra.replace('-D', '').replace(' ', '_')}" if extra else "")
                            + (f"_first{nreps}reps" if nreps else ""))
                outroot = cache_path("runs")
                if verbose:
                    print(f"[{run_tag}] {path.name[-70:]}: label {int(row[LABEL])}, table {key.split('/')[1][:60]}, "
                          f"{len(rows)} runs {extra}", file=sys.stderr)
                cmds, run_dir = [], None
                try:
                    for seed, _ in rows:
                        cmd, run_dir = runner.task_command(str(table), seed, info["model"], info["delta"], R=2, lx=info["L"],
                                                           extra=extra, seqdir=str(seqdir), outroot=str(outroot),
                                                           run_name=run_name, homodimer=info["homodimer"], nrep=info["nrep"], auto_build=True)
                        cmds.append(cmd)
                except (ValueError, IndexError) as err:
                    tried.append((key, rec_i, extra, f"could not build the run: {err}"))
                    continue
                with ProcessPoolExecutor(jobs) as ex:
                    list(ex.map(_run_one, cmds))
                run_dir = Path(run_dir)
                logt, first = _log_times(run_dir, nreps or info["ns"], thr)
                ok = (len(logt) == int(row[N]) and abs(logt.mean() - row[LOGT]) < tol and abs(logt.std() - row[LOGT_STD]) < tol)
                if nreps:
                    ok = True   # a subset of the replicates of a combination that is known to reproduce the grid point
                tried.append((key, rec_i, extra, float(logt.mean()), float(logt.std()), len(logt)))
                if not ok and allow_statistical and len(logt) == int(row[N]) and len(logt) > 1:
                    se = np.sqrt(2.0) * row[LOGT_STD] / np.sqrt(len(logt))
                    stat_ok = abs(logt.mean() - row[LOGT]) < 4 * se and abs(logt.std() - row[LOGT_STD]) < 0.4 * row[LOGT_STD]
                    if stat_ok and (statistical is None or abs(logt.mean() - row[LOGT]) < abs(statistical["log_times"].mean() - row[LOGT])):
                        keep = run_dir.parent.with_name(run_dir.parent.name + "_statistical")
                        shutil.rmtree(keep, ignore_errors=True)
                        shutil.move(str(run_dir.parent), str(keep))     # later candidates must not overwrite it
                        run_dir = keep / run_dir.name
                        statistical = dict(run_dir=run_dir, log_times=logt, first=first, row=row, info=info, table=key,
                                           recipe=rec_i, extra=extra, project=project, path=path, exact=False)
                        continue   # keep looking for an exact reproduction (or a closer re-run) in the remaining tables
                if ok:
                    if verbose:
                        print(f"[{run_tag}]   reproduces the shipped row (log time {logt.mean():.8f}, std {logt.std():.8f})",
                              file=sys.stderr)
                    return dict(run_dir=run_dir, log_times=logt, first=first, row=row, info=info, table=key, recipe=rec_i,
                                extra=extra, project=project, path=path, exact=True)
                if not keep_failed:
                    shutil.rmtree(run_dir, ignore_errors=True)
    if statistical is None and not tried and (allow_statistical or (only is not None and only[0] == FROM_ROW)):
        statistical = _rerun_from_scan_row(path, info, row, project, jobs, verbose, run_tag, seqdir, thr, extra_flags)
    if statistical is not None:
        if verbose:
            print(f"[{run_tag}]   no exact reproduction; accepting the statistically consistent re-run of "
                  f"{statistical['table'].split('/')[-1][:50]}", file=sys.stderr)
        return statistical
    msg = "\n".join(f"  {t}" for t in tried) or "  (no label table with a matching grid point)"
    raise RuntimeError(f"could not reproduce grid point {int(row[LABEL])} of {path.name}\nshipped: log time {row[LOGT]:.8f} std "
                       f"{row[LOGT_STD]:.8f} n={int(row[N])}\ntried (table, recipe, flags, mean, std, n):\n{msg}")


FROM_ROW = "(simulated from the scan row, new seeds)"


def _rerun_from_scan_row(path, info, row, project, jobs, verbose, run_tag, seqdir, thr, extra_flags):
    """Statistical re-run of a grid point for which no archived label table lists the selection strength of the scan (e.g. the
    alpha = 1 scans of l = 12 with delta = 1, 2, 3): the parameters (eps, l, par, cmax, mu) are taken from the scan row, the
    replicates get new random seeds 1..N. Accepted only if mean and std of log10(time) are consistent with the shipped row."""
    ns, alpha = info["ns"], info["alpha"]
    lines = [" ".join(fmt(x) for x in [row[EPS], int(row[L_]), row[PAR], row[CMAX], row[MU], j, int(row[LABEL]), alpha, info["npop"],
                                       100, thr, info["NT"]]) for j in range(ns)]
    table = cache_path("tables") / ("fromrow__" + path.stem[-60:] + f".label{int(row[LABEL])}.dat")
    table.write_text("\n".join(lines) + "\n")
    run_name = f"{run_tag}_" + path.stem[-60:] + "_fromrow"
    outroot = cache_path("runs")
    if verbose:
        print(f"[{run_tag}] {path.name[-70:]}: label {int(row[LABEL])}, no archived table for this selection strength: "
              f"{ns} runs with new seeds", file=sys.stderr)
    cmds, run_dir = [], None
    for seed in range(1, ns + 1):
        cmd, run_dir = runner.task_command(str(table), seed, info["model"], info["delta"], R=2, lx=info["L"], extra=extra_flags.strip(),
                                           seqdir=str(seqdir), outroot=str(outroot), run_name=run_name, homodimer=info["homodimer"],
                                           nrep=info["nrep"], auto_build=True)
        cmds.append(cmd)
    with ProcessPoolExecutor(jobs) as ex:
        list(ex.map(_run_one, cmds))
    run_dir = Path(run_dir)
    logt, first = _log_times(run_dir, ns, thr)
    se = np.sqrt(2.0) * row[LOGT_STD] / np.sqrt(max(len(logt), 1))
    if not (len(logt) == int(row[N]) and abs(logt.mean() - row[LOGT]) < 4 * se and abs(logt.std() - row[LOGT_STD]) < 0.4 * row[LOGT_STD]):
        raise RuntimeError(f"re-run of grid point {int(row[LABEL])} of {path.name} with new seeds is not consistent with the shipped row: "
                           f"log time {logt.mean():.4f} (shipped {row[LOGT]:.4f}), std {logt.std():.4f} (shipped {row[LOGT_STD]:.4f}), "
                           f"n = {len(logt)} (shipped {int(row[N])})")
    keep = run_dir.parent.with_name(run_dir.parent.name + "_statistical")
    shutil.rmtree(keep, ignore_errors=True)
    shutil.move(str(run_dir.parent), str(keep))
    return dict(run_dir=keep / run_dir.name, log_times=logt, first=first, row=row, info=info, table=FROM_ROW, recipe=0,
                extra=extra_flags.strip(), project=project, path=path, exact=False)


def optimum_mismatches(scan, project=None, jobs=None, refresh=False, tol=1e-6, verbose=True, allow_statistical=False,
                       need_fitness=False):
    """Mismatch statistics of the CREs at the optimum of a scan; see the module docstring.

    scan: path of a to_1e-5_*.dat file, or its file name together with `project`.
    Returns an OptimumResult. The result is cached in figures/cache/bs/; `refresh=True` recomputes it.
    `allow_statistical=True` accepts a re-run that is consistent with the shipped row only statistically (see
    reproduce_grid_point) when no table reproduces it exactly; `result.exact` says which case it was.
    `need_fitness=True` also returns `result.fitness` (fitness at the first hit); a cache written without it is recomputed.
    """
    path = _resolve_scan(scan, project)
    project = project or path.parent.name
    cache = _cache_name(path)
    info = parse_scan_name(path.name)

    if cache.exists() and not refresh and need_fitness and "fitness" not in np.load(cache).files:
        refresh = True
    if cache.exists() and not refresh:
        z = np.load(cache)
        return OptimumResult(mismatches=z["mismatches"].astype(int), label=int(z["label"]), cmax=float(z["cmax"]), mu=float(z["mu"]),
                             eps=info["eps"], l=info["l"], par=info["par"], log_times=z["log_times"],
                             model=str(z["model"]), info=info, exact=bool(z["exact"]) if "exact" in z.files else True,
                             fitness=z["fitness"] if "fitness" in z.files else None)

    r = reproduce_grid_point(path, None, project, jobs, tol, verbose, keep_failed=True, allow_statistical=allow_statistical)
    row = r["row"]
    mm = _mismatches_at_first_hit(r["run_dir"], r["first"], info["model"].startswith("dimer"))
    fit = _fitness_at_first_hit(r["run_dir"], r["first"])
    np.savez_compressed(cache, mismatches=mm, label=int(row[LABEL]), cmax=row[CMAX], mu=row[MU], fitness=fit,
                        log_times=r["log_times"], model=info["model"], table=r["table"], extra=r["extra"], exact=r["exact"])
    return OptimumResult(mismatches=mm.astype(int), label=int(row[LABEL]), cmax=float(row[CMAX]), mu=float(row[MU]),
                         eps=info["eps"], l=info["l"], par=info["par"], log_times=r["log_times"], model=info["model"],
                         info=info, exact=r["exact"], fitness=fit)


def grid_mismatches(scan, label, only, project=None, jobs=None, tol=1e-6, verbose=False, refresh=False, nreps=None):
    """Mismatch statistics of the evolved CREs at one grid point (`label`) of a scan, not only at its optimum.

    `only = (table key, compile flags)` is the combination that reproduced the scan (the cached result of `optimum_mismatches`
    holds it: `np.load(cache)["table"]`, `["extra"]`), so that no other tables have to be tried. Returns an int array
    (replicates that reached the fitness threshold, 1 + n TFs, windows) and caches it in figures/cache/bs/.
    `nreps`: simulate only the first `nreps` of the grid point's replicates (same seeds as in the full set), e.g. 20 instead of 100:
    5 times cheaper, the statistics are those of a smaller sample."""
    path = _resolve_scan(scan, project)
    project = project or path.parent.name
    cache = _cache_name(path).with_name("grid__" + _cache_name(path).stem + f"__label{int(label)}" + (f"__first{nreps}" if nreps else "") + ".npz")
    if cache.exists() and not refresh:
        return np.load(cache)["mismatches"].astype(int)
    r = reproduce_grid_point(path, label, project, jobs, tol, verbose, keep_failed=True, only=only, run_tag="grid", nreps=nreps)
    mm = _mismatches_at_first_hit(r["run_dir"], r["first"], r["info"]["model"].startswith("dimer"))
    shutil.rmtree(Path(r["run_dir"]).parent, ignore_errors=True)
    np.savez_compressed(cache, mismatches=mm)
    return mm.astype(int)


def stationary_fitness(scan, project=None, jobs=None, refresh=False, tol=1e-6, verbose=True, thr=None, allow_statistical=False,
                       tsim=100.0):
    """Fitness values of the evolved CREs in the *stationary* part of the optimum's trajectories (the sample behind D_fit).

    The 100 replicates of the optimum are re-run past the first hit until Tsim (their first-hit times are checked
    against the shipped row exactly as in `optimum_mismatches`, so these are the same trajectories, only longer).
    For every replicate the fitness after each fixed mutation from the first time F >= thr (0.99 for alpha = 1) on is
    collected, as in the paper (Supplement, "Fitness-level information"). Time spent at a fitness value is returned too, so that the
    time-weighted distribution (Fig. F2a) can be formed.

    Returns a dict(fitness, dwell, replicate, thr, label, cmax, mu, exact): flat arrays over all samples.
    `tsim` is the simulated time of the runs (100 in 1/u for all scans that have a stationary segment in the paper).
    Cached in figures/cache/bs/. The run writes only fitness trajectories (SAVE_FITNESS_ONLY), about 100 MB, and is removed afterwards.
    """
    path = _resolve_scan(scan, project)
    project = project or path.parent.name
    info = parse_scan_name(path.name)
    thr = fit_level(info["alpha"]) if thr is None else thr
    cache = _cache_name(path)
    cache = cache.with_name("stationary__" + cache.name)
    if cache.exists() and not refresh:
        z = np.load(cache)
        return {k: z[k] for k in z.files}

    # the table / compile flags that reproduce the first-hit times of this scan (found once by optimum_mismatches)
    first_hit = optimum_mismatches(path, project, jobs, tol=tol, verbose=verbose, allow_statistical=allow_statistical)
    z = np.load(_cache_name(path))
    only = (str(z["table"]), str(z["extra"])) if "table" in z.files else None
    r = reproduce_grid_point(path, first_hit.label, project, jobs, tol, verbose, run_tag="stationary",
                             allow_statistical=allow_statistical, fitlevel=2.0, only=only, extra_flags="-DSAVE_FITNESS_ONLY")
    run_dir, ns = Path(r["run_dir"]), info["ns"]
    fit, dwell, rep = [], [], []
    for s_ in range(ns):
        d = np.loadtxt(run_dir / "fitness" / f"out_fitness{s_}.dat")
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
               label=int(r["row"][LABEL]), cmax=float(r["row"][CMAX]), mu=float(r["row"][MU]), exact=bool(r["exact"]))
    np.savez_compressed(cache, **out)
    shutil.rmtree(run_dir.parent, ignore_errors=True)
    return out


def _cache_name(path):
    stem = path.stem.replace("to_1e-5_", "")
    stem = stem.replace("_eps_l_eta_cmax_mu_log_times_std_log_rates_std_sample_size_success_rate_label_noNaNs", "")
    stem = stem.replace("_eps_l_ec_cmax_mu_log_times_std_log_rates_std_sample_size_success_rate_label_noNaNs", "")
    return cache_path("bs") / (path.parent.name + "__" + stem + ".npz")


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
