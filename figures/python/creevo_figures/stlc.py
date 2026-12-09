"""Information theory of the sharp-threshold limit (STLC): information over the activation threshold mu.

In the limit of a sharp activation threshold a random CRE "works" (fitness 1) if its regulatory input is above the threshold
in the environment where the gene should be ON and not above it in the OFF environment,

    rho_FOR     = cognate TF at c_max + sum over the n noncognate TFs at c_min         (input in the ON environment)
    rho_AGAINST = cognate TF at c_min + sum over the n noncognate TFs at c_max         (input in the OFF environment)
    works(mu)   = rho_FOR > mu  and  rho_AGAINST <= mu

and the information that selection has to accumulate is  D(mu) = -log2 P_neutral[works(mu)]  (bits). The probability is estimated
from random CREs (every base uniform), drawn by the C sampler (`creevo_figures.neutral`); the paper used 1e7 such sequences per
(n, l, eps) and 300 logarithmically spaced thresholds between min(rho_AGAINST) and max(rho_FOR). `info_curve` repeats that
calculation; it replaces the pickle files `rhos_rhons_thr_info_R*_L*_l*_n*_eps*_eta1_cmax*.pkl` of the original project.
"""
import sys

import numpy as np

from . import neutral
import hashlib

from .paths import cache_path


def rho_cloud(n, l, eps, cmax=0.1, R=2, L=256, nsamples=10_000_000, jobs=None, seed=1, refresh=False, nrepress=0):
    """(rho_FOR, rho_AGAINST) of `nsamples` random CREs, float32 arrays. With `nrepress` repressors (on top of the cognate
    activator and the n noncognate TFs) their occupancy enters with a negative sign (paper SI, repression)."""
    rho = neutral.neutral_rho(n, l, eps, cmax, nsamples=nsamples, R=R, L=L, jobs=jobs, seed=seed, refresh=refresh,
                              nrep=nrepress)
    on, off = neutral.binding(rho)
    return on.astype(np.float32), off.astype(np.float32)


def info_bits(thr, rho_for, rho_against):
    """-log2 of the fraction of sequences that work at threshold thr (inf if none does)."""
    frac = np.logical_and(rho_for > thr, rho_against <= thr).mean()
    return -np.log2(frac) if frac > 0 else np.inf


def info_over_grid(rho_for, rho_against, thr):
    """Bits -log2 P[rho_for > t and rho_against <= t] at every threshold t of the increasing grid `thr` (inf where no sequence
    works); identical to calling `info_bits` for every t, but one pass over the sequences."""
    thr = np.asarray(thr, dtype=np.float64)
    k_on = np.searchsorted(thr, np.asarray(rho_for, dtype=np.float64), side="left")      # grid points below rho_for
    k_off = np.searchsorted(thr, np.asarray(rho_against, dtype=np.float64), side="left")  # grid points below rho_against
    ok = k_off < k_on                                                                      # works for thr[k_off:k_on]
    diff = np.bincount(k_off[ok], minlength=len(thr) + 1) - np.bincount(k_on[ok], minlength=len(thr) + 1)
    frac = np.cumsum(diff[:len(thr)]) / len(rho_for)
    with np.errstate(divide="ignore"):
        return -np.log2(frac)


def info_curve(n, l, eps, cmax=0.1, R=2, L=256, nsamples=10_000_000, numofbins=300, jobs=None, seed=1, refresh=False,
               nrepress=0, thr=None):
    """Information over the threshold for one (n, l, eps).

    Returns dict(thr, info, Dstar, optThr): `thr` are `numofbins` log-spaced thresholds, `info[i]` the bits at thr[i], `Dstar` the minimum
    over the thresholds and `optThr` the threshold (middle one if several give the minimum) at which it is reached.
    `nrepress`: number of repressors (repression model; thresholds may then be negative). `thr`: your own increasing grid of
    thresholds (e.g. a linear one through zero) instead of the log-spaced default. Cached in figures/cache/stlc/.
    """
    gtag = "" if thr is None else "_g" + hashlib.md5(np.asarray(thr, dtype=np.float64).tobytes()).hexdigest()[:8]
    path = (cache_path("stlc") / f"info{f'_rep{nrepress}' if nrepress else ''}_n{n}_l{l}_eps{eps:g}_cmax{cmax:g}_R{R:g}_L{L}"
            f"_N{nsamples}_seed{seed}_pm_b{numofbins}{gtag}.npz")   # "pm": random motif set per CRE (neutral_rho default)
    if path.exists() and not refresh:
        z = np.load(path)
        return {k: z[k] for k in z.files}
    f, a = rho_cloud(n, l, eps, cmax, R, L, nsamples, jobs, seed, refresh, nrepress)
    if thr is None:
        thr = np.logspace(np.log10(a.min()), np.log10(f.max()), numofbins)
    thr = np.asarray(thr, dtype=np.float64)
    info = info_over_grid(f, a, thr)
    best = np.where(info == np.nanmin(info))[0]
    out = dict(thr=thr, info=info, Dstar=np.nanmin(info), optThr=thr[best[len(best) // 2]])
    np.savez_compressed(path, **out)
    return out


def info_min_theory(n):
    """Lower bound on the information of the IT-efficient solution with n noncognate TFs: -n log2 n + (n+1) log2 (n+1)."""
    return -n * np.log2(n) + (n + 1) * np.log2(n + 1)


# ----------------------------------------------------------------------------------------------------------------------
# Re-running grid points of the STLC scans (sharp threshold, c_max = 0.1, mu scanned)
# ----------------------------------------------------------------------------------------------------------------------
import hashlib
import os
import shutil
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from creevo import runner
from .bs import count_mismatches
from .paths import BUILD_DIR, SRC_DIR
from creevo.tables import load_recipes, read_label_table

LIMIT_PREFIX = "stlc/"


def limit_candidates(eps, l, mu, tol=1e-6):
    """Label tables of the STLC scans that contain the grid point (eps, l, mu): [(table key, line index, label, mu text)].
    The seed of a replicate of the original runs is the line number of its simulation in the big table (index of the
    table line x replicates per grid point + replicate + 1), which is used as `seed_base` by `grid_point`."""
    out = []
    for key in load_recipes():
        if not key.startswith(LIMIT_PREFIX):
            continue
        for i, line in enumerate(read_label_table(key)):
            t = line.split()
            if abs(float(t[0]) - eps) < 1e-9 and int(t[1]) == l and abs(float(t[2]) / mu - 1) < tol:
                out.append((key, i, int(t[3]), t[2]))
    return out


def _start_sequences(l, lx, nt):
    exe = BUILD_DIR / "generate_start_sequences"
    if not exe.exists():
        subprocess.run(["make", "-C", str(SRC_DIR), "tools"], check=True, stdout=sys.stderr)
    d = cache_path("start_sequences") / f"l{l}_L{lx}_NT{nt}"
    if not (d / "sequencesStart_499.dat").exists():
        subprocess.run([str(exe), str(l), str(lx), str(nt), str(d), "--count", "500"], check=True, stdout=subprocess.DEVNULL)
    return d


def _run(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def run_limit_point(eps, l, mu, label, n=3, reps=range(100), seed_base=None, T=80, fitlevel=0.99, alpha=1, npop=100, cmax=0.1,
                    R=2, delta=1e7, jobs=None, run_tag="stlc", extra="", outroot=None, binary=None, nrepress=0):
    """Simulate replicates of one STLC grid point (eps, l, mu); returns (folder of the raw output, replicate indices).

    n: number of noncognate TFs (3 in the scans of the paper, 0 in the control without crosstalk).
    nrepress: number of repressors on top of the cognate activator and the n noncognate TFs (1 in the repression scans of the
    SI: TF 0 activator, TF 1 repressor, TFs 2.. noncognate; the executable is compiled with NREP).
    fitlevel < 1: a replicate stops when its fitness reaches fitlevel (the first-hit statistics do not change and it is much
    faster); fitlevel > 1 runs every replicate until T, as the original STLC runs did (trajectories). `extra` are compile flags
    (e.g. -DSAVE_FITNESS_ONLY). Replicate j starts from start sequence j and gets seed seed_base + j.

    Start sequences are drawn with `generate_start_sequences`. The archived start-sequence files of l = 8 were not part of the
    uploaded material, so a re-run agrees with the paper's numbers statistically (mean log10 time within about one standard error of
    its 100 replicates), not run by run; the simulator itself is identical (checked trajectory by trajectory against the original binary)."""
    reps = list(reps)
    nt = n + 1 + nrepress
    seed_base = label * 1000 + 1 if seed_base is None else seed_base
    exe = binary or runner.binary_path("activation", l, 256, nt, nrepress, extra)
    if not os.path.exists(exe):
        runner.build("activation", l, 256, nt, nrepress, extra)
    seqdir = _start_sequences(l, 256, nt)
    outroot = Path(outroot) if outroot else cache_path("runs")
    run_dir = outroot / f"{run_tag}_n{n}{f'_r{nrepress}' if nrepress else ''}_T{T}" / f"eps{eps:g}_l{l}_label{label}"
    cmds = []
    for j in reps:
        # T alpha Npop delta eps mu eta cmax R fitLevel index seed outdir seqdir   (see runner.task_command)
        cmds.append([str(exe), str(T), str(alpha), str(npop), str(delta), f"{eps:g}", repr(float(mu)), "1", f"{cmax:g}", str(R),
                     repr(float(fitlevel)), str(j), str(seed_base + j), str(run_dir), str(seqdir)])
    with ProcessPoolExecutor(jobs) as ex:
        list(ex.map(_run, cmds, chunksize=4))
    return run_dir, reps


def first_hit_times(run_dir, reps, thr=0.99):
    """log10(first time fitness > thr, + 1e-5) per replicate that got there, and (replicate, line index of that first hit)."""
    logt, first = [], []
    for j in reps:
        r = np.loadtxt(Path(run_dir) / "fitness" / f"out_fitness{j}.dat")
        r = r[None] if r.ndim == 1 else r
        g = np.where(r[:, 1] > thr)[0]
        if len(g):
            logt.append(np.log10(r[g[0], 0] + 1e-5))
            first.append((j, int(g[0])))
    return np.array(logt), first


def _mismatches_first_hit(run_dir, first, dtype=np.int8):
    out = []
    for j, ii in first:
        with open(Path(run_dir) / "sequences" / f"out_sequence{j}.dat") as f:
            tok = f.readlines()[ii].split()
        out.append(np.array([count_mismatches(tok[k], tok[-1]) for k in range(len(tok) - 1)], dtype=dtype))
    return np.array(out)


def grid_point(eps, l, mu, label=None, n=3, nrep=100, thr=0.99, T=80, cmax=0.1, ntraj=0, jobs=None, refresh=False, seed_base=None,
               verbose=False, nrepress=0):
    """Replicates of one STLC grid point, processed (cached in figures/cache/stlc/).

    Returns a dict with
      nrep, T, thr         what was simulated
      logt                 log10(first time with fitness > thr, + 1e-5) of the replicates that got there
      hit                  their replicate indices
      mism                 mismatches of every TF's motif against every window of the CRE at the first hit,
                           shape (len(logt), 1 + nrepress + n, 256 - l + 1), cognate TF first, then the repressors (int8)
    and, when `ntraj > 0`, fitness trajectories of the first `ntraj` replicates run until T:
      traj_t, traj_f, traj_ptr   concatenated times / fitness values and the start index of every trajectory
      traj_hit             True where the trajectory exceeded thr
    `label` identifies the grid point in the processed scan tables (default: looked up in the label tables, else 0).
    """
    if label is None:
        c = limit_candidates(eps, l, mu)
        label = c[0][2] if c else 0
    key = (eps, l, round(mu, 12), n, nrep, thr, T, cmax, ntraj, seed_base) + ((nrepress,) if nrepress else ())
    tag = hashlib.md5(repr(key).encode()).hexdigest()[:10]
    cache = cache_path("stlc") / f"point_n{n}{f'_r{nrepress}' if nrepress else ''}_eps{eps:g}_l{l}_label{label}_{tag}.npz"
    if cache.exists() and not refresh:
        z = np.load(cache)
        return {k: z[k] for k in z.files}
    run_dir, reps = run_limit_point(eps, l, mu, label, n=n, reps=range(nrep), seed_base=seed_base, T=T, fitlevel=thr, cmax=cmax,
                                    jobs=jobs, run_tag="point", nrepress=nrepress)
    logt, first = first_hit_times(run_dir, reps, thr)
    out = dict(nrep=nrep, T=T, thr=thr, logt=logt, hit=np.array([j for j, _ in first], dtype=int),
               mism=_mismatches_first_hit(run_dir, first) if first else np.zeros((0, n + 1 + nrepress, 256 - l + 1), dtype=np.int8))
    shutil.rmtree(run_dir, ignore_errors=True)
    if ntraj:
        rd, rr = run_limit_point(eps, l, mu, label, n=n, reps=range(ntraj), seed_base=seed_base, T=T, fitlevel=1.5, cmax=cmax,
                                 jobs=jobs, run_tag="traj", extra="-DSAVE_FITNESS_ONLY", nrepress=nrepress)
        t, f, ptr, hit = [], [], [0], []
        for j in rr:
            r = np.loadtxt(Path(rd) / "fitness" / f"out_fitness{j}.dat")
            r = r[None] if r.ndim == 1 else r
            t.append(r[:, 0]); f.append(r[:, 1]); ptr.append(ptr[-1] + len(r)); hit.append(bool((r[:, 1] > thr).any()))
        out.update(traj_t=np.concatenate(t), traj_f=np.concatenate(f), traj_ptr=np.array(ptr), traj_hit=np.array(hit))
        shutil.rmtree(rd, ignore_errors=True)
    np.savez_compressed(cache, **out)
    return out


def trajectories(p):
    """List of (t, fitness) arrays from the `ntraj` trajectories of a `grid_point` result."""
    ptr = p["traj_ptr"]
    return [(p["traj_t"][a:b], p["traj_f"][a:b]) for a, b in zip(ptr[:-1], ptr[1:])]


def mean_fitness_curve(p, bins=None):
    """Mean fitness over the replicates that reach thr, as a step function of time on log-spaced bins (Fig. 2A, F1a)."""
    bins = np.logspace(-4, 2, 15) if bins is None else bins
    tr = [x for x, h in zip(trajectories(p), p["traj_hit"]) if h]
    mean = np.zeros(len(bins))
    for ix, b in enumerate(bins):
        mean[ix] = np.mean([f[min(np.searchsorted(t, b), len(f) - 1)] for t, f in tr])
    return bins, mean


def optimum_row(eps, l, n=3, scan=None):
    """Row (eps, l, mu, logt, std, rate, std, sample size, success rate, label) of the fastest grid point of the shipped scan."""
    from . import paths
    scan = scan or (paths.plotting_data("stlc") +
                    "to_1e-5_limit_data_eps_l_mu_scaled_log_times_std_log_rates_std_sample_size_success_rate_label_2env_L256_"
                    "eps1.522.53_xtalkingTFs3_alpha1_delta1e7_with_l7.dat")
    d = np.loadtxt(scan)
    m = d[(d[:, 0] == eps) & (d[:, 1] == l)]
    return m[np.argmin(m[:, 3])]


def scan_table(eps, l, n=3, nrepress=0):
    """Rows of the shipped scan table (to_1e-5_limit_data_*) for one (eps, l); n = 3 noncognate TFs or 0 (control without crosstalk).
    With nrepress = 1 the scans of the SI with one repressor (eps = 3, l = 8, n = 2 or 3 noncognate TFs).
    Columns: eps, l, mu, log10 time, std, log10 rate, std, sample size, success rate, label."""
    from . import paths
    if nrepress:
        if (eps, l, nrepress) != (3, 8, 1) or n not in (2, 3):
            raise ValueError("shipped repression scans: eps = 3, l = 8, one repressor, n = 2 or 3 noncognate TFs")
        d = np.loadtxt(paths.plotting_data("repression_stlc") +
                       "to_1e-5_limit_data_eps_l_mu_scaled_log_times_std_log_rates_std_sample_size_success_rate_label_2env_L256_"
                       f"eps3_repr1_xtalkingTFs{n}_alpha1_delta1e7_NS100_only_l8.dat")
        return d[(d[:, 0] == eps) & (d[:, 1] == l)]
    f = paths.plotting_data("stlc")
    if n == 3 and (eps, l) == (3, 8):
        f += ("to_1e-5_limit_data_eps_l_mu_scaled_log_times_std_log_rates_std_sample_size_success_rate_label_2env_L256_"
              "eps3_xtalkingTFs3_alpha1_delta1e7_NS1000_only_l8.dat")
    elif n == 3:
        f += ("to_1e-5_limit_data_eps_l_mu_scaled_log_times_std_log_rates_std_sample_size_success_rate_label_2env_L256_"
              "eps1.522.53_xtalkingTFs3_alpha1_delta1e7_with_l7.dat")
    elif n == 0:
        f += ("to_1e-5_limit_data_eps_l_mu_scaled_log_times_std_log_rates_std_sample_size_success_rate_label_2env_L256_"
              "eps3_xtalkingTFs0_alpha1_delta1e7.dat")
    d = np.loadtxt(f)
    return d[(d[:, 0] == eps) & (d[:, 1] == l)]


def significant_sites(mism_cog, eps, l, cmax=0.1, frac=0.9):
    """Mismatch classes of the sites that together provide `frac` of the cognate input of every CRE.

    mism_cog: (replicates, windows) mismatches of the cognate TF. Sites are taken in order of decreasing occupancy until `frac` of the
    summed occupancy rho = cmax / (cmax + exp(eps k)) is reached. Returns counts (replicates, l + 1) of sites per mismatch class."""
    out = np.zeros((len(mism_cog), l + 1), dtype=int)
    for r, m in enumerate(mism_cog.astype(int)):
        m = np.sort(m)
        rho = cmax / (cmax + np.exp(eps * m))
        k = np.searchsorted(np.cumsum(rho) / rho.sum(), frac) + 1
        out[r] = np.bincount(m[:k], minlength=l + 1)
    return out


def site_scan(eps, l, n=3, nrep=20, mus=None, jobs=None, verbose=True, nrepress=0, **kw):
    """Significant cognate sites of the evolved CREs over the whole mu scan (Fig. 2C, S2B), re-simulated with `nrep` replicates
    per grid point. mus: indices into the shipped scan table (default: all grid points). Returns a dict with mu, label, hit
    (number of replicates that reached the fitness threshold) and `sites`: array (points, nrep, l + 1) of site counts per
    mismatch class, -1 for replicates that did not reach the threshold. Cached in figures/cache/stlc/."""
    tab = scan_table(eps, l, n, nrepress)
    idx = np.arange(len(tab)) if mus is None else np.asarray(mus)
    tag = hashlib.md5(repr((eps, l, n, nrep, list(idx), sorted(kw.items())) + ((nrepress,) if nrepress else ())).encode()).hexdigest()[:10]
    cache = cache_path("stlc") / f"sitescan_n{n}{f'_r{nrepress}' if nrepress else ''}_eps{eps:g}_l{l}_{tag}.npz"
    if cache.exists():
        z = np.load(cache)
        return {k: z[k] for k in z.files}
    sites = -np.ones((len(idx), nrep, l + 1), dtype=np.int16)
    hit = np.zeros(len(idx), dtype=int)
    for a, i in enumerate(idx):
        mu, label = tab[i, 2], int(tab[i, -1])
        p = grid_point(eps, l, mu, label=label, n=n, nrep=nrep, jobs=jobs, nrepress=nrepress, **kw)
        if len(p["hit"]):
            s = significant_sites(p["mism"][:, 0], eps, l)
            sites[a, :len(s)] = s
            hit[a] = len(s)
        if verbose:
            print(f"n={n} mu {mu:.3g}: {hit[a]}/{nrep} replicates reached F > 0.99", flush=True)
    out = dict(mu=tab[idx, 2], label=tab[idx, -1].astype(int), hit=hit, sites=sites)
    np.savez_compressed(cache, **out)
    return out
