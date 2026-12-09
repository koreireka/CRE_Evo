"""Regulatory input and fitness of random (neutral) CREs, from the C sampler `simulator/src/tools/neutral_sampler.c`.

The neutral fitness distribution and the random-sequence clouds in the (rho_ON, rho_OFF) plane of the paper
were estimated from 1e8 random CREs. `neutral_rho` re-draws such a sample (default 1e7, about a minute on two cores),
caches it in ``figures/cache/neutral/`` and returns, per sequence, the summed occupancies

    cognate@cmax, cognate@cmin, sum(noncognate)@cmax, sum(noncognate)@cmin     (float32, shape (N, 4))

from which ``binding`` gives the regulatory input in the ON and in the OFF environment and ``fitness`` the fitness for any
(mu, delta, alpha).

With ``nrep`` repressors (paper SI, repression) the array has two more columns, sum(repressors)@cmax and
sum(repressors)@cmin; the repressors then count negatively in ``binding``.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from .paths import BUILD_DIR, SRC_DIR, cache_path


def _tool():
    exe = BUILD_DIR / "neutral_sampler"
    if not exe.exists():
        subprocess.run(["make", "-C", str(SRC_DIR), "tools"], check=True, stdout=sys.stderr)
    return exe


def neutral_rho(n, l, eps, cmax, nsamples=10_000_000, R=2, L=256, jobs=None, seed=1, motif_seed=-1, refresh=False,
                nrep=0):
    """Occupancy sums of `nsamples` random CREs (n noncognate TFs + `nrep` repressors, motif length l).
    Returns a read-only (N, 4) array, or (N, 6) with repressors.

    `motif_seed=-1` (default): every random CRE gets its own random TF motifs, as in the paper's neutral ensembles. A value >= 0 uses
    one fixed motif set; that biases the tail of the fitness distribution (a single set can change P[F > 0.99] by a factor ~2)."""
    jobs = jobs or min(os.cpu_count() or 1, 4)
    width = 6 if nrep else 4
    name = (f"n{n}_l{l}_eps{eps:g}_cmax{cmax:.8g}_R{R:g}_L{L}_N{nsamples}_seed{seed}_{motif_seed}"
            + (f"_rep{nrep}" if nrep else "") + ".npy")
    path = cache_path("neutral") / name
    if path.exists() and not refresh:
        return np.load(path, mmap_mode="r")
    exe = _tool()
    per = [nsamples // jobs + (1 if j < nsamples % jobs else 0) for j in range(jobs)]
    parts = [path.with_suffix(f".part{j}.bin") for j in range(jobs)]

    def run(j):
        subprocess.run([str(exe), str(n + 1 + nrep), str(l), str(L), repr(float(eps)), repr(float(cmax)), repr(float(R)),
                        str(per[j]), str(seed * 1000 + j), str(motif_seed), str(parts[j])] + ([str(nrep)] if nrep else []),
                       check=True)

    with ThreadPoolExecutor(jobs) as ex:
        list(ex.map(run, range(jobs)))
    out = np.concatenate([np.fromfile(p, dtype=np.float32).reshape(-1, width) for p in parts])
    for p in parts:
        p.unlink()
    np.save(path, out)
    return np.load(path, mmap_mode="r")


def binding(rho):
    """(input in the ON environment, input in the OFF environment) of every sequence.
    ON: cognate TF at cmax, noncognate TFs at cmin; OFF: cognate at cmin, noncognate at cmax.
    Repressors (if the array has the 6 columns) are noncognate-like in concentration but subtract their occupancy."""
    rho = np.asarray(rho, dtype=np.float64)
    on, off = rho[:, 0] + rho[:, 3], rho[:, 1] + rho[:, 2]
    if rho.shape[1] == 6:
        on, off = on - rho[:, 5], off - rho[:, 4]
    return on, off


def expression(x, mu, delta):
    """Sigmoid threshold of paper Eq. 2 (overflow safe)."""
    z = np.clip(-delta * (x - mu), -700, 700)
    return 1.0 / (1.0 + np.exp(z))


def fitness(rho, mu, delta, alpha=1.0):
    """Fitness exp(-alpha/2 [(1-g_ON)^2 + g_OFF^2]) of each sequence."""
    on, off = binding(rho)
    return np.exp(-alpha / 2 * ((1 - expression(on, mu, delta)) ** 2 + expression(off, mu, delta) ** 2))
