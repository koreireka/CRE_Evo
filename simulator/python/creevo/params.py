"""Parameter tables for the simulation runs.

A parameter table is a plain text file with one simulation per line and 12
whitespace-separated columns (the format used for all runs in the paper):

    eps  l  par  cmax  mu  index  label  alpha  npop  tsim  fitLevel  nt

    eps       mismatch energy (k_B T)
    l         motif length (dimer models: length of the compound site)
    par       eta (synergy exponent)   or   ec (dimer cooperativity energy)
    cmax      maximal TF concentration
    mu        activation threshold
    index     replicate; selects the start sequence and names the output files
    label     identifies the (cmax, mu) grid point; replicates share a label
    alpha     selection strength
    npop      population size N
    tsim      maximal simulated time, units of 1/u
    fitLevel  stop at the first time fitness >= fitLevel
    nt        total number of TFs (1 cognate + nt-1 non-cognate)

The line number of a row (1-based) is the random seed of that simulation,
exactly as in the original SLURM scripts, where the array task id was used.
"""
import math
import re

import numpy as np

COLUMNS = ["eps", "l", "par", "cmax", "mu", "index", "label", "alpha", "npop", "tsim", "fitLevel", "nt"]

# Stopping fitness as a function of the selection strength alpha, copied from the
# notebooks that generated the paper's parameter tables. It corresponds to a fixed
# residual expression error: F = exp(-alpha * 0.01) (up to the rounding below), i.e. a
# mean squared deviation of 0.01 from the target expression at every alpha.
FITLEVEL = {
    0.0001: 0.999999,
    0.0003: 0.999997,
    0.00075: 0.9999925,
    0.001: 0.99999,
    0.0025: 0.999975,
    0.003: 0.99997,
    0.005: 0.99995,
    0.0075: 0.999925,
    0.01: 0.9999,
    0.02: 0.9998,
    0.03: 0.9997,
    0.025: 0.99975,
    0.05: 0.9995,
    0.075: 0.99925,
    0.1: 0.999,
    0.25: 0.9975,
    0.3: 0.997,
    0.75: 0.9925,
    2.5: 0.975,
    7.5: 0.927,
    0.5: 0.995,
    1: 0.99,
    5: 0.951,
    3: 0.97,
    10: 0.9045,
}


def fit_level(alpha):
    """Stopping fitness for selection strength alpha (table value if listed)."""
    for k, v in FITLEVEL.items():
        if math.isclose(k, float(alpha), rel_tol=1e-12):
            return v
    return round(math.exp(-0.01 * float(alpha)), 6)


def num(text):
    """'3' -> 3 (int), '1.5' -> 1.5 (float); keeps integers as integers like the original tables."""
    text = str(text)
    return int(text) if re.fullmatch(r"-?\d+", text) else float(text)


def fmt(x):
    """Text form used in the tables (shortest round-trip representation)."""
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return repr(float(x))


def parse_spec(spec):
    """'logspace:-1.5:1.75:35' | 'linspace:-4:8:10' | 'list:1,2,3' | '0.5' -> sequence of numbers."""
    spec = str(spec)
    if ":" not in spec:
        return [num(x) for x in spec.split(",")]
    kind, rest = spec.split(":", 1)
    if kind == "list":
        return [num(x) for x in rest.split(",")]
    a, b, n = rest.split(":")
    if kind == "logspace":
        return np.logspace(float(a), float(b), int(n))
    if kind == "linspace":
        return np.linspace(float(a), float(b), int(n))
    raise ValueError(f"unknown grid spec {spec!r}")


def make_rows(eps, l, par, cmax, mu, alpha, npop, tsim, nt, replicates=range(100), band=None, fitlevel=None):
    """Rows of the parameter table in the order of the original notebooks:
    for cmax: for mu: [for replicate].  Returns (rows, label_rows).

    band = (b, lower, upper) keeps only grid points with
        b*log10(mu) - lower <= log10(cmax) <= b*log10(mu) + upper     ("smart scan")
    which concentrates runs along the ridge of optimal (mu, cmax).
    """
    fl = fit_level(alpha) if fitlevel is None else fitlevel
    rows, labels = [], []
    label = 0
    for c in cmax:
        for m in mu:
            if band is not None:
                b, lower, upper = band
                if not ((b * np.log10(m) - lower <= np.log10(c)) and (b * np.log10(m) + upper >= np.log10(c))):
                    continue
            for j in replicates:
                rows.append([eps, l, par, c, m, j, label, alpha, npop, tsim, fl, nt])
            labels.append([eps, l, par, c, m, label, alpha, npop, tsim, nt])
            label += 1
    return rows, labels


def write_table(path, rows):
    with open(path, "w") as f:
        for r in rows:
            for d in r:
                f.write("%s " % fmt(d))
            f.write("\n")


def read_row(path, line_number):
    """Return the row of the 1-based line_number as dict (values as text, like bash's read -a)."""
    with open(path) as f:
        for i, line in enumerate(f, start=1):
            if i == line_number:
                parts = line.split()
                if len(parts) != len(COLUMNS):
                    raise ValueError(f"{path}:{i}: expected {len(COLUMNS)} columns ({' '.join(COLUMNS)}), got {len(parts)}")
                return dict(zip(COLUMNS, parts))
    raise IndexError(f"{path} has fewer than {line_number} lines")
