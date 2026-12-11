"""Parameter tables for the simulation runs.

A parameter table is a plain text file with one simulation per line and 12 whitespace-separated columns
(lines starting with ``#`` are comments):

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
    nt        total number of TFs (1 cognate + nt-1 non-cognate, repressors included)

The number of a row (1-based, comments not counted) is the random seed of that simulation, so re-running a table reproduces
the same trajectories.
"""
import math
import re

import numpy as np

COLUMNS = ["eps", "l", "par", "cmax", "mu", "index", "label", "alpha", "npop", "tsim", "fitLevel", "nt"]

# Stopping fitness as a function of the selection strength alpha: a fixed residual expression
# error, F = exp(-alpha * 0.01) (up to the rounding below), i.e. a mean squared deviation of
# 0.01 from the target expression at every alpha.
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
    """'3' -> 3 (int), '1.5' -> 1.5 (float); keeps integers as integers."""
    text = str(text)
    return int(text) if re.fullmatch(r"-?\d+", text) else float(text)


def fmt(x):
    """Text form used in the tables (shortest round-trip representation; whole numbers without a decimal point)."""
    if isinstance(x, (int, np.integer)) or float(x).is_integer():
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
    """Rows of the parameter table: for cmax: for mu: for replicate.

    band = (b, lower, upper) keeps only grid points with
        b*log10(mu) - lower <= log10(cmax) <= b*log10(mu) + upper     ("smart scan")
    which concentrates runs along the ridge of optimal (mu, cmax).
    """
    fl = fit_level(alpha) if fitlevel is None else fitlevel
    rows = []
    label = 0
    for c in cmax:
        for m in mu:
            if band is not None:
                b, lower, upper = band
                if not ((b * np.log10(m) - lower <= np.log10(c)) and (b * np.log10(m) + upper >= np.log10(c))):
                    continue
            for j in replicates:
                rows.append([eps, l, par, c, m, j, label, alpha, npop, tsim, fl, nt])
            label += 1
    return rows


def write_table(path, rows, comments=()):
    """Write a parameter table; `comments` are put at the top as ``#`` lines."""
    with open(path, "w") as f:
        for c in comments:
            f.write(f"# {c}\n")
        for r in rows:
            f.write(" ".join(fmt(d) for d in r) + "\n")


def data_lines(path):
    """Lines of a parameter table without comments and blank lines."""
    with open(path) as f:
        return [line for line in f if line.strip() and not line.lstrip().startswith("#")]


def read_row(path, row_number):
    """Return the row with the 1-based number `row_number` as dict (values as text)."""
    lines = data_lines(path)
    if not 1 <= row_number <= len(lines):
        raise IndexError(f"{path} has {len(lines)} simulations, not {row_number}")
    parts = lines[row_number - 1].split()
    if len(parts) != len(COLUMNS):
        raise ValueError(f"{path}: row {row_number}: expected {len(COLUMNS)} columns ({' '.join(COLUMNS)}), got {len(parts)}")
    return dict(zip(COLUMNS, parts))
