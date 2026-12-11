"""Scan files: the processed result of a parameter scan, one row per grid point, with a ``#`` header.

A scan file is a plain text table (``np.loadtxt`` skips the header). The header records the parameters of the scan and the meaning of
every column, so that a file can be understood, re-simulated or extended without any other table::

    # CRE_evo: Scan over (cmax, mu): adaptation time and rate of one grid point per row.
    # parameters:
    #   model = activation
    #   Npop = 100
    #   ...
    # columns: eps l eta cmax mu log10_time_mean ...

``scan_info`` reads the parameters, ``rows_from_scan`` turns a scan into the parameter table that re-runs it (``make_param_table.py
--from-scan``), ``write_scan`` writes a scan file (used by ``creevo.organize``).
"""
import re

import os

import numpy as np

from .params import fit_level

COLUMN_DOC = {
    "log10_time_mean": "mean over the replicates that reached the fitness threshold of log10(first time with fitness above the threshold + 1e-5); "
                       "time in units of 1/u (u = mutation rate per bp)",
    "log10_time_std": "standard deviation of that quantity over the replicates",
    "log10_rate_mean": "mean of log10(rate), rate = 1/(time + 1e-5)",
    "log10_rate_std": "standard deviation of log10(rate)",
    "n_reached": "number of replicates that reached the threshold within the simulated time",
    "success_rate": "n_reached / NS",
    "label": "index of the grid point",
    "KL_cognate": "mismatch information of the evolved CREs for the cognate TF: Kullback-Leibler divergence (bits) per window between the "
                  "mismatch distribution of the evolved CREs and that of random sequence; times 256 - l + 1 for the whole CRE",
    "KL_noncognate": "the same for one noncognate TF",
    "D_fit": "fitness information of the evolved CREs (bits)",
    "D": "information (bits) of random CREs that give the fitness threshold",
    "D_at_mu": "information (bits) at the mu of the scan optimum",
    "mu_min_D": "mu at which the information is smallest",
    "D_min": "smallest information over mu (bits)",
}

# columns of the scans; PAR is eta (activation models) or ec (dimer models)
RATE_COLUMNS = ["eps", "l", "PAR", "cmax", "mu", "log10_time_mean", "log10_time_std", "log10_rate_mean", "log10_rate_std",
                "n_reached", "success_rate", "label"]
STLC_COLUMNS = ["eps", "l", "mu", "log10_time_mean", "log10_time_std", "log10_rate_mean", "log10_rate_std", "n_reached",
                "success_rate", "label"]

PARAM_ORDER = ["model", "homodimer", "Npop", "eps", "eta", "ec", "n_noncognate", "n_repressors", "alpha", "delta", "NS", "l", "L", "cmax"]


def format_header(description, params, columns):
    """Header lines (``# ...``, newline-terminated) of a scan file; `params` is a dict (see PARAM_ORDER for the keys)."""
    lines = [f"# CRE_evo: {description}.", "# parameters:"]
    keys = [k for k in PARAM_ORDER if k in params] + [k for k in params if k not in PARAM_ORDER]
    lines += [f"#   {k} = {params[k]}" for k in keys]
    if "alpha" in params:
        lines.append(f"#   fitness_threshold = {fit_level(float(params['alpha']))}   (a replicate reaches it when its fitness first exceeds it)")
    lines.append("# columns: " + " ".join(columns))
    lines += [f"#   {c}: {COLUMN_DOC[c]}" for c in columns if c in COLUMN_DOC]
    return "\n".join(lines) + "\n"


def write_scan(path, rows, params, columns, description="Scan over (cmax, mu): adaptation time and rate, one grid point per row"):
    """Write a scan file: header plus the rows (floats, ``%.10g``)."""
    columns = [("ec" if "ec" in params else "eta") if c == "PAR" else c for c in columns]
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as f:
        f.write(format_header(description, params, columns))
        np.savetxt(f, np.atleast_2d(rows), fmt="%.10g")


def read_header(path):
    """(params, columns) of a scan file: the ``key = value`` pairs and the column names of its header, both as text."""
    params, columns = {}, []
    with open(path) as f:
        for line in f:
            if not line.startswith("#"):
                break
            m = re.match(r"#\s{3}(\w+) = (.*?)(?:\s{3}\(.*)?$", line.rstrip("\n"))
            if m:
                params[m.group(1)] = m.group(2).strip()
            elif line.startswith("# columns:"):
                columns = line[len("# columns:"):].split()
    return params, columns


def _num(text):
    x = float(text)
    return int(x) if x.is_integer() and "." not in text and "e" not in text.lower() else x


def scan_info(path):
    """Parameters of a scan from its header: dict(model, homodimer, npop, L, eps, partype, par, noncog, nrep, NT, alpha, delta, ns, l, columns).

    ``eps`` and ``l`` are lists when the file covers several values (the STLC scans). ``NT`` is the total number of TFs
    (cognate + noncognate + repressors), ``delta`` stays a string (``"4"``, ``"1e7"``) because it appears in names and commands as written."""
    p, columns = read_header(path)
    if "model" not in p:
        raise ValueError(f"{path}: not a scan file with a CRE_evo header")
    eps = [float(x) for x in p["eps"].split(",")]
    ls = [int(x) for x in p["l"].split(",")]
    partype = "ec" if "ec" in p else "eta"
    noncog, nrep = int(p["n_noncognate"]), int(p.get("n_repressors", 0))
    return dict(model=p["model"], homodimer=p["homodimer"] == "yes", npop=int(p["Npop"]), L=int(p.get("L", 256)),
                eps=eps[0] if len(eps) == 1 else eps, partype=partype, par=_num(p.get(partype, "1")), noncog=noncog, nrep=nrep,
                NT=noncog + 1 + nrep, alpha=float(p["alpha"]), delta=p["delta"], ns=int(p["NS"]),
                l=ls[0] if len(ls) == 1 else ls, columns=columns)


def load_scan(path):
    """(info, array) of a scan file."""
    return scan_info(path), np.loadtxt(path, ndmin=2)


def auto_tsim(log_time_mean, log_time_std, minimum=100.0):
    """Maximal simulated time for a grid point whose first-hit times are (log10) normally distributed with the given mean and std:
    4 standard deviations above the mean, at least `minimum` (units of 1/u)."""
    return max(minimum, float(10 ** (log_time_mean + 4 * log_time_std)))


def select_points(data, col, points="all"):
    """Rows of a scan table (`col`: column name -> index): ``points`` is "all", "best" (highest adaptation rate) or labels such as "309-311"."""
    if points in (None, "all"):
        return data
    if points == "best":
        return data[[int(np.nanargmax(data[:, col["log10_rate_mean"]]))]]
    wanted = set()
    for part in str(points).split(","):
        a, _, b = part.partition("-")
        wanted.update(range(int(a), int(b or a) + 1))
    keep = np.array([int(r[col["label"]]) in wanted for r in data])
    if not keep.any():
        raise ValueError(f"no grid point of the scan has a label in {points!r}")
    return data[keep]


def rows_from_scan(path, replicates=range(100), tsim=None, points="all"):
    """Rows of the parameter table (``creevo.params.COLUMNS``) that re-run the grid points of a scan file.

    The parameters come from the header and the grid points (eps, l, par, cmax, mu, label) from the rows; ``points`` selects them
    (``select_points``: all, the best one, or some labels). ``tsim=None`` chooses the maximal simulated time per grid point with
    `auto_tsim`. Returns (rows, info)."""
    info, data = load_scan(path)
    col = {c: i for i, c in enumerate(info["columns"])}
    data = select_points(data, col, points)
    p, _ = read_header(path)
    cmax_fixed = float(p["cmax"]) if "cmax" in p else None
    par_fixed = info["par"] if info["partype"] in p else 1
    thr = fit_level(info["alpha"])
    rows = []
    for r in data:
        eps, l = r[col["eps"]], int(r[col["l"]])
        par = r[col[info["partype"]]] if info["partype"] in col else par_fixed
        cmax = r[col["cmax"]] if "cmax" in col else cmax_fixed
        T = tsim if tsim is not None else auto_tsim(r[col["log10_time_mean"]], r[col["log10_time_std"]])
        for j in replicates:
            rows.append([eps, l, par, cmax, r[col["mu"]], j, int(r[col["label"]]), info["alpha"], info["npop"], T, thr, info["NT"]])
    return rows, info
