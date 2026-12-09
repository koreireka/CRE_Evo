"""Plot helpers shared by the figure notebooks."""
import shutil
from importlib import resources

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

_USETEX = False


def have_latex():
    """True if matplotlib can render text with LaTeX here (latex + dvipng + ghostscript)."""
    return all(shutil.which(x) for x in ("latex", "dvipng", "gs"))


def use_style(name="scientific", usetex=None):
    """Activate one of the packaged style sheets (`scientific` or `scientific_small`).

    The paper figures were made with LaTeX text rendering. With `usetex=None` LaTeX is used when it is
    installed and otherwise matplotlib's own math rendering (same layout, slightly different font).
    Use `T()` for strings that contain LaTeX-only commands such as `\\%`.
    """
    global _USETEX
    path = resources.files("creevo_figures").joinpath("styles", f"{name}.mplstyle")
    with resources.as_file(path) as p:
        plt.style.use(str(p))
    _USETEX = have_latex() if usetex is None else bool(usetex)
    matplotlib.rcParams["text.usetex"] = _USETEX
    if not _USETEX:
        # Computer Modern Sans ships with matplotlib (cmss10), is as narrow as the LaTeX font of the paper
        # figures and keeps label widths about the same; Greek letters and math come from Computer Modern.
        rc = matplotlib.rcParams
        rc["font.family"] = "sans-serif"
        rc["font.sans-serif"] = ["cmss10", "DejaVu Sans"]
        rc["mathtext.fontset"] = "custom"
        rc["mathtext.rm"] = "cmss10"
        rc["mathtext.it"] = "cmss10"
        rc["mathtext.bf"] = "cmss10"
        rc["mathtext.sf"] = "cmss10"
        rc["mathtext.fallback"] = "cm"
        rc["axes.unicode_minus"] = False        # cmss10 has no Unicode minus sign
        rc["text.latex.preamble"] = ""
    return _USETEX


def T(text):
    """Make a label that was written for LaTeX also valid without LaTeX (`\\%`, `\\#`, `\\{`, `\\text`).

    Outside `$...$` the backslash of `\\%`, `\\#`, `\\{`, `\\}` is dropped; inside math, matplotlib's math text
    understands them as they are. `\\text{` and `\\texttt{` become `\\mathrm{` (math text has no `\\text`).
    """
    if _USETEX:
        return text
    parts = text.split("$")            # even parts: plain text, odd parts: math
    for i in range(0, len(parts), 2):
        parts[i] = parts[i].replace("\\%", "%").replace("\\#", "#").replace("\\{", "{").replace("\\}", "}")
    return "$".join(parts).replace("\\texttt{", "\\mathrm{").replace("\\text{", "\\mathrm{")


def colorFader(c1, c2, mix=0):
    """Linear interpolation from colour c1 (mix=0) to c2 (mix=1)."""
    c1 = np.array(matplotlib.colors.to_rgb(c1))
    c2 = np.array(matplotlib.colors.to_rgb(c2))
    return matplotlib.colors.to_hex((1 - mix) * c1 + mix * c2)


def binding_site_cmap(n=6):
    """Colour map for the match of a binding site to the consensus: blue = perfect match, grey = mismatch."""
    from matplotlib.colors import ListedColormap
    blues = [colorFader("#0064c2", "white", i / n) for i in range(n)]
    greys = [colorFader("#dedede", "white", i / n) for i in range(n)]
    return ListedColormap(blues[:-1] + greys)


def calc_markersize_verts(desired_extent, original_scan_extent, original_nx, original_ny,
                          figHeight=3, figWidth=3, y_margin=0.25, x_margin=0.25, y_span=0.7, x_span=0.7):
    """Marker size and square marker shape that tile a scan grid exactly, for the (mu, cmax) rate maps.

    desired_extent / original_scan_extent = [mu min, mu max, cmax min, cmax max] (log10) of the plotted
    window / of the simulated grid; original_nx, original_ny = number of grid points.
    Returns (marker_size, verts, [xmin, xmax, ymin, ymax] to use as axis limits).
    """
    oxmin, oxmax, oymin, oymax = original_scan_extent
    xmin, xmax, ymin, ymax = desired_extent

    dy = (oymax - oymin) / (original_ny - 1)
    dx = (oxmax - oxmin) / (original_nx - 1)

    new_ny = (ymax - ymin) / dy + 1
    new_nx = (xmax - xmin) / dx + 1

    fig_ppi = 72
    size_x = x_span * figWidth * fig_ppi / new_nx
    size_y = y_span * figHeight * fig_ppi / new_ny
    marker_size = size_x ** 2 if size_x > size_y else size_y ** 2  # the longer edge sets the size

    y = 1
    x = y / size_y * size_x
    verts = [(-x, -y), (-x, y), (x, y), (x, -y), (-x, -y)]
    return marker_size, verts, [xmin - dx / 2, xmax + dx / 2, ymin - dy / 2, ymax + dy / 2]


# Columns of the processed scan tables  to_1e-5_*.dat  (one row per (cmax, mu) grid point)
SCAN_COLUMNS = ["eps", "l", "par", "cmax", "mu", "log_time", "log_time_std", "log_rate", "log_rate_std",
                "sample_size", "success_rate", "label"]


def optimum(scan):
    """Grid point with the fastest adaptation: (row index, row). `scan` = array loaded from a to_1e-5_* file."""
    idx = int(np.nanargmax(scan[:, 7]))
    return idx, scan[idx]


def rate_at_optimum(scan):
    """(rate, standard error of the mean) of log10 adaptation rate at the optimum, as in the paper's bar plots."""
    idx = int(np.nanargmax(scan[:, 7]))
    return scan[idx, 7], scan[idx, 8] / np.sqrt(scan[idx, 9])
