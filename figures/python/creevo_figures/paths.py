"""Where things live in the checkout (so that notebooks never contain absolute paths).

figures/data/plotting_data/<project>/   processed results that the notebooks load (shipped)
figures/cache/                          things the notebooks compute once (re-simulated optima, random-CRE samples, ...; ignored by git)
figures/output/<notebook>/              the figures the notebooks write (ignored by git)

<project> is one of smooth_threshold, stlc, cooperativity, repression_smooth, repression_stlc (see figures/data/README.md for the
names these folders had in the original project).
"""
import os
from pathlib import Path

from creevo.paths import BUILD_DIR, SIMULATOR_DIR, SRC_DIR  # noqa: F401  (re-exported: the C programs live in the simulator part)

# `figures/` is two levels above this file (use `pip install -e figures` or run from the checkout). If the package was installed somewhere
# else (plain `pip install figures/`), set CREEVO_ROOT to the root of the checkout (the folder that holds simulator/ and figures/).
_ROOT = os.environ.get("CREEVO_ROOT")
FIGURES_DIR = Path(_ROOT) / "figures" if _ROOT else Path(__file__).resolve().parents[2]

PLOTTING_DATA = FIGURES_DIR / "data" / "plotting_data"
CACHE_DIR = FIGURES_DIR / "cache"
OUTPUT_DIR = FIGURES_DIR / "output"


def plotting_data(project):
    """Folder with the processed results of one project, as a string ending in '/'.

    `project` is one of smooth_threshold, cooperativity, stlc, repression_smooth, repression_stlc.
    """
    p = PLOTTING_DATA / project
    if not p.is_dir():
        raise FileNotFoundError(f"{p} not found; known projects: " + ", ".join(sorted(q.name for q in PLOTTING_DATA.iterdir())))
    return str(p) + "/"


def cache_path(*parts):
    """Folder for results that the notebooks compute once (e.g. binding-site statistics at the optima).
    Created on demand; ignored by git."""
    p = CACHE_DIR.joinpath(*parts)
    p.mkdir(parents=True, exist_ok=True)
    return p


def figure_dir(name):
    """Folder the notebooks write their figures to: figures/output/<name>/ (ignored by git)."""
    p = OUTPUT_DIR / name
    p.mkdir(parents=True, exist_ok=True)
    return p
