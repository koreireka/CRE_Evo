"""creevo_figures: analysis code behind the figure notebooks (the `figures/` part of the repository).

paths      where data, caches and figure output live
plotting   matplotlib styles and small plotting helpers
bs         binding-site (mismatch) statistics of evolved and random CREs
optimum    optimum of a scan; re-simulates its grid point and returns the evolved CREs
stlc       STLC-limit analysis: random-CRE information curves, grid points, site scans
neutral    random-CRE ensembles (C sampler) and the fitness distribution from them
selection  selection strength of fixed mutations (Fig. S1)

The simulation side (parameter tables, running and building the C program) is the package `creevo` in `simulator/`.
"""

__version__ = "0.2.0"
