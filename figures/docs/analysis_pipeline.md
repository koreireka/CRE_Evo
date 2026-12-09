# From the simulator to the figures

The notebooks read **processed** tables from `data/plotting_data/` (one row per grid point of a scan, shipped, ~6 MB). For the panels that
need more than the rows of a scan - the evolved sequences at an optimum, trajectories, information of random sequences - they re-create the data
with the C simulator of `simulator/`, and cache the (small) results in `cache/`. This page says how.

```
simulator/  parameter tables ──► run_local / SLURM ──► raw runs ──► creevo.organize ──► scan tables   (the part that was run on the cluster)
                                                                                           │ shipped: figures/data/plotting_data/
figures/    scan table ──► creevo_figures.optimum / .stlc: find label table + seeds, re-run the grid point (100 replicates, minutes)
            ──► evolved CREs ──► mismatch / binding-site statistics (creevo_figures.bs) ──► notebook
            random CREs (simulator/src/tools/neutral_sampler) ──► creevo_figures.neutral / .stlc.info_curve ──► D(mu), neutral fitness
```

## Re-simulating instead of storing

Raw runs are several GB per scan. `creevo_figures.optimum.optimum_mismatches(scan)` and `creevo_figures.stlc.grid_point(...)` regenerate the runs of
one grid point (about 100 replicates, minutes) and return the evolved sequences' mismatch counts; everything the structure panels need (Figs. 2, 3, 5;
S2-S8, S13, S14) is computed from them on demand and cached in `figures/cache/`. How exactly each scan is reproduced (bit for bit, or statistically)
is in `verification.md`.

## Information measures

* `tools/information_tables.py`: D* (minimum over thresholds of -log2 P[rho_ON > t, rho_OFF <= t]) for a grid of (n, l, eps), also with one
  repressor, from random CREs (`creevo_figures.stlc.info_curve`). The curves D(mu) of Fig. 3, S3, S13 come from the same function.
* Mismatch-based and fitness-based information of the adapted CREs (D_mm, D_fit; Fig. 5, S6, S7, F10): `creevo_figures.optimum.optimum_mismatches`
  (adapted CREs) and `creevo_figures.neutral.neutral_rho` (random CREs, 10^7 samples) - see the notebooks `fig05_information` and
  `figS06_S07_information_measures` for the binning that is used.
* Selection strength N*s of the fixed mutations (Fig. S1): `python -m creevo_figures.selection from-runs <scan> --run-dir <runs>` (existing fitness
  files) or `python -m creevo_figures.selection regenerate <scan>` (re-runs the grid points, keeps only the small statistics table). Fixation events
  only; `SAVE_ALL_SELECTION` (every proposed mutation) is an optional extra of the simulator, not needed for S1.
