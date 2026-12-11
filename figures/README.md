# Figures

One notebook per figure of the paper and its supplement, the processed data they plot, and the analysis code behind them. Numbering follows the
preprint (main figures 1-6) and the SI of the resubmission (S1-S14, in-text figures F1-F13). Every notebook runs top to bottom and writes its panels
to `output/<notebook>/`.

```
figures/
  notebooks/main/        Figs. 1-6
  notebooks/si/          S1-S14 and the four notebooks of the in-text SI figures (F1-F13)
  data/<project>/        processed scans and information tables the notebooks load (shipped, ~4 MB)         data/README.md
  python/creevo_figures/ analysis code: re-simulating optima, binding-site statistics, information, plotting helpers
  figures.yaml           index: figures, data, what each notebook computes, run times
  run_figures.py         run notebooks from the command line (`--list`, `--main`, `--si`, `fig04 figS12`, ...)
  cache/  output/        created on use (re-simulated optima, random-CRE samples; figures); not tracked by git
```

The figures depend on the simulator (`../simulator/`): panels that need evolved sequences or random-sequence statistics re-create them with the C
programs (compiled on demand, `make` and a C compiler needed). The simulator does not depend on the figures.

## Quick start

```bash
conda env create -f environment.yml && conda activate creevo     # from the repository root; or: pip install -e ./simulator -e "./figures[notebooks]"
cd figures
python run_figures.py --list                                      # what there is and how long a first run takes
python run_figures.py fig04                                       # run one notebook (several ids are fine); figures go to output/fig04/
jupyter lab notebooks/                                            # or open the notebooks yourself
```

Each notebook starts with a setup cell that finds the packages `creevo` and `creevo_figures` (installed, or the copies in this checkout) and loads the
processed data from `data/`. For a plain `pip install` (not editable), set `CREEVO_ROOT` to the root of the checkout so that the data
is found. LaTeX is *not* required: without it the notebooks use matplotlib's own math rendering (same layout, slightly different font; use
`creevo_figures.plotting.T()` for strings with LaTeX-only commands). If LaTeX is installed it is used automatically (`use_style(..., usetex=True/False)` overrides).

## Notebooks

| notebook | figure(s) | computes in the notebook |
|---|---|---|
| `main/fig01_model` | Fig. 1 | example trajectories and evolved CREs of one STLC grid point |
| `main/fig02_stlc` | Fig. 2 | trajectories, evolved CREs and site structure over μ (STLC) |
| `main/fig03_information_theory` | Fig. 3 | information D(μ) from 10⁷ random CREs, evolved sites |
| `main/fig04_beyond_stlc` | Fig. 4 | optimum of eight smooth-threshold scans (ℓ, n, ε) |
| `main/fig05_information` | Fig. 5 | D_mm and D_fit of the adapted CREs vs random sequences |
| `main/fig06_cooperativity` | Fig. 6 | optima with synergy and homodimer cooperativity |
| `si/figS01_selection_strength` | S1 | selection strength of fixed mutations; **needs `selection_stats_*.npz`** (not shipped; made with `python -m creevo_figures.selection`, see below) |
| `si/figS02_stlc_without_crosstalk` | S2 | STLC control with n = 0 |
| `si/figS03_stlc_eps_l_scan` | S3 | STLC over ε and ℓ: information, site structure |
| `si/figS04_S05_smooth_gp_maps` | S4, S5 | smooth GP maps, ℓ × n × ε |
| `si/figS06_S07_information_measures` | S6, S7 | information measures vs adaptation rate |
| `si/figS08_delta_alpha_dependence` | S8 | N·α and δ dependence |
| `si/figS09_S10_cooperative_gp_maps` | S9, S10 | monomer, synergy, homo- and heterodimer GP maps |
| `si/figS11_synergy_eta_scan` | S11 | synergy strength scan |
| `si/figS12_homodimer_full_model` | S12 | homodimer E_c scan, full dimer model |
| `si/figS13_repression_stlc` | S13 | repression in the STLC limit (information, rates, sites) |
| `si/figS14_repression_smooth` | S14 | repression on smooth GP maps |
| `si/si_text_stlc` | F1, F3, F4, F5 | STLC supporting text |
| `si/si_text_smooth` | F6, F7 | smooth-threshold supporting text |
| `si/si_text_delta` | F8–F11 | steepness δ of the GP map; D_fit for other δ |
| `si/si_text_repression` | F12, F13 | multiple optima with repression |

S9 and S10 share their data and one notebook, as do S4/S5 and S6/S7. F2 (fitness-level information, weighted vs substitution distribution and bin dependence) has no
notebook yet; F10 (D_fit for different δ) is in `si/si_text_delta`.

Notebooks with simulations have a configuration block (`FULL`, `NS`, `NTRAJ`, ...): the default is a quick version (fewer replicates);
`FULL = True` uses the replicate numbers of the paper (3-5 times more simulations).

Naming: `NS`, `NS_B`, ... (`ns=` in the functions) is a number of **replicates**, as in `NS100` of the data file names; `nrep` is the number of **repressors**, as `NREP` in the simulator.

### Run times

Measured with the quick defaults on two (shared) cores and an empty `cache/`; afterwards the random-sequence samples and re-simulated grid points are cached.

| notebooks | time |
|---|---|
| Figs. 4-6, S4-S12, S14, F6-F10, F12-F13 (smooth-threshold family) | seconds once the optima are cached; the first run re-simulates each optimum (100 replicates; ~2 min for a slow grid point) |
| S13 (1e6 random CREs per information curve) | about 1-2 minutes |
| S2 | about 6 minutes |
| S3 | about 2 minutes after Fig. 3 (shared cache); about 20 minutes from scratch (1e7 random CREs, several (n, ℓ, ε)) |
| Fig. 1, Fig. 2 | about 15-30 minutes (STLC trajectories, 300 evolved CREs per threshold; Fig. 2 shares results with Fig. 1) |
| Fig. 3 (information over n = 1..19 and over (ε, ℓ)) | about 25 minutes |
| `si_text_stlc` | the F5 panel re-simulates 12 grid points of the sharp-threshold scan with 20 replicates each (`NS_GRID`); the slow grid points (small μ) take 10 minutes or more each, so allow a few hours, results are cached; the other panels take minutes |
| `figS01` | needs the selection statistics first (see above) |

## Three levels of reproduction

1. **Plot from the shipped tables** (`data/`, ≈4 MB): run the notebooks. This is what the scan-level panels do (landscapes over (μ, c_max), rates, D tables).
2. **Re-simulate selected points** with `creevo_figures.optimum` / `creevo_figures.stlc` (results are cached in `cache/`). The panels that show what the evolved
   CREs look like (binding-site statistics, mismatch information, trajectories) are computed from new simulations of the optimum of a scan:
   `optimum_mismatches(scan)` reads the model and parameters from the scan file's header, runs the 100 replicates of the optimal grid point from freshly drawn start
   sequences, **checks them against the shipped row** (mean log10 time within four standard errors, standard deviation within 40 %) and returns the mismatch counts
   at the first time the fitness threshold is reached. A re-run is a new sample of the same stochastic process, so the figures agree with the paper's up to sampling noise.
   * Random-sequence statistics (D(μ), neutral fitness distributions) come from `creevo_figures.neutral` / `creevo_figures.stlc.info_curve` (C sampler
     `simulator/src/tools/neutral_sampler.c`; 10⁶-10⁸ random CREs, a minute per 10⁷ on two cores). Every random CRE gets its own random TF motifs, as in the
     simulations; a single fixed motif set biases rare-event statistics.
3. **Full scans from scratch**: `../simulator/README.md` ("Running a scan", "Re-running a shipped scan": parameter table → `run_local.py` / SLURM array →
   `workflows/collect_scan.py` → a scan file in the format of `data/`). A full scan is a cluster job (grid points × 100 replicates; a slow smooth-threshold grid point
   takes about 2 minutes on 2 cores, and there are hundreds of grid points per scan).

## Selection strength (Fig. S1) and information tables

* Selection strength N·s of the fixed mutations: `python -m creevo_figures.selection from-runs <scan> --run-dir <runs>` (existing fitness files of a scan)
  or `python -m creevo_figures.selection regenerate <scan>` (re-runs the grid points, keeps only the small statistics table, which `figS01` reads). Fixation events only;
  `SAVE_ALL_SELECTION` (every proposed mutation) is an optional extra of the simulator, not needed for S1.
* Mismatch-based and fitness-based information of the adapted CREs (D_mm, D_fit; Fig. 5, S6, S7, F10): `creevo_figures.optimum.optimum_mismatches` (adapted
  CREs) and `creevo_figures.neutral.neutral_rho` (random CREs); the binning is in the notebooks `fig05_information` and `figS06_S07_information_measures`.
  The curves D(μ) of Figs. 3, S3, S13 come from `creevo_figures.stlc.info_curve`.

## The package `creevo_figures`

| module | content |
|---|---|
| `paths` | where data, caches and figure output live (`data_dir`, `cache_path`, `figure_dir`) |
| `optimum` | `optimum_mismatches`, `grid_mismatches`, `stationary_fitness`, `reproduce_grid_point`: re-run a scan's optimum / any grid point and return the evolved CREs (or the stationary fitness) |
| `stlc` | STLC grid points, trajectories, information curves D(μ) (with repressors), significant-site statistics |
| `neutral` | random-sequence sampler wrapper: occupancy, binding, expression and fitness of 10⁷-10⁸ random CREs |
| `selection` | selection strength N·s of fixed mutations (Fig. S1) |
| `bs`, `plotting` | binding-site statistics and plotting helpers, style sheets (`scientific`, `scientific_small`) |

It uses the package `creevo` of the simulator part (`params`, `scans`, `runner`) to read scan files and to run the simulator.

## Notes

* "Time" is in units of 1/u (u: mutation rate); the adaptation rate is −log10 of it; the shipped scans add 1e-5 before taking the logarithm (`data/README.md`).
* The runs stop at the first fitness ≥ 0.99 (α = 1; `creevo.params.fit_level` gives the other values) unless a figure needs the whole trajectory (STLC trajectories run to T = 80).
* The simulator uses `rand()`/`drand48()` and libm `exp`/`pow`: on other systems than Linux/glibc a seed gives other trajectories of the same process; all comparisons here are statistical.
