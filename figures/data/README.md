# figures/data/

The **processed results** that the figure notebooks load: 126 small text files (4 MB), one folder per project. A *scan file* has one row per grid point of
a parameter scan (a pair of cmax and μ, or μ alone in the STLC limit) with the mean and standard deviation of the adaptation time over the replicates
(`NS`, usually 100) of that grid point; the other files hold information measures of the same scans. The raw runs behind them (hundreds of GB) are not shipped.

| folder | content | used in |
|---|---|---|
| `smooth_threshold` | smooth (δ = 4) and sharp-threshold GP maps: scans over ε, ℓ, n, α, N, δ; optima; mismatch and fitness information | Figs. 4, 5; S4-S8; F6-F11 |
| `stlc` | the sharp-threshold, low-concentration limit (cmax = 0.1): scans over μ for several ε, ℓ, α, n | Figs. 1-3; S2, S3; F1, F3-F5 |
| `cooperativity` | synergy (η) scans and homodimer / heterodimer (E_c) scans | Fig. 6; S9-S12 |
| `repression_smooth` | one repressor, smooth GP map | S14, F12, F13 |
| `repression_stlc` | one repressor, STLC limit | S13 |

## File names

The name says what the file holds and for which parameters; the same parameters are listed in the header of the file.

```
<kind>[_<model>]_Npop<N>_eps<ε>[_eta<η>|_ec<E_c>][_repr<k>]_noncog<n>_alpha<α>_delta<δ>_NS<ns>_l<ℓ>.dat
```

| token | meaning |
|---|---|
| `kind` | `rate` adaptation time and rate per grid point; `kl` mismatch information (KL divergence) of the evolved CREs; `info_grid` information D of random CREs on the (μ, cmax) grid; `*_optimum*` the same at the optimum of each scan (rows = scans; see the header for which); `dfit_optimum` fitness information D_fit; `rate_fine` a finer grid around the optimum; `*_delta_*` for several δ |
| `model` | none = monomer binding (`activation`), `stlc` (sharp threshold, low concentration), `repressor`, `homodimer_approx`, `homodimer_full`, `heterodimer_approx`, `heterodimer_full` (dimer model: approximate or full partition function) |
| `Npop`, `alpha` | population size N and selection strength α |
| `eps`, `l` | mismatch energy ε (k_BT) and motif length ℓ (`l6-12`: several ℓ in one file; `eps1.5-3` likewise) |
| `eta` / `ec` | synergy η, or dimer interaction energy E_c |
| `repr` | number of repressors |
| `noncog` | number of noncognate TFs (n) |
| `delta` | steepness δ of the expression function (`1e7`: sharp threshold; `1234`, `deltaDep`: several δ in one file) |
| `NS` | replicates per grid point |
| `lowhigh` | one row per scan: the optima of the eight scans (n = 3 or 8, low or high ε, ℓ = 6 or 12) |
| `steps10000` | tables of the δ sweeps (rows: the optimum of each scan for δ = 1, 2, 3, 4; the number belongs to the name of the sweep) |

## Format

Plain text, read by `numpy.loadtxt` (lines starting with `#` are skipped). Every file starts with a header that records what it is, the parameters of the scan and the
meaning of each column:

```
# CRE_evo: Scan over (cmax, mu): adaptation time and rate of one grid point per row.
# parameters:
#   model = activation
#   Npop = 100        eps = 3        eta = 1        n_noncognate = 8        n_repressors = 0
#   alpha = 1         delta = 4      NS = 100       l = 6                   L = 256
#   fitness_threshold = 0.99   (a replicate reaches it when its fitness first exceeds it)
# columns: eps l eta cmax mu log10_time_mean log10_time_std log10_rate_mean log10_rate_std n_reached success_rate label
#   log10_time_mean: mean over the replicates that reached the fitness threshold of log10(first time with fitness above the threshold + 1e-5) ...
```

(abridged; the files list one parameter per line.) The columns of a `rate_*` file:

| column | meaning |
|---|---|
| `eps l eta/ec cmax mu` | parameters of the grid point (STLC files have `eps l mu`; the optimum files start with `n_noncognate`) |
| `log10_time_mean`, `log10_time_std` | mean and standard deviation, over the replicates that reached the fitness threshold, of log10 of the time (units of 1/u, u = mutation rate; 1e-5 added) |
| `log10_rate_mean`, `log10_rate_std` | the same for log10 of the rate 1/(time + 1e-5): the *adaptation rate* of the paper is `log10_rate_mean` |
| `n_reached`, `success_rate` | replicates (of `NS`) that reached the threshold within the simulated time, and the fraction |
| `label` | index of the grid point within the scan |

`kl_*` files hold `KL_cognate`, `KL_noncognate` (information per window, in bits, of the evolved CREs against random sequence) instead of the time columns; `info_*` files `D`
(and `D_at_mu`, `D_at_threshold`, `D_min` at the optimum); `dfit_*` files `D_fit`. The header of each file defines its columns.

`creevo.scans.load_scan(path)` returns the table together with its header (parameters and column names); `creevo.scans.scan_info(path)` the parameters alone.

## Re-running a scan

The header holds everything needed to start the same scan again: `simulator/workflows/make_param_table.py --from-scan <file>` writes the parameter table of its grid points, the
simulator runs it, `simulator/workflows/collect_scan.py` makes a new scan file in this format, and `simulator/workflows/compare_scan.py` compares the two (`simulator/README.md`, "Re-running a
shipped scan"). A new run uses new random start sequences and seeds, so it agrees with these files statistically, not run by run.

## Not shipped

* `selection_stats_*.npz` (Fig. S1): made from the raw runs, `python -m creevo_figures.selection` (see `../README.md`).
* The raw runs and the large files of random-sequence statistics; the latter are regenerated by the C sampler `simulator/src/tools/neutral_sampler.c`.
