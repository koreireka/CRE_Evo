# Verification of the figure analysis

The figure notebooks re-create from the C simulator what the original project read from raw run folders and pickle files (`creevo_figures`).
This page records how well that reproduces the author's numbers. The checks of the simulator itself (byte-for-byte against the original
programs) are in `simulator/docs/verification.md`. Paths are relative to the repository root.

## Data that used to be read from raw run folders

Several figures read evolved sequences or fixation trajectories from the raw run folders of the cluster (hundreds of GB). The repository
re-creates them with the C simulator instead (`figures/python/creevo_figures/optimum.py`, `figures/python/creevo_figures/selection.py`); a grid point is 100 replicates.

**Binding sites at the optimum (Fig 6, S9-S12): exact.** `optimum_mismatches(scan)` takes the optimum row of a shipped scan file, finds
the label table, recipe and compile flags under which a re-run reproduces that row, and then analyses the sequences at the first time the
fitness threshold is reached. All 28 optima (monomer eta = 1 for l = 6 and 12, synergy eta = 1...8, homo- and heterodimer, approximate
and full model, Ec = 0 ... -8) reproduce the shipped mean and standard deviation of log10(time) to 8 digits, so these are the author's
runs, not just similar ones. Two things were needed to get there: some `dimer_approx` scenarios were run with the old `seed - ec`
(`-DLEGACY_SEED_MINUS_EC`, found by trying both), and the `homoDimer ... full ... ec0` scan matches the table named `..._dimer_approx`.
Checks against the original figures: Fig 6 (rates, number of sites 37/91/77/92%, concentrations), S10 (number of sites 91/85/89/91/66/37/92/77%)
and S12 (86/90/75/77/38%) agree panel by panel. In the S12 panel the bar of Ec = 0 is 3.78 sites here and about 3.64 in the original
figure; the standard error of this number over 100 replicates is 0.10, so the original panel was probably made from another 100-replicate
sample of the same grid point.

Pitfalls found on the way: the original mismatch arrays were stored as int8, so `np.exp(eps*k)` overflowed in float16 for k >= 4 and changed
the l = 12 site counts (fixed: `bs.py` converts to int64); the monomer `numStrong` bookkeeping in `rho_values.py` was wrong but is not
plotted; one cell of the author's S12 notebook contained a corrupted string (`va='ceint(...)nter'`), replaced by `va='center'`.

**Selection strength of fixed mutations (S1).** `python -m creevo_figures.selection` turns the `fitness/out_fitness*.dat` files (one line per
fixation) into a per-replicate table of the statistics shown in S1. `from-runs` reads existing run folders (exact); `regenerate`
re-simulates the grid points and checks every one against the shipped scan row. For the alpha = 1 scan the re-runs reproduce the
shipped rows to 8 digits; for the alpha = 0.1 and alpha = 10 scans the archived tables do not reproduce the shipped rows bit-for-bit
(different random stream; none of the seed offsets or the `LEGACY_GENE_DRAW` switch recovers it), so `regenerate` accepts a re-run
that is statistically consistent with the row (mean of log10 time within 4 standard errors) and records which grid points were exact
(`reproduced_exactly` in the output file). Re-simulating a whole scan is expensive (about 2 minutes per slow grid point on 2 cores, 180-500
grid points per alpha): run it on a cluster, or use `from-runs` on the original output.

## Smooth-model optima (Fig. 4C, S4, S5)

The evolved CREs at the optimum of each smooth scan are obtained by re-simulating the optimal grid point (`creevo_figures.optimum`,
100 replicates, cached in `figures/cache/bs/`). Result of the check against the shipped `to_1e-5_*` rows (mean and std of log10 time, tol 1e-6):

| (n, l, eps) | delta | reproduced bit for bit |
|---|---|---|
| (8, 6, 3) | 4 and sharp (1e7) | yes (Fig. 4C; the sharp optimum sits at the corner c_max = mu = 0.01 of the grid) |
| (3, 6, 1.5), (8, 6, 2), (8, 12, 3) | 4 | yes |
| (3, 6, 3), (3, 12, 1.5), (3, 12, 3), (8, 12, 1.5) | 4 | no: statistically consistent re-run (mean within 4 standard errors, std within 40 %) |

For the second group the archived label tables give the right grid point but the replicates of the original runs were not recovered
(seed offsets and the legacy options of the simulator were tried; the cause was not identified). The binding-site statistics of S4/S5 change by
sampling error only (e.g. 56 % vs 55 %, 33 % vs 36 % of input from strong sites); the notebook prints which scans are affected.
The same applies to the alpha = 0.1 and alpha = 10 scans used for S1.

The label table `input_params_eps_l_eta_cmax_mu_label_l6_delta1e7_eta1.dat` (sharp threshold, 25 x 25 grid) is the one of the
scan; the archived big table of nearly the same name lists an older grid, so `simulator/data/table_recipes.json` rebuilds the big table from the label table
(this recipe carries a `note` and is not byte-identical to the archived file). `creevo_figures.optimum.parse_scan_name` accepts scan files without
`Npop` in the name (N = 100).

## Figure text rendering without LaTeX

The paper figures use LaTeX text. When LaTeX is not installed, `creevo_figures.plotting.use_style` falls back to matplotlib's own Computer Modern
Sans font (`cmss10`) with Computer Modern math, which has about the same width as the LaTeX font, so labels and legends sit where they do in the paper.
Glyph shapes differ slightly (math letters are serif italic); layouts were compared panel by panel against the original PNGs.

## Later additions (STLC, repression, delta, random-sequence sampler)

**Random-sequence sampler (`simulator/src/tools/neutral_sampler.c`, `creevo_figures.neutral`) replaces the large pickle files.** The pickles of the original
project held the regulatory inputs of 10^7-10^8 random CREs; the sampler draws uniform random CREs and returns, per CRE, the occupancy sums of the
cognate TF and of the noncognate TFs at c_max and c_min (4 float32 per CRE; with `NREP > 0` the repressors are split off, 6 float32), which is all
that is needed for D(mu), the neutral fitness distribution and the expression of random CREs for any (mu, delta, alpha). With one repressor
`rho_ON = cognate@cmax - repressor@cmin + noncognate@cmin` and `rho_OFF = cognate@cmin - repressor@cmax + noncognate@cmax`
(`stlc.rho_cloud(..., nrepress=1)`), and the information curve D(mu) is evaluated on a threshold grid that may include negative values
(`stlc.info_curve(..., nrepress=1, thr=...)`). Fig. S13 and F12/F13 are reproduced with it. 10^7 samples take about a minute on two cores; results are cached in `figures/cache/`.

**STLC scans: statistical, not bit-for-bit.** The simulator is the same (trajectories of the consolidated program were compared with the original
executable and are identical for identical inputs), but the archived start sequences of the l = 8 scans were not among the uploaded material, so
`creevo_figures.stlc` draws new ones with `generate_start_sequences`. A re-run of a grid point therefore agrees with the shipped row within sampling error
only; `simulator/processing/compare_scan.py` reports the z-scores. The same holds for the repression STLC scans (eps = 3, l = 8, n = 2, 3 noncognate TFs, one repressor).

**Smooth-threshold optima with a changed delta and the repression scans.** `si_text_delta.ipynb` prints which of its eight optima were
reproduced exactly: (l = 6, delta = 1) and (l = 6, 4), (l = 12, 4) bit for bit; (l = 6, 2), (l = 6, 3) statistically (a table was found, but its
replicates are not those of the shipped scan); (l = 12, 1), (l = 12, 2), (l = 12, 3) statistically from the scan row alone: the archived
label tables of the l = 12 delta scans list alpha = 0.1, 0.3, 3, 10 but not alpha = 1, so `optimum._rerun_from_scan_row` simulates the grid point
(eps, l, c_max, mu of the shipped row) with new random seeds and accepts it only if mean and std of log10(time) are consistent with the row
(mean within 4 standard errors, std within 40 %); `result.exact` is False for these. The optima of the smooth repression scans (S14, F12/F13)
reproduce bit for bit. Label tables of the delta scans have 11 or 13 columns (delta is the last one); `optimum.py` handles both formats, and when
no table lists the scan's delta it accepts a table of the same grid with another delta (the threshold width is passed on the command line).

**Fig. F8 / delta scans.** The captions of F8-F10 refer to alpha = 1; the state of the author's F8 notebook with panels a-c was alpha = 10.
`si_text_delta.ipynb` uses `ALPHA = 1` (the captions) and has an `ALPHA` switch for the alpha = 10 state of the original notebook.

## Random-sequence ensembles: one motif set per random CRE

The first version of the sampler used one fixed set of TF motifs for all random CREs. This is wrong in a way that matters for rare events:
the mismatch distribution of a *single* TF does not depend on its motif, but the joint distribution over the TFs does (windows of different TFs
overlap), and the simulations average over motif sets (every replicate starts from its own random motifs; the SI describes the neutral ensemble as
random TF motifs *and* random CRE). Two checks showed the effect:

* Fig. 5B (n = 8, l = 6, eps = 3, delta = 4, optimum c_max = 3.22, mu = 1.41): with a single motif set 1e8 random CREs gave 84 sequences in the
  top fitness bin; eight other motif sets gave 8-25 per 1e7 (mean ~15 vs 8.4). D_fit of the stationary adapted distribution (2.2e6 fixation events of 100
  replicates, `optimum.stationary_fitness`) against the neutral one came out as 18.5 bits (the shipped value is 17.8). With a new motif set for every CRE
  (`neutral_sampler ... -1`, now the default of `creevo_figures.neutral.neutral_rho`) it is **17.7 bits**.
* Sharp-threshold information D* (3e6 CREs, c_max = 0.1): across three fixed motif sets D* varied by up to 0.3 bits (n = 3, l = 8, eps = 2: 4.20, 4.25, 4.51;
  n = 1, l = 8, eps = 3: 2.11, 2.11, 2.23), while with per-CRE motifs it is stable (4.28, 4.29, 4.28; 2.14, 2.14, 2.13).

`neutral_rho(..., motif_seed=7)` still gives the old single-motif-set behaviour; caches of the old behaviour have a different file name
(`..._seed1_7.npy`) and the information-curve cache names carry `_pm_`, so nothing is mixed up. Figures that were produced before this change
(Fig. 3, S3, S13, F-figures with D(mu)) have to be re-executed; the paper's numbers are reproduced by the default now.

**Cheaper grid points.** `optimum.grid_mismatches(..., nreps=20)` simulates only the first 20 replicates of a grid point (same seeds as the first 20 of the
100) and is cached separately; it is used by the quick version of `si_text_stlc` (F5 heat map), where the slow grid points of the sharp-threshold scan
(small mu) dominate the cost. With `nreps` the first-hit statistics are not compared with the shipped row (the combination of label table and flags is the
one that reproduced the full grid point). `FULL = True` uses all 100.

**Motif ensemble of the start sequences vs. the sampler.** `generate_start_sequences` redraws a motif that agrees with an earlier one at four or more
positions; the sampler's default (`motif_seed=-1`) draws independent uniform motifs. The option `motif_seed=-2` applies the generator's rule: D* for
(n, l) = (3, 6), (3, 8), (3, 12), (8, 6) at eps = 3, c_max = 0.1 changes by at most 0.01 bits (2 x 3e6 CREs each), so the default was kept.
