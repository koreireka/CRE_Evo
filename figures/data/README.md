# figures/data/

`plotting_data/<project>/` - the **processed results** (`to_1e-5_*`, `KL_*`, `IT_*`, `limit_data_*`, ...) that the figure notebooks load: one row
per grid point of a scan, mean first-hit times, information tables. About 6 MB. They are regenerable from raw simulation runs
(`simulator/processing/README.md`) and are kept here so that the notebooks run without a cluster.

The scans of a project were made with the label tables of `simulator/data/input_tables/<project>/` (same project name).

| folder | holds | formerly |
|---|---|---|
| `smooth_threshold` | smooth and sharp-threshold GP maps: scans over ε, ℓ, n, α, N, δ (Figs. 4, 5, SI) | `no_cooperativity_model` |
| `stlc` | the sharp-threshold, low-concentration limit (Figs. 1-3, S2, S3) | `limit_cooperativity_model` |
| `cooperativity` | synergy (η) and homodimer (E_c) scans (Fig. 6, S9-S12) | `cooperativity_model` |
| `repression_smooth` | one repressor, smooth GP map (S14, F12) | `smoothThr_repressor` |
| `repression_stlc` | one repressor, STLC limit (S13) | `STLC_with_repressor` |

The names of the files inside the folders are unchanged (the code reads ε, ℓ, N, α, δ, ... from them).
`docs/provenance/data_manifest.csv` lists every file with its origin (`source_in_zip` = path in the author's archive, with the old folder name) and the
notebooks of the original project that loaded it; `docs/provenance/data_selection.md` explains how the selection was made and what is still missing.

## Edits to the author's processed tables

Two things were changed relative to the archive so that the files load with a plain `np.loadtxt`; no numbers were altered.

* `KL_coop_fromFirstHit_optimum_data_n_eps_..._delta1e7_NS100_lowhigh.dat` - the archived file had six extra rows
  (`steps=10`, `steps=100`) appended by the delta-sweep scripts; they belong to the `..._delta1234_..._steps*.dat` tables and
  made the file ragged (11 / 12 columns). Only the eight optimum rows (identical to the notebook's `.ipynb_checkpoints` copy) are kept.
* `...delta1e7_NS100_lowhigh-Copy1.dat` - an older sampling of the same eight optima (plus a convergence test); not read by any
  notebook, dropped.

## Not shipped

* `selection_stats_*.npz` (Fig. S1): made from the raw runs, see `docs/analysis_pipeline.md`.
* Raw runs and the large pickle files of random-sequence statistics (replaced by the sampler, `simulator/src/tools/neutral_sampler.c`).
