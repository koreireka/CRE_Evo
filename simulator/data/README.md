# simulator/data/

* `input_tables/<project>/` - the **label tables** of the paper's scans: one line per grid point (`eps l par cmax mu label ...`; the delta scans have
  a further column), selected from the author's `inputs/` folders. A label table is what the processed scan tables refer to (the `label` column).
* `table_recipes.json` - for every shipped label table, how the **big table** of the original project (one line per simulation = label table ×
  replicates) was obtained: replicate range, position of the inserted index column, and the stopping fitness (`fitLevel`, a function of alpha) of each
  big table derived from it. `workflows/expand_param_table.py` rebuilds 70 of the original big tables from these two files byte for byte; the recipe
  of `smooth_threshold/..._l6_delta1e7_eta1.dat` carries a `note` (the archived big table of that name lists an older grid, so the rebuilt table
  is not identical to the archived one).

The big tables themselves are **not** stored (288 MB).

## Project folders

The folders carry the names of the five parts of the paper; the original project used different names, which still appear in the provenance
columns of `../figures/docs/provenance/data_manifest.csv` and `notebook_inventory.csv`:

| folder here | name in the original project |
|---|---|
| `smooth_threshold` | `no_cooperativity_model` |
| `stlc` | `limit_cooperativity_model` |
| `cooperativity` | `cooperativity_model` |
| `repression_smooth` | `smoothThr_repressor` |
| `repression_stlc` | `STLC_with_repressor` (no label tables shipped; processed results only, in `figures/`) |

The names of the files inside the folders are unchanged: `creevo` and `creevo_figures` read parameters (eps, l, N, alpha, delta, ...) from them.
