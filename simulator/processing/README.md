# From raw simulation output to the processed tables

A scan produces one run folder per grid point; the figure notebooks read **processed** tables (`to_1e-5_*.dat`, one row per grid point) from
`../figures/data/plotting_data/`. This folder documents and provides the step in between. Nothing here is needed to redraw the figures.

```
parameter table (one line = one run, line number = seed)      workflows/make_param_table.py, data/table_recipes.json
        │  workflows/run_local.py  or  slurm_array.sbatch
        ▼
raw runs   data_out/<run>/eps<EPS>_l<L>_label<LABEL>/{fitness,gene_exp,selection,sequences}/out_*<j>.dat
        │  python -m creevo.organize           (first time with fitness >= threshold in every replicate -> mean log10 time, rate)
        ▼
scan table   to_1e-5_*.dat      eps l par cmax mu <log10 t> std <log10 rate> std N N/NS label        (STLC: eps l mu <logt> std <rate> std N succ label)
```

What the figure side does with these tables (re-simulating optima, information measures) is described in `../figures/docs/analysis_pipeline.md`.

## Raw runs → scan table

```bash
python -m creevo.organize --runs data_out/<run> --table data/input_tables/<project>/<label table>.dat \
    --alpha 1 --ns 100 --out my_scan.dat              # add --stlc for the short STLC row format
python processing/compare_scan.py my_scan.dat ../figures/data/plotting_data/<project>/<shipped scan>.dat   # row-by-row check
```

* `--table` is the label table of the scan (one line per grid point). The time of a replicate is the first time with fitness above
  `fit_level(alpha)` (`creevo.params.FITLEVEL`: 0.99 for α = 1); 1e-5 is added before taking the logarithm (hit at t = 0), and
  grid points with no successful replicate are dropped (`--keep-nan` keeps them).
* The shipped scans were made by the original notebooks (`organize_output*.ipynb`) with the same rules; `organize` reproduces the
  shipped rows exactly where the same runs are used (checked on the δ = 1 scan, see `docs/verification.md`).
* The big parameter tables are rebuilt from the label tables and replicate lists in `data/table_recipes.json`
  (`creevo.tables`), so that seed numbers (= line numbers) agree with the original runs.
* `compare_scan.py` compares two scan tables row by row and reports differences in units of the standard error; it is how statistically reproduced
  scans (STLC) are checked.
