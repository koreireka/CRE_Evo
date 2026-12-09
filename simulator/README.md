# Simulator

Everything needed to run the evolution simulations of the paper and to turn their output into tables: the C simulator, parameter tables with
launchers for a workstation or a SLURM cluster, and the post-processing. It does not depend on the `figures/` part of the repository.

A simulation evolves **one cis-regulatory element (CRE)** under selection for a target gene-expression pattern (ON in one environment, OFF in
the other) and records the fitness, expression and sequence at every fixed mutation. One *replicate* is one run; a *grid point* of a parameter
scan is 100 replicates with the same parameters, different random start sequences and seeds. The model is described in `src/README.md`.

```
simulator/
  src/                 the C program (one source for all model variants) and two helper programs        src/README.md
  workflows/           parameter tables -> runs, on this machine or as a SLURM array                       workflows/README.md
  processing/          raw run folders -> the processed scan tables (`to_1e-5_*.dat`)                      processing/README.md
  python/creevo/       the Python package behind workflows/ and processing/ (parameter tables, runner, organize)
  data/                label tables of the scans of the paper and the recipes that expand them             data/README.md
  tests/               regression test against checksums of the original programs
  docs/verification.md what was checked, and how
  CHANGES_FROM_ORIGINAL.md   what was done to the original code
```

## Quick start

Everything below is run from `simulator/`. Needs `make` and a C compiler (gcc or clang); Python is only needed for the launcher.

```bash
make -C src MODEL=activation LC=6 NT=9           # build: monomer binding, motif length 6, 1 cognate + 8 noncognate TFs
make -C src tools                                # helper programs (start-sequence generator, random-sequence sampler)

# 3 random start CREs, then one replicate (the optimum of the smooth-threshold map of Fig. 5: eps = 3, mu = 1.41, cmax = 3.22)
src/build/generate_start_sequences 6 256 9 inputs/start_l6_NT9 --count 3
src/build/grn_activation_LC6_LX256_NT9  100 1 100 4 3 1.41 1 3.22 2 0.99 0 1  out inputs/start_l6_NT9
```

The arguments are `T alpha Npop delta eps mu eta cmax R fitLevel index seed outdir seqdir` (table in `src/README.md`). This run takes about a second
and stops at the first time the fitness reaches 0.99; `out/fitness/out_fitness0.dat` holds time and fitness at every fixation, `out/gene_exp/`
the expression in the two environments, `out/sequences/` the sequences.

## Running a scan

A scan is a **parameter table** with one line per simulation; the line number is the random seed. `workflows/` writes such tables, runs them
locally or as a SLURM array and keeps the run folders in the layout that `python -m creevo.organize` reads:

```bash
pip install -e .                                 # the package `creevo` (from simulator/); or set PYTHONPATH=python
src/build/generate_start_sequences 6 256 9 inputs/initialSequences_l6_L256_xtalkingTFs8     # 100 start sequences (the launcher's default folder name)
workflows/make_param_table.py --out tables/smooth_l6.dat --eps 3 --l 6 --par 1 --nt 9 --alpha 1 --npop 100 --tsim 100 \
    --mu logspace:-0.3:1:30 --cmax logspace:-1.5:1.75:35
workflows/run_local.py --params tables/smooth_l6.dat --model activation --delta 4 -j 8 --skip-existing
python -m creevo.organize --runs data_out/<run> --table <label table> --alpha 1 --out scan.dat
```

Details, the SLURM variant and the other models (synergy, repressor, homodimers) are in `workflows/README.md` and `processing/README.md`.

## The scans of the paper

`data/input_tables/` holds the small *label tables* (one line per grid point) of the paper's scans, grouped by project folder, and
`data/table_recipes.json` the recipes that turn them into the big tables (label table × replicates) that the original runs used. 70 of the original
big tables are rebuilt byte for byte (one recipe, marked by a `note`, rebuilds a table whose archived version lists an older grid), so the
simulations of a scan can be started again with the original seeds:

```bash
workflows/expand_param_table.py --help
```

| project folder | what it holds | formerly |
|---|---|---|
| `smooth_threshold` | smooth (δ = 4) and sharp-threshold GP maps, scans over ε, ℓ, n, α, N, δ (Figs. 4, 5, SI) | `no_cooperativity_model` |
| `stlc` | the sharp-threshold, low-concentration limit (Figs. 1–3, S2, S3) | `limit_cooperativity_model` |
| `cooperativity` | synergy (η) and homodimer (E_c) scans (Fig. 6, S9–S12) | `cooperativity_model` |
| `repression_smooth` | one repressor, smooth GP map (S14, F12) | `smoothThr_repressor` |
| `repression_stlc` | one repressor, STLC limit (S13) | `STLC_with_repressor` |

The processed results of these scans (the `to_1e-5_*.dat` tables) are shipped with the figure notebooks (`../figures/data/plotting_data/`); raw
output is not shipped (hundreds of GB).

## Tests

```bash
tests/run_regression.sh          # builds every model, runs short fixed-seed simulations, compares all output files with tests/golden.md5
```

The checksums were produced by the original programs on Linux/glibc, so the test passes only if the new code reproduces them byte for byte.
On other systems `rand()`, `drand48()`, `exp()` and `pow()` differ and trajectories (not statistics) can differ.

## Where to read on

* `src/README.md`: the model as implemented, build switches, command line, output files.
* `CHANGES_FROM_ORIGINAL.md`: what was merged, what changed (little), what is new.
* `docs/verification.md`: the checks behind "identical to the original".
