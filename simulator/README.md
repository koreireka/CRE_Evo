# Simulator

Everything needed to run the evolution simulations of the paper and to turn their output into tables: the C simulator, parameter tables with
launchers for a workstation or a SLURM cluster, and the post-processing. It does not depend on the `figures/` part of the repository.

A simulation evolves **one cis-regulatory element (CRE)** under selection for a target gene-expression pattern (ON in one environment, OFF in
the other) and records the fitness, expression and sequence at every fixed mutation. One *replicate* is one run; a *grid point* of a parameter
scan is 100 replicates with the same parameters, different random start sequences and seeds. The model is described in `src/README.md`.

```
simulator/
  src/               the C program (one source for all model variants) and two helper programs         src/README.md
  workflows/         make_param_table.py, run_local.py, run_task.py, slurm_array.sbatch, compare_scan.py
  python/creevo/     the Python package behind workflows/: params, scans, runner, organize, paths
  tests/             smoke_test.sh (10 s)
```

Needs `make`, a C compiler (gcc or clang) and Python with numpy. `pip install -e .` (from `simulator/`) installs the package `creevo`; the scripts
in `workflows/` also find it by themselves when run from the checkout. Everything below is run from `simulator/`. The folders `start/`, `tables/`,
`runs/` and `scans/` that the commands create are ignored by git.

## Quick start: one replicate

```bash
make -C src MODEL=activation LC=6 NT=9      # monomer binding, motif length 6, NT = 1 cognate + 8 noncognate TFs
make -C src tools                           # start-sequence generator and random-sequence sampler

src/build/generate_start_sequences 6 256 9 start/l6_L256_NT9 --count 3        # 3 random start CREs (l, CRE length, NT)
# the optimum of the smooth-threshold map of Fig. 5: eps = 3, mu = 1.41, cmax = 3.22
src/build/creevo_activation_l6_L256_NT9  100 1 100 4 3 1.41 1 3.22 2 0.99 0 1  out start/l6_L256_NT9
```

The arguments are `T alpha Npop delta eps mu eta cmax R fitLevel index seed outdir seqdir` (table in `src/README.md`). The run takes about a second and
stops at the first time the fitness reaches 0.99. `out/fitness/fitness_0.dat` holds time and fitness at every fixation, `out/expression/` the expression in the
two environments, `out/sequences/` the sequences; `out/params.txt` lists the parameters and the file formats.

## Running a scan

A scan is a **parameter table** with one row per simulation (12 columns, see `python/creevo/params.py`; the row number is the random seed). One grid
point is 100 rows with the same `label` and different `index` (the replicate, which selects the start sequence).

```bash
src/build/generate_start_sequences 6 256 9 start/l6_L256_NT9                  # 100 start sequences (the launcher's default folder)
workflows/make_param_table.py --out tables/smooth_l6.dat --eps 3 --l 6 --par 1 --nt 9 --alpha 1 --npop 100 --tsim 100 \
    --mu logspace:-0.3:1:30 --cmax logspace:-1.5:1.75:35                      # 30 x 35 grid, 100 replicates
workflows/run_local.py --params tables/smooth_l6.dat --model activation --delta 4 --build -j 8 --skip-existing     # this machine
sbatch --array=1-$(grep -vc '^#' tables/smooth_l6.dat)%500 workflows/slurm_array.sbatch \
    --params tables/smooth_l6.dat --model activation --delta 4                                                  # or a SLURM cluster
python -m creevo.organize --runs runs/Npop100_eta1_noncog8_alpha1_delta4 --table tables/smooth_l6.dat --delta 4 --out scans/smooth_l6.dat
```

`--band b,lower,upper` of `make_param_table.py` restricts a scan to a band around the ridge of optimal parameters (the "smart scans" of the paper). The runs go to
`runs/<run>/eps<EPS>_l<L>_label<LABEL>/` (`--run-name` changes `<run>`), and `creevo.organize` turns them into a **scan file**: one row per grid point
(`eps l par cmax mu`, mean and std of log10 of the first-hit time, of the rate, number of replicates that got there, fraction, label) with a header that records the
parameters of the scan. That is the format of the shipped data in `../figures/data/`.

| model | `--model` / build | `--par` is | notes |
|---|---|---|---|
| sharp threshold (`--delta 1e7`), smooth (`--delta 4`), synergy | `activation` | eta | |
| ... with a repressor | `activation`, `NREP=1` | eta | TF 1 acts as repressor; `--nrep 1` for the launcher |
| homodimer, approximate binding | `dimer_approx` | ec | start sequences with `--homodimer`; `--homodimer` for the launcher |
| heterodimer; Ec scans with the full partition function | `dimer_full` | ec | hetero: start sequences without `--homodimer` |

Optional outputs: `EXTRA="-DSAVE_RHO"` (regulatory input), `-DSAVE_FITNESS_ONLY`, `-DSAVE_FINAL_ONLY`, `-DSAVE_ALL_SELECTION` (see `src/README.md`); pass the same
string with `--extra` so that the launcher finds the executable. The stopping fitness depends on alpha (`creevo.params.fit_level`); `make_param_table.py --fitlevel 2` runs every
replicate to `tsim`.

## Re-running a shipped scan

A scan file carries its own parameters, so it also defines the grid of a re-run: `make_param_table.py --from-scan` reads the grid points and the parameters
(model, alpha, N, number of TFs, ...) from the file's header and writes the table, and prints the command that runs it:

```bash
workflows/make_param_table.py --from-scan ../figures/data/smooth_threshold/rate_Npop100_eps3_eta1_noncog8_alpha1_delta4_NS100_l6.dat --out tables/smooth_l6.dat
src/build/generate_start_sequences 6 256 9 start/l6_L256_NT9
workflows/run_local.py --params tables/smooth_l6.dat --model activation --delta 4 --build -j 8      # (the printed command)
python -m creevo.organize --runs runs/Npop100_eta1_noncog8_alpha1_delta4 --table tables/smooth_l6.dat --delta 4 --out scans/smooth_l6.dat
python workflows/compare_scan.py scans/smooth_l6.dat ../figures/data/smooth_threshold/rate_Npop100_eps3_eta1_noncog8_alpha1_delta4_NS100_l6.dat
```

A scan has hundreds of grid points (hours on a cluster, 100 replicates each); a single grid point takes about 2 minutes. The re-run is a **new sample of the same
stochastic process** (new start sequences and seeds), so it agrees with the shipped scan **statistically**: `compare_scan.py` lists the z-scores of the differences of the
mean log10 time per grid point (expected for two independent samples: mean about 0, rms about 1). The time limit per grid point is chosen from the shipped mean
first-hit time (`--tsim auto`).

## Tests

```bash
tests/smoke_test.sh     # builds every model, a seed gives the same output twice, table -> runs -> scan file -> table from a scan (10 s)
```

On other platforms than Linux/glibc `rand()`, `drand48()`, `exp()` and `pow()` differ: the trajectories of a seed differ, the statistics do not.
