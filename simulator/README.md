# Simulator

Everything needed to run the evolution simulations of the paper and to turn their output into tables: the C simulator, parameter tables with
launchers for a workstation or a SLURM cluster, and the post-processing. It does not depend on the `figures/` part of the repository.

```
simulator/
  src/               the C program (one source for all model variants) and two helper programs    src/README.md
  workflows/         make_param_table.py, run_local.py, run_task.py, slurm_array.sbatch, collect_scan.py, compare_scan.py
  python/creevo/     the Python package behind workflows/: params, scans, runner, organize, paths
  tests/             smoke_test.sh (about 10 s)
```

Contents: [1 What is simulated](#1-what-is-simulated) · [2 Setup](#2-setup) · [3 Quick start: one replicate](#3-quick-start-one-replicate) ·
[4 Running a scan](#4-running-a-scan) · [5 Re-running a shipped scan](#5-re-running-a-shipped-scan) · [6 Tests](#6-tests)

## 1. What is simulated

A simulation evolves **one cis-regulatory element (CRE)** that has to switch a gene ON in one environment and OFF in the other. It records the
fitness, the expression and the sequence every time a mutation fixes. One run is a **replicate**; a **grid point** of a scan is 100 replicates with
the same parameters but different random start sequences and seeds.

### 1.1 The objects

* **CRE**: a random sequence of `L` = 256 letters (A, C, G, T). It is the only thing that mutates.
* **Transcription factors (TFs)**: `NT` TFs, each with a fixed motif of `ℓ` letters (motifs never mutate). Their roles:

  | TF | role | how many |
  |---|---|---|
  | 0 | **cognate activator**, the TF the CRE should respond to | 1 |
  | 1 … n_rep | **repressors** (optional, `NREP = n_rep`): bound like any TF, but their input counts negative | n_rep = 0, 1, 2, … |
  | n_rep+1 … NT−1 | **noncognate activators** ("crosstalk"): they bind the CRE by chance and activate | n = 0, 1, 2, … |

  The numbers n_rep and n are **independent**: repressors are added to the noncognate activators, they do not replace them. A model can have both (n_rep = 1 repressor and
  n = 8 noncognate activators, as in the shipped repression scans), only noncognate activators (n_rep = 0, the models without repression), or only repressors (n = 0).
  In total `NT = 1 + n_rep + n`. The scan files give `n_noncognate` (= n) and `n_repressors` (= n_rep) separately in their headers.
* **Two environments**, OFF and ON. In ON the cognate TF is at concentration `c_max` and all other TFs at `c_min = c_max · 10^-R`; in OFF it is the
  other way round. The target expression is 0 in OFF and 1 in ON.

### 1.2 Parameters

| symbol | meaning | set | typical |
|---|---|---|---|
| `L` (`LX`) | CRE length | build | 256 |
| `ℓ` (`LC`) | motif length | build | 6-12 |
| `NT`, `NREP` | number of TFs (all kinds), number of repressors among them | build | `NT = 9`, `NREP = 0` |
| `ε` (`eps`) | energy per mismatch (k_B T) | run | 3 |
| `c_max`, `R` | concentration of the high-concentration TFs, `log10(c_max / c_min)` | run | scanned, 2 |
| `μ` (`mu`) | threshold of the expression function | run | scanned |
| `δ` (`delta`) | steepness of the expression function | run | 4 (smooth), 1e7 (sharp) |
| `η` or `E_c` (`PAR`) | synergy exponent (activation models) or dimer interaction energy (dimer models) | run | `η = 1` (fixed) |
| `α` (`alpha`) | selection strength | run | 1 |
| `N` (`Npop`) | population size | run | 100 |
| `fitLevel`, `T` | stop when the fitness first reaches `fitLevel`, or at time `T` | run | 0.99 for `α = 1`, `T` large |

"Build" parameters are fixed when the program is compiled (they set array sizes), "run" parameters are command-line arguments.
The synergy exponent `η` is held fixed at 1 (no synergy) in every model except the synergy variant. The program still takes it as an argument (`PAR`), so enter 1.
The CRE length `L = 256` and `R = 2` are held fixed in all shipped scans and figures. They can be changed, but the run folder names and the scan headers do not
record them, so a changed value needs a changed run name (section 4.6).

### 1.3 From sequence to fitness

For a CRE `x` and given concentrations `c_j` (those of the environment):

1. **Binding.** Slide a window of `ℓ` letters along the CRE. A window with `k` mismatches to the motif of TF `j` is occupied with probability
   `occ = c_j / (c_j + exp(ε·k))`.
2. **Regulatory input of a TF.** Sum over all windows and raise to the power `η`: `ρ_j = (Σ_windows occ)^η`. For `η = 1` the TFs act independently (no synergy); `η > 1` is
   synergy between the binding sites. `η` is held fixed at 1 in every model except the synergy variant (section 1.5). Repressors (TFs 1…n_rep) enter the next step with the sign flipped: `ρ_j → −ρ_j`.
3. **Expression.** `g = 1 / (1 + exp(−δ · (Σ_j ρ_j − μ)))`, evaluated once in each environment: `g_OFF`, `g_ON`. `δ = 1e7` is the
   sharp-threshold limit, `δ = 4` the smooth threshold of the main text.
4. **Fitness.** `F = exp( −α/2 · [ (g_ON − 1)² + g_OFF² ] )`. It is 1 for perfect switching (ON → 1, OFF → 0).

Steps 1-3 are the genotype-phenotype map (paper Eqs. 1, 2, 9), implemented in `src/include/gpmap_activation.h`. The dimer models replace step 1 (section 1.5).

### 1.4 Evolution

Weak-mutation dynamics (one mutation at a time), simulated with the Gillespie algorithm. Time is in units of `1/u`, where `u` is the mutation rate per base pair.

1. Start from a random CRE and compute `F`.
2. Draw the waiting time to the next proposed mutation (exponential, total rate `N · L`). Propose a point mutation: a uniformly chosen position gets a
   uniformly chosen different letter.
3. Compute the fitness `F'` of the mutant and `s = (F' − F) / F`.
4. The mutation **fixes** with Kimura's probability `(1 − exp(−2s)) / (1 − exp(−2Ns))` (`1/N` for `s = 0`); otherwise it is undone.
   When it fixes, one line is written to every output file (time, fitness, expression, sequence, `N·s`).
5. Repeat from 2 until the time `T` is reached or the fitness first reaches `fitLevel` (set `fitLevel > 1` to always run to `T`).

`fitLevel` is chosen so that the replicates have adapted well (`0.99` for `α = 1`; `creevo.params.fit_level(α)`).

### 1.5 Model variants

All variants share steps 1.3-1.4. They differ in the binding model and in what is built and passed to the program:

| variant | build (`make -C src ...`) | `PAR` | start sequences | notes |
|---|---|---|---|---|
| sharp threshold (STLC when `c_max` is also small) | `MODEL=activation` | `η = 1` | default | `δ = 1e7` |
| smooth threshold | `MODEL=activation` | `η = 1` | default | `δ = 4`, no synergy |
| synergy | `MODEL=activation` | `η > 1` | default | `δ = 4`; the only variant with `η ≠ 1` |
| **n_rep repressors** | `MODEL=activation NREP=n_rep NT=1+n_rep+n` | `η = 1` | default | TFs `1…n_rep` are repressors (`--nrep n_rep` for the launchers); n_rep = 0, 1, 2, … |
| dimers, approximate | `MODEL=dimer_approx` | `E_c` | `--homodimer` for homodimers | motif of `ℓ` letters = two half-sites; `occ = c² / (c² + exp(ε·k + E_c))`; `ℓ` even |
| dimers, full partition function | `MODEL=dimer_full` | `E_c` | `--homodimer` for homodimers | the half-sites with `k1`, `k2` mismatches enter the partition function separately (formula in `src/README.md`) |

Repressors exist in the `activation` model only. Their concentrations are those of the noncognate activators: high in OFF and low in ON, so a repressor lowers
the expression in OFF, where the cognate activator is absent and the noncognate activators add their crosstalk.
The compile switches and exact binding formulas are in `src/README.md`.

### 1.6 The measured quantity

The **adaptation time** of a replicate is the time at which `F` first reaches `fitLevel`; the **adaptation rate** of the paper is `−log10` of it, averaged over
the replicates of a grid point. Mean and standard deviation per grid point are what the scan files in `../figures/data/` hold.

## 2. Setup

Needs `make`, a C compiler (gcc or clang) and Python 3 with numpy. `pip install -e .` (from `simulator/`) installs the package `creevo`; the scripts in `workflows/`
also find it by themselves when run from the checkout. Everything below is run from `simulator/`. The folders `start/`, `tables/`, `runs/` and `scans/` that the
commands create are ignored by git.

## 3. Quick start: one replicate

```bash
make -C src MODEL=activation LC=6 NT=9      # monomer binding, motif length 6, NT = 9 = 1 cognate + 8 noncognate TFs
make -C src tools                           # start-sequence generator and random-sequence sampler

src/build/generate_start_sequences 6 256 9 start/l6_L256_NT9 --count 3        # 3 random start CREs (l, CRE length, NT)
# parameters near the optimum of the smooth-threshold scan with l = 6: eps = 3, mu = 1.41, cmax = 3.22
src/build/creevo_activation_l6_L256_NT9  100 1 100 4 3 1.41 1 3.22 2 0.99 0 1  out start/l6_L256_NT9
```

The arguments are `T alpha Npop delta eps mu PAR cmax R fitLevel index seed outdir seqdir` (table in `src/README.md`); `PAR` = 1 here is `η = 1`, no synergy. The run takes about a second and
stops at the first time the fitness reaches 0.99. `out/fitness/fitness_0.dat` holds time and fitness at every fixation, `out/expression/` the expression in the
two environments, `out/sequences/` the sequences; `out/params.txt` lists the parameters and the file formats.

With repressors, e.g. two of them and 8 noncognate activators (`NT = 1 + 2 + 8 = 11`):

```bash
make -C src MODEL=activation LC=6 NT=11 NREP=2          # -> src/build/creevo_activation_l6_L256_NT11_rep2
src/build/generate_start_sequences 6 256 11 start/l6_L256_NT11
```

## 4. Running a scan

A **scan** runs the simulation on a grid of (`c_max`, `μ`) values with all other parameters fixed and condenses the runs into one number per grid point, the adaptation
rate. These landscapes are what the scan figures of the paper show. A scan has three steps, each with its own script; the output of one step is the input of the next:

```
workflows/make_param_table.py        ->  tables/<name>.dat            parameter table: one row = one simulation
workflows/run_local.py  (or slurm_array.sbatch)
                                     ->  runs/<run>/eps.._l.._label../   raw output of every simulation
workflows/collect_scan.py            ->  scans/<name>.dat             scan file: one row = one grid point (the format of ../figures/data/)
```

The folders `tables/`, `runs/`, `scans/` and `start/` are created when needed and ignored by git.

### 4.1 Preparation (once per model and motif length)

```bash
make -C src MODEL=activation LC=6 NT=9                          # the program for this model (the launcher can also build it: --build)
make -C src tools                                               # the start-sequence generator
src/build/generate_start_sequences 6 256 9 start/l6_L256_NT9    # 100 start sequences; arguments: l, CRE length, NT, output folder
```

Each start-sequence file `start_<j>.dat` holds a random CRE and random motifs for the `NT` TFs. The replicate with index `j` of **every** grid point starts from
`start_<j>.dat`, so the grid points of a scan share the same 100 start sequences and differ in their random seeds. The launchers look for the folder
`start/l<l>_L<L>_NT<NT>` by themselves.

### 4.2 A first scan in five seconds

To see what every step produces, run a 2 × 2 grid (two values of `c_max`, two of `μ`) with 4 replicates per grid point:

```bash
src/build/generate_start_sequences 6 256 9 start/l6_L256_NT9 --count 4
workflows/make_param_table.py --out tables/tiny.dat --eps 3 --l 6 --par 1 --nt 9 --alpha 1 --npop 100 --tsim 20 \
    --cmax list:2,3.2 --mu list:1.2,1.41 --replicates 0:4
#   tables/tiny.dat: 16 simulations = 4 grid points x 4 replicates
workflows/run_local.py --params tables/tiny.dat --model activation --delta 4 -j 2
#   16/16 finished (16 run, 0 skipped, 0 failed)
workflows/collect_scan.py --runs runs/Npop100_eta1_noncog8_alpha1_delta4 --table tables/tiny.dat --delta 4 --out scans/tiny.dat
#   4 grid points -> scans/tiny.dat
```

(`--par 1` is `η = 1`, no synergy: the value to enter for every model except the synergy variant and the dimer models, where `--par` is `E_c`.
The values of `c_max` and `μ` here come from the shipped optimum. For any other parameter combination you have to find them first, see section 4.5.)

`scans/tiny.dat` starts with a header that records the parameters and explains the columns, followed by one row per grid point
(`eps l eta cmax mu`, then mean and standard deviation of the log10 time and of the log10 rate, `n_reached`, `success_rate`, `label`):

```
3 6 1 2   1.2  -0.4000441486 0.2885860258  0.4000441486 0.2885860258  4 1 0
3 6 1 2   1.41 -0.2044555038 0.3534401106  0.2044555038 0.3534401106  4 1 1
3 6 1 3.2 1.2  -0.4461746655 0.1263008197  0.4461746655 0.1263008197  4 1 2
3 6 1 3.2 1.41 -0.5627903985 0.1921099478  0.5627903985 0.1921099478  4 1 3
```

(The seeds are fixed by the table, so a Linux/glibc machine gives the same numbers.) The best of the four grid points, `c_max = 3.2`, `μ = 1.41`, adapts in
`10^-0.56` ≈ 0.27 time units on average (time unit: `1/u`, `u` = mutation rate per base pair).

### 4.3 What each step does

**Step 1: the parameter table** (`make_param_table.py`). A plain-text file; `#` lines are comments; every other line is one simulation with 12 columns:

| column | meaning |
|---|---|
| `eps l par cmax mu` | the parameters of the run (`par` is `η` for the activation models, `E_c` for the dimer models). `η` is always entered as 1, except in the synergy variant |
| `index` | replicate number `j`: selects the start sequence `start_<j>.dat` and numbers the output files |
| `label` | number of the grid point (0, 1, 2, ...; `μ` runs fastest). The rows with the same `label` form one grid point |
| `alpha npop` | selection strength `α`, population size `N` |
| `tsim` | longest simulated time (units of `1/u`). A run that has not reached `fitLevel` by then counts as *not adapted* |
| `fitLevel` | stopping fitness (0.99 for `α = 1`, `--fitlevel` overrides it) |
| `nt` | total number of TFs, `NT` |

The **row number** (counting data lines only, from 1) is the random seed of the simulation. Running the same table on the same platform therefore gives the same
trajectories, and no two simulations of a scan share a seed. The grid is given as `logspace:START:STOP:NUM` (exponents, like `numpy.logspace`),
`linspace:START:STOP:NUM`, `list:a,b,c` or a single number. `--band b,lower,upper` keeps only the grid points with
`b·log10(μ) − lower ≤ log10(c_max) ≤ b·log10(μ) + upper`, a band around the ridge of optimal parameters (the "smart scans" of the paper); it saves most of
the cost, because grid points far from the ridge are by far the slowest. Choose `--tsim` large enough that the relevant grid points finish.

**Step 2: running** (`run_local.py` or `slurm_array.sbatch`). Both call `run_task.py`, which runs row `--task` of the table.

* On one machine: `workflows/run_local.py --params <table> --model activation --delta 4 -j 8` runs the rows in parallel. `--tasks 1-500` runs only some rows,
  `--skip-existing` skips finished runs (an interrupted scan simply starts again), `--build` compiles the program if it is missing and `--dry-run` only prints the commands.
* On a SLURM cluster: the array task id is the row number, so the whole table is one array job (resources are set at the top of `slurm_array.sbatch`):

  ```bash
  mkdir -p logs
  sbatch --array=1-$(grep -vc '^#' tables/smooth_l6.dat)%500 workflows/slurm_array.sbatch \
      --params tables/smooth_l6.dat --model activation --delta 4        # %500: at most 500 tasks at a time
  ```

The output of each simulation goes to `runs/<run>/eps<EPS>_l<L>_label<LABEL>/` (`<run>` is built from the parameters, e.g. `Npop100_eta1_noncog8_alpha1_delta4`;
`--run-name` changes it):

```
eps3_l6_label0/
  params.txt                     the parameters and the file formats
  fitness/fitness_<j>.dat        time and fitness at every fixation of replicate j
  expression/  selection/  sequences/        the other output files (src/README.md)
```

For orientation: a simulation near the optimum takes about a second (100 replicates of the best grid point of the `ℓ = 6` scan: 22 s on two cores); far from the
ridge a single simulation can run for minutes to hours until `tsim`.

**Step 3: collecting** (`collect_scan.py`, the same as `python -m creevo.organize`). For every replicate it reads `fitness_<j>.dat` and takes the first time at which
the fitness exceeds `fitLevel`. Per grid point it writes the mean and the standard deviation over the replicates of `log10(time + 1e-5)` and of the log10 of the
rate `1/(time + 1e-5)` (`log10_rate_mean`, the adaptation rate of the paper, is minus the former), the number of replicates that adapted before `tsim` (`n_reached`) and their
fraction (`success_rate`). Replicates that did not adapt are left out of the averages, so check `success_rate` wherever it is below 1. Grid points without any adapted replicate
are dropped, and the script only prints how many are left (`--keep-nan` keeps them; section 4.5). The header of the scan file records the model and the parameters, but not `R`, and it always states `L = 256` (section 4.6). `--delta`, `--model`, `--homodimer` and
`--nrep` tell the script what to write there, so give the same values as to the launcher.

### 4.4 The model variants

What to change for each variant (the variants are described in section 1.5; `NT = 1 + n_rep + n`):

| variant | start sequences | `make_param_table.py` | `run_local.py` / `slurm_array.sbatch` | `collect_scan.py` |
|---|---|---|---|---|
| sharp threshold | as above | `--par 1` (η = 1) | `--delta 1e7` | `--delta 1e7` |
| smooth threshold (no synergy) | as above | `--par 1` (η = 1) | `--delta 4` | `--delta 4` |
| synergy | as above | `--par η` (η > 1) | `--delta 4` | `--delta 4` |
| **n_rep repressors**, n noncognate activators | `generate_start_sequences ℓ 256 NT ...` with `NT = 1+n_rep+n` | `--nt NT --par 1` | `--nrep n_rep` | `--nrep n_rep` |
| dimers, approximate | add `--homodimer` for homodimers | `--par E_c` | `--model dimer_approx` (`--homodimer`) | `--model dimer_approx` (`--homodimer`) |
| dimers, full | add `--homodimer` for homodimers | `--par E_c` | `--model dimer_full` (`--homodimer`) | `--model dimer_full` (`--homodimer`) |

For example, the smooth-threshold scan with one repressor and 8 noncognate activators (shipped in `../figures/data/repression_smooth/`) uses `--nt 10 --par 1` for the table, `--nrep 1` for the
launcher and for `collect_scan.py`, and start sequences for `NT = 10`. Give it its own `--run-name` or `--outroot`: its default run folder name is the same as that of the 9-TF scan (section 4.6).

Optional outputs are switched on at compile time, `make -C src ... EXTRA="-DSAVE_RHO"` (regulatory input of every TF), `-DSAVE_FITNESS_ONLY`, `-DSAVE_FINAL_ONLY`, `-DSAVE_ALL_SELECTION`
(`src/README.md`); give the same string as `--extra` to the launcher so that it finds the program. `make_param_table.py --fitlevel 2` runs every replicate to `tsim`
instead of stopping at `fitLevel`.

### 4.5 Choosing `μ` and `c_max`: every new parameter combination needs a scan

The adaptation rate depends strongly on `c_max` and `μ`, and there is no formula for the optimum. It also depends on everything else (`ε`, `ℓ`, `α`, `N`, `δ`, `η`, `NT`, `R`, `L` and the model
variant). **For every new parameter combination, first scan `(c_max, μ)` to find where the optimum is, and check the success rate of the runs.** A single run at guessed values tells you little.
The optimum of the shipped `ℓ = 6` scan (`ε = 3`, `μ ≈ 1.41`, `c_max ≈ 3.2`) is only a rough guide for other settings.

Three things go wrong without any error message:

1. **A run that does not adapt looks like a finished run.** It ends at `tsim` and writes its files. Its fitness stays at the plateau `F = e^(−α/2)` (0.607 for `α = 1`, 0.368 for `α = 2`),
   the value of a gene that is off, or on, in both environments, and the time goes into thousands of neutral fixations. For example, with `ε = 3`, `ℓ = 6`, `α = 1`, `c_max = 3`, `μ = 4` and
   `T = 20`, the last line of `fitness_0.dat` is `19.99 0.6065` after 5029 fixations. Whether a guessed point adapts also depends on the start sequence and the seed, so one run that adapts
   does not show that the point is good either.
2. **Grid points without any adapted replicate are dropped.** `collect_scan.py` leaves them out and prints only how many remain. In the example below, `make_param_table.py` announces
   12 grid points and `collect_scan.py` reports `9 grid points`; the `μ = 4` column (labels 3, 7, 11) is missing. The `label` column shows which grid points are gone (gaps can also come from
   `--band`), and `--keep-nan` keeps the empty rows.
3. **A mean over few survivors is biased.** `log10_time_mean` is taken over the replicates that adapted. At `c_max = 3.2`, `μ = 1.2`, a run with `tsim = 0.5` has `n_reached = 3` of 5 and
   a mean of −0.72; the same five replicates with `tsim = 20` all adapt and give −0.51. Only the fast ones had finished. Always read `n_reached` and `success_rate`, and trust a grid point
   only where `success_rate = 1`; otherwise increase `tsim`.

A practical recipe:

1. **Start from the closest shipped scan.** Its best grid points (columns 4 and 5 are `c_max` and `μ`):

   ```bash
   grep -v '^#' ../figures/data/smooth_threshold/rate_Npop100_eps3_eta1_noncog8_alpha1_delta4_NS100_l6.dat | sort -g -k8,8 -r | head -3
   ```

2. **Run a coarse scan**: a few values of each parameter around that guess, 5 replicates, a small `tsim`, and its own run name (section 4.6):

   ```bash
   workflows/make_param_table.py --out tables/coarse.dat --eps 3 --l 6 --par 1 --nt 9 --alpha 1 --npop 100 --tsim 20 \
       --cmax list:1,2,3.2 --mu list:1.2,1.41,2,4 --replicates 0:5
   #   tables/coarse.dat: 60 simulations = 12 grid points x 5 replicates
   workflows/run_local.py --params tables/coarse.dat --model activation --delta 4 --run-name coarse -j 2
   workflows/collect_scan.py --runs runs/coarse --table tables/coarse.dat --delta 4 --out scans/coarse.dat
   #   9 grid points -> scans/coarse.dat
   ```

   This took 188 s on two cores, almost all of it in the runs at `μ = 4` that never adapt and run until `tsim` (the same grid with `tsim = 0.5` took 13 s).
   The cost of a scan is set by the grid points that do not adapt, so keep `tsim` only a few times above the time you expect near the optimum.
3. **Read the result**: compare the number of grid points with the table, look at the `label` gaps, and check `n_reached` and `success_rate` (columns 10 and 11). Where the success rate is
   below 1, increase `tsim` or discard the point.
4. **Refine**: a finer grid (`linspace`, `logspace`, or `--band`) around the best coarse points, 100 replicates, and a `tsim` well above the slowest time you saw near the optimum.
   The optimum is the grid point with the highest rate among those with `success_rate = 1`. It is the maximum of many noisy estimates, hence slightly optimistic (section 5).
5. Use this grid point for everything that follows (more replicates, selection statistics, other analyses).

### 4.6 Settings that are held fixed, and what the run folder name distinguishes

All shipped scans and figures use the CRE length `L = 256` and `R = 2` (`c_min = c_max · 10^-2`). Both can be changed (`L` when the program is built and with `--lx`, `R` with `--R`),
but the workflow does not keep track of them:

* neither is part of the default run folder name `runs/Npop<N>_eta<η>_noncog<n>_alpha<α>_delta<δ>/`;
* the header of a scan file has no `R` entry, and `collect_scan.py` always writes `L = 256`.

A run with another `R` or `L` that is sent to the same run folder therefore does not fail. With `--skip-existing`, which treats a run as finished when its `fitness_<j>.dat` exists,
it is **silently skipped**. For example, the 2 × 2 scan of section 4.2 run again with `--R 3 --skip-existing` reports `16/16 finished (0 run, 16 skipped, 0 failed)`, and the old `R = 2`
results stay in place. So if you need a different `R` or `L`, **change the name** of the run folder:

```bash
workflows/run_local.py --params tables/my_scan.dat --model activation --delta 4 --R 3 -j 4 \
    --run-name "Npop{NPOP}_{PARNAME}{PAR}_noncog{NTX}_alpha{ALPHA}_delta{D0}_R{R}"
workflows/collect_scan.py --runs runs/Npop100_eta1_noncog8_alpha1_delta4_R3 --table tables/my_scan.dat --delta 4 --out scans/my_scan_R3.dat
```

* `--run-name` is a format string with the fields `{LX} {NT} {NTX} {PARNAME} {PAR} {ALPHA} {D0} {NPOP} {R} {CMAX} {EPS} {LC}` and any literal text (`_L128`, `_rep1`, ...).
  `slurm_array.sbatch` takes the same option. `--runs` of `collect_scan.py` is the resulting folder.
* A different `L` also needs a program built with `LX=...` and start sequences generated for that length. Their names contain `L`, so they cannot clash.
  Give the same `--lx` to the launcher.
* Keep track of the values yourself: put `R` and `L` in the file name of the scan (`--out`) and correct the `L` line of its header. Re-running such a scan with `--from-scan` needs
  `--R` and `--lx` again, because the header does not carry `R`.

The same rule applies to everything else that the folder name does not contain: `--nrep`, `--model`, `--homodimer`, `--extra`, and the grid itself. For example, 9 TFs without repressors and 10 TFs
with one repressor both give `noncog8`, and two tables with different `--cmax` or `--mu` grids reuse the labels 0, 1, 2, .... Give every scan (one table with its fixed settings) its own run folder,
with a new `--run-name` or `--outroot`, and do not run a changed table into an old folder.

## 5. Re-running a shipped scan

Every scan file in `../figures/data/` records its own parameters, so it can be re-run without any other information. This checks that your build reproduces our numbers, and it
lets you extend or modify a scan. The chain is the one of section 4, with `--from-scan` instead of a grid:

```bash
SCAN=../figures/data/smooth_threshold/rate_Npop100_eps3_eta1_noncog8_alpha1_delta4_NS100_l6.dat

make -C src MODEL=activation LC=6 NT=9 && make -C src tools     # model, l and NT are in the header of the scan file
src/build/generate_start_sequences 6 256 9 start/l6_L256_NT9
workflows/make_param_table.py --from-scan $SCAN --points best --out tables/best_l6.dat   # prints the command that runs the table
workflows/run_local.py --params tables/best_l6.dat --model activation --delta 4 -j 4
workflows/collect_scan.py --runs runs/Npop100_eta1_noncog8_alpha1_delta4 --table tables/best_l6.dat --delta 4 --out scans/best_l6.dat
workflows/compare_scan.py scans/best_l6.dat $SCAN
```

`--from-scan` reads the parameters (model, `α`, `N`, `NT`, numbers of noncognate TFs and repressors, ...) from the header and the grid points (`eps l par cmax mu label`) from the rows.
`--points` selects which grid points to re-run: `all` (default; hundreds of grid points, a cluster job), `best` (the grid point with the highest rate) or labels such as
`309-311`. `--tsim auto` (the default here) gives every grid point the time limit `max(100, 10^(mean + 4·std))` of its shipped first-hit time.

**What "reproduced" means.** The re-run is a new sample of the same stochastic process: new start sequences, new seeds. It cannot give the same numbers as the shipped scan, only
numbers that agree within sampling error. `compare_scan.py` matches the grid points by `label` and reports, for the mean log10 time, the difference divided by its standard error
(`z`, the standard error combines both samples of 100 replicates). For two samples of the same process the `z` values scatter around 0 with rms 1. Re-running the 12 best
grid points of the scan above gives

```
12 grid points in scans/top12.dat, 374 in .../rate_Npop100_eps3_eta1_noncog8_alpha1_delta4_NS100_l6.dat, 12 in common
mean difference of the log10 time: 0.0244   max |difference|: 0.0869
z-scores: mean 0.51, rms 0.95, |z| > 3 in 0 of 12 grid points
```

Two remarks on reading this. First, the shipped optimum is the maximum of 374 noisy estimates, so a re-run of the best grid points comes out slightly *slower* on average (positive `z`
mean; the single best point, label 310, came out at `z` = 2.2 in our test): the shipped value is the lucky one. Compare many grid points, not only the best. Second, a problem shows up as several
`|z| > 3`, or as a `z` mean far from 0 (for example a wrong `NT` or `--delta`, or the wrong start-sequence folder).

## 6. Tests

```bash
tests/smoke_test.sh        # about 10 s, works in a temporary folder and prints "all good"
```

The test checks that the plumbing works, not the science:

* every model variant compiles (monomer, one and three repressors, approximate and full dimers, optional outputs), and the monomer and the n_rep = 3 models run;
* the same seed gives byte-identical output files, and with `n_rep` repressors the regulatory input of TFs `1..n_rep` is negative and the others' positive;
* the whole chain parameter table -> runs -> scan file works on a 2 × 2 grid, the scan header records the right parameters, and a table made `--from-scan` from that scan
  matches the table it came from (also with `--points best`).

That the simulator reproduces the published results is checked by section 5 (`compare_scan.py`). On platforms other than Linux/glibc `rand()`, `drand48()`, `exp()` and `pow()` differ:
the trajectories of a seed differ, the statistics do not.
