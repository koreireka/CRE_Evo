# The evolution simulator (C code)

Commands in this file are run from `simulator/` (the folder above this one); executables are built into `src/build/`.

One C program (`sim/creevo.c`) evolves **one cis-regulatory element (CRE)** under selection for a target gene-expression pattern and
writes the trajectory. A *replicate* is one run; a *grid point* of a parameter scan is 100 replicates with the same parameters but different
start sequences and seeds. The model is chosen when the program is compiled, everything else on the command line.

```
simulator/src/
  Makefile                  builds build/creevo_<model>_l<l>_L256_NT<n+1>[...]
  sim/creevo.c         main(): reads the command line, sets the two environments, calls evolve()
  include/
    common.h            global state (CRE, motifs, input table), file helpers, output writers
    gpmap_activation.h      genotype-phenotype map: monomers, synergy (eta), repressor      (MODEL=activation)
    gpmap_dimer.h           genotype-phenotype map: homo-/heterodimers                      (MODEL=dimer_approx, dimer_full)
    evolve.h                fitness, mutation proposal, fixation probability, Gillespie loop
  tools/
    generate_start_sequences.c   draws the random start CREs and TF motifs that the replicates start from
    neutral_sampler.c            random-sequence statistics for the analysis (not part of the evolution)
```

## What is simulated

**State.** One CRE `X` of `LX` = 256 letters (A, C, G, T stored as 0-3) and `NT` TF motifs of `LC` letters. TF 0 is the cognate TF (activator),
TFs 1..NT-1 are non-cognate TFs ("crosstalk"; with `NREP = k` TFs 1..k are repressors instead). Only the CRE mutates; the motifs are fixed.

**Environments** (exactly two). In the ON environment the cognate TF has concentration `cmax` and every other TF `cmin = cmax * 10^-R`;
in OFF it is the other way round. Target expression: 1 in ON, 0 in OFF.

**Genotype-phenotype map** (`gpmap_activation.h`, paper Eqs. 1-2, 9). For every window of `LC` letters of the CRE the number of
mismatches `k` to the motif of TF `j` gives the occupancy `c_j / (c_j + exp(eps*k))`. The regulatory input of TF `j` is the sum over
windows, raised to the power `eta` (`eta = 1`: no cooperativity; `eta > 1`: synergy). The expression is
`g = 1 / (1 + exp(-delta * (sum_j rho_j - mu)))`, with repressors entering with a minus sign. `delta = 1e7` is the sharp-threshold limit,
`delta = 4` the smooth threshold of the main text. Dimer models (`gpmap_dimer.h`): occupancy `c^2 / (c^2 + exp(eps*k + Ec))` (`dimer_approx`)
or the full partition function with half-site mismatches (`dimer_full`); homo- vs heterodimer is decided by the start-sequence file.

**Fitness** `F = exp(-alpha/2 * [(g_ON - 1)^2 + g_OFF^2])`.

**Evolution** (`evolve.h`, weak-mutation regime, Gillespie algorithm). Point mutations are proposed at rate `Npop * LX` (time is in units of
`1/u`, `u` = mutation rate per bp): position uniform, new letter uniform among the other three. A proposal with
`s = (F' - F)/F` fixes with Kimura's probability `(1 - exp(-2s)) / (1 - exp(-2 Npop s))` (`1/Npop` for `s = 0`); otherwise it is undone.
The run stops at time `T` or at the first time `F >= fitLevel`, whichever comes first (`fitLevel > 1`: run to `T`).
Random numbers: `rand()` for the proposals, `drand48()` for waiting times and fixation, both seeded with `seed`.

## Building

```
make -C src MODEL=activation   LC=8  NT=4                 # NT = 1 cognate + n non-cognate TFs
make -C src MODEL=activation   LC=6  NT=10 NREP=1         # one repressor (TF 1)
make -C src MODEL=dimer_approx LC=12 NT=9                 # homo-/heterodimer, approximate binding (LC even)
make -C src MODEL=dimer_full   LC=12 NT=9                 # full dimer partition function
make -C src tools                                         # start-sequence generator, random-sequence sampler
```

`LX` (default 256) and `NE` (2, the only value implemented) can also be set. Optional extras go into `EXTRA="-D..."` and appear in the
file name of the binary:

| switch | effect |
|---|---|
| `SAVE_RHO` | also write the regulatory input of every TF in both environments (used for the STLC runs) |
| `SAVE_FITNESS_ONLY` | only the fitness trajectory; no sequences, expression or selection output (long runs where only fitness matters) |
| `SAVE_FINAL_ONLY` | only the initial and the final state |
| `SAVE_ALL_SELECTION` | write `N*s` of every *proposed* mutation, not only of the fixed ones (optional; the paper's figures use fixed mutations only) |

The Makefile always adds `-ffp-contract=off -fno-builtin-pow`: otherwise the compiler may change the last bits of the floating-point
results and with them the trajectories, and a seed would no longer give the same run at every optimisation level.

## Running one replicate

```
src/build/creevo_activation_l8_L256_NT4  T alpha Npop delta eps mu PAR cmax R fitLevel index seed outdir seqdir
```

| argument | meaning |
|---|---|
| `T` | maximal time (units of `1/u`) |
| `alpha`, `Npop` | selection strength, population size |
| `delta`, `mu` | steepness and threshold of the expression function |
| `eps` | mismatch energy (k_B T) |
| `PAR` | `eta` (activation models) or `Ec` (dimer models) |
| `cmax`, `R` | maximal TF concentration, `log10(cmax/cmin)` |
| `fitLevel` | stop at the first `F >= fitLevel` (the value used depends on `alpha`, see `creevo.params.fit_level`; `2` = run to `T`) |
| `index` | replicate number: reads `<seqdir>/start_<index>.dat`, names the output files; index 0 also writes `params.txt` (the parameters and the file formats) |
| `seed` | random seed (the launchers use the row number of the parameter table) |
| `outdir`, `seqdir` | output folder (sub-folders are created) and folder with the start sequences |

Start sequences for the replicates are written by `generate_start_sequences` (see "Helper programs" below).

**Output** in `<outdir>/`, one file per replicate and kind, one line per event (start and every fixation):

| folder | file | columns |
|---|---|---|
| `fitness/` | `fitness_<i>.dat` | time, fitness |
| `expression/` | `expression_<i>.dat` | time, g(OFF), g(ON) |
| `selection/` | `selection_<i>.dat` | time, `N*s` of the fixed mutation |
| `sequences/` | `sequence_<i>.dat` | the NT motifs and the CRE as strings of digits 0-3 |
| `rho/` (`SAVE_RHO`) | `rho_<i>.dat` | time, rho of each TF in each environment |

## Helper programs (`make -C src tools`)

**`src/build/generate_start_sequences LC LX NT outdir [--homodimer] [--count N] [--seed S]`** writes `start_<i>.dat` for `i = 0..N-1` (default
100): the random start CRE and the TF motifs of replicate `i`. Letters are uniform; a motif that agrees with an earlier motif of the same
replicate at four or more positions is redrawn. With `--homodimer` the second half of every
motif is a copy of the first half (`LC` even). `--seed S` (default 1) seeds `rand()`.

**`src/build/neutral_sampler NT LC LX eps cmax R nsamples sample_seed motif_seed out.bin [NREP]`** draws `nsamples` uniform random CREs and writes, for every
one, the occupancy sums over all windows of the cognate TF and of the noncognate TFs at `cmax` and at `cmin` (four `float32`; six with `NREP > 0`, where
the repressors are split off). This is what the analysis of random sequences needs (information D(mu), neutral fitness distributions, clouds in the
(rho_ON, rho_OFF) plane). `motif_seed = -1` gives every random CRE its own random motifs (the
ensemble of the simulations); `>= 0` uses one fixed motif set; `-2` additionally applies the motif-rejection rule of the start-sequence generator.
About a minute per 10^7 CREs on two cores. It is part of the analysis, not of the evolution, and is called from `figures/` via `creevo_figures.neutral`.

## Running many replicates

Parameter tables (one row = one replicate, the row number is the seed) and the launchers for a workstation or a SLURM array are in
`../workflows/` (see `../README.md`); the raw output of a scan is turned into a processed scan file by `python -m creevo.organize`.

## Reproducibility

The simulation is a stochastic process: a seed gives the same trajectory on the same platform (glibc `rand()`/`drand48()`, libm
`exp`/`pow`), other platforms give other trajectories of the same process. Results are therefore compared statistically (adaptation rate over
100 replicates), never run by run. `../tests/smoke_test.sh` checks that every model builds and runs, that a seed is reproducible and that the
chain table -> runs -> scan file works.
