# What was done to the original simulator code

This page is the readable summary of how the simulator in `src/` relates to the code of the original project. The evidence for each statement
is in `docs/verification.md`. Paths are relative to `simulator/`.

## In one paragraph

The original project had about 120 C files and about 150 shell / SLURM scripts, almost all of them copies of each other that differ in a few
`#define` lines, a path or a parameter value. They were merged into **one C program** (`src/sim/one_network.c` plus four headers in
`src/include/`) whose model variant is chosen when it is compiled, and one **launcher** (`workflows/`) that writes a parameter table and runs it.
The science was not touched: for every original program the old source was compiled the way the cluster scripts did and run next to the
new build with the same seed and start sequence, and **all output files are identical, byte for byte**. What is different is
listed below; it is little, and each item is either a bug fix without effect on results or a switch.

## What there was

| in the original project | what it did |
|---|---|
| `one_network_untilFit.c` with `evolve_untilFit.h`, `regnet.h`; `one_network.c` with `evolve.h`, `regnet.h`, `init.h` (STLC and its repressor variant) | monomer binding: smooth threshold, synergy (η), repressor, the STLC limit (δ = 10⁷); one copy per motif length / number of TFs, `LC` and `NT` set by prepending `#define` lines |
| `dimer_core_codes/` (`regnet.h`, `one_network_approx*.c`, full-model variants) | homodimer and heterodimer binding, approximate and full partition function |
| `evolve_lowNs.h` / `one_network_lowNs.c` | variant that writes only the initial and the final state (low-N runs) |
| `one_network_fullSelection_LC6_LX256_NT9_NE2` (compiled executable) | also writes the selection coefficient of every proposed mutation |
| `generate_startSequences.c`, `genSeq_loc.c` (several copies) | draw the random start CRE and motifs of every replicate |
| ~150 `.sh` / SLURM scripts | one per scan: values of ε, ℓ, α, N, T, η/E_c, the run-folder name, absolute cluster paths |
| `generate_input_params*.ipynb` | write the parameter tables (one line per simulation) |

## What there is now

| original program | new build |
|---|---|
| smooth threshold, synergy (η as an argument) | `MODEL=activation` |
| repressor (smooth or STLC) | `MODEL=activation NREP=1` |
| STLC limit with trajectories of ρ | `MODEL=activation EXTRA=-DSAVE_RHO`, `fitLevel = 2` |
| low-N, final state only | `EXTRA=-DSAVE_FINAL_ONLY` |
| full-selection executable | `EXTRA="-DSAVE_ALL_SELECTION -DSAVE_RHO"` |
| homodimer, approximate binding | `MODEL=dimer_approx` |
| homodimer, full partition function; heterodimer | `MODEL=dimer_full` (hetero- vs homodimer is decided by the start-sequence file) |
| `generate_startSequences.c`, `genSeq_loc.c` | `src/tools/generate_start_sequences.c` |
| all `.sh` / SLURM scripts, `generate_input_params*.ipynb` | `workflows/make_param_table.py`, `run_task.py`, `run_local.py`, `slurm_array.sbatch` |

Motif length `LC`, number of TFs `NT`, the number of repressors `NREP`, the promoter length `LX` and the model are compile-time settings (`make -C src ...`,
see `src/README.md`); everything else is on the command line. The number of environments is fixed to two, as in all the original runs.

## What was checked

For each row of the table above, two replicates (different seeds) were run with the original source and with the new build, and every
output file (`fitness/`, `gene_exp/`, `selection/`, `sequences/`, `rho/`, `params.txt`) was compared with `cmp`. The compiled cluster executable was
compared as well (including its 51,466-line selection file). The start-sequence generator reproduces the first 100 start files of the original
generators for plain motifs and for homodimers, and 50 leftover files of the author's `initialSequences_l7_...` folder. The launcher
reproduces the parameter tables of the original notebooks byte for byte (10,000 / 105,000 / 90,000 lines) and the tables of 70 scans from the
label tables and replicate lists in `data/table_recipes.json`. `tests/run_regression.sh` repeats a part of this on demand (45 output files against stored checksums).

## What is different

**Behaviour** (three items; none changes a result that was produced with the old programs):

1. The original dimer programs read a `fitLevel` argument but ignored it and stopped at a hard-coded fitness of 0.99. The new program uses the argument
   for every model. Pass `0.99` to get the old behaviour (all dimer runs of the paper used α = 1, where 0.99 is the right value anyway).
2. `params.txt`: the heterodimer program wrote "full partition function used in calculating rho", the new one writes "full equation of dimer binding
   used in calculating rho"; the older STLC programs wrote `cmin cmax` on one line, the new program uses the two-line format of the later programs.
   Nothing reads `params.txt`.
3. Start sequences are read from a folder that is a command-line argument (`seqdir`); the cluster paths are gone. Output folders are created.

**Bug fixes without effect on results:**

* `fscanf("%1d", &char)` wrote four bytes into a one-byte `char` and overflowed the neighbouring array by three bytes (confirmed with AddressSanitizer);
  now `%1hhd`.
* `fopen` results are checked (a wrong path used to end in a segmentation fault); file-name buffers are sized dynamically instead of 100/200 bytes.

**Added:**

* `-DSAVE_FITNESS_ONLY`: writes only the fitness trajectory (no sequences, expression, selection). It does not change the random stream (the fitness
  file is byte-identical to that of the full program) and is what the stationary-fitness analysis of Fig. 5B needs.
* `src/tools/neutral_sampler.c`: draws random CREs (each with its own random TF motifs) and returns the occupancy sums of the cognate / noncognate TFs
  and repressors. It replaces the large pickle files of random-sequence statistics of the original project (10⁷–10⁸ random CREs per entry).
* `workflows/` and the package `creevo`: parameter tables, local and SLURM launch, `organize` (raw runs → `to_1e-5_*.dat`), the recipes that rebuild the original tables.
* `tests/`: regression test against the original programs.

**Not carried over:** the `-checkpoint` copies (Jupyter autosaves) of the programs, compiled executables and run logs, and the exploratory
notebook that read the all-proposals selection file. `SAVE_ALL_SELECTION` is kept as an option; the paper's selection-strength figure (S1) uses
fixed mutations only.

## Reproducing archived runs exactly

A run is determined by the parameters, the start-sequence file and the seed; in the cluster runs the seed was the line number of the parameter table
(`SLURM_ARRAY_TASK_ID`), and so it is in `workflows/`. Three things must also match:

* **Two quirks of the random stream** are kept as compile-time switches. The activation programs drew one unused `rand()` per mutation proposal (a
  leftover from an index that selected one of N promoters, always N = 1): `LEGACY_GENE_DRAW`, **on** by default for `MODEL=activation`. The approximate
  homodimer program of some scans was seeded with `seed - Ec`: `LEGACY_SEED_MINUS_EC`, off by default; `creevo_figures.optimum` finds out which scans need it.
* **Floating point.** The Makefile always passes `-ffp-contract=off -fno-builtin-pow`; without them an optimising compiler may fuse multiply-adds or
  replace `pow(x, 2)`, which changes the last bits and with them the trajectories. Results are identical for `-O0`, `-O2` and `-O3 -march=native`.
* **Platform.** The checks were done on Linux/glibc; `rand()`, `drand48()`, `exp()` and `pow()` come from the C library. On other systems trajectories can differ
  while statistics do not.

## Known limits

* The archived start sequences of the ℓ = 8 STLC scans were not part of the material, so re-runs of those scans (`figures/`) agree with the shipped
  rows statistically, not run by run. The simulator is the same.
* A few scans with α ≠ 1 and a few smooth-threshold optima could not be reproduced run by run, although the grid point is the right one (the
  replicates of the original runs were not recovered); they agree statistically. Which ones is documented in `../figures/docs/verification.md`.
