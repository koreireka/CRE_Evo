# Running the simulations

Run everything from `simulator/`: the start sequences are expected in `inputs/` and results are written to `data_out/`
(both inside `simulator/`, override with `--inputs-root`, `--outroot`; both are ignored by git). Needs `pip install -e .` (the package `creevo`) or `PYTHONPATH=python`; the scripts find the package themselves when run from the checkout.

One simulation = one line of a **parameter table**; the line number is the random seed.

```
make -C src MODEL=activation LC=6 NT=9                  # build (see src/Makefile for MODEL / NREP / EXTRA)
make -C src tools
src/build/generate_start_sequences 6 256 9 inputs/initialSequences_l6_L256_xtalkingTFs8     # 100 start sequences

workflows/make_param_table.py --out tables/smooth_l6.dat --eps 3 --l 6 --par 1 --nt 9 \
    --alpha 1 --npop 100 --tsim 100 --mu logspace:-0.3:1:30 --cmax logspace:-1.5:1.75:35

workflows/run_local.py --params tables/smooth_l6.dat --model activation --delta 4 -j 8 --skip-existing    # this machine
sbatch --array=1-$(wc -l < tables/smooth_l6.dat)%500 workflows/slurm_array.sbatch \
    --params tables/smooth_l6.dat --model activation --delta 4                                          # SLURM cluster
```

| model | `MODEL` | `--par` is | notes |
|---|---|---|---|
| STLC limit (`--delta 1e7`), smooth (`--delta 4`), synergy | `activation` | eta | |
| ... with a repressor | `activation NREP=1` | eta | TF 1 acts as repressor, `--nrep 1` for the launcher |
| homodimer (main), approximate binding | `dimer_approx` | ec | start sequences with `--homodimer`, `--homodimer` for the launcher |
| Ec scans, heterodimer | `dimer_full` | ec | hetero: start sequences without `--homodimer` |

Optional outputs: `EXTRA="-DSAVE_RHO"`, `-DSAVE_ALL_SELECTION` (N*s of every proposed mutation, not only fixed
ones), `-DSAVE_FINAL_ONLY`; pass the same string with `--extra` so the launcher finds the executable.
The STLC runs ran until T = 80 without stopping (`--fitlevel 2`) and saved `rho`.

Output: `data_out/<run>/eps<EPS>_l<L>_label<LABEL>/{fitness,gene_exp,selection,sequences}/out_*<index>.dat`
(`--run-name` changes `<run>`, see `run_task.py --help`). `python -m creevo.organize` (`processing/README.md`) turns these folders into the scan tables.
The stopping fitness depends on alpha; `make_param_table.py` takes it from `creevo.params.FITLEVEL`.
