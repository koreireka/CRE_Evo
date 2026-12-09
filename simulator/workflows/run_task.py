#!/usr/bin/env python3
"""Run ONE simulation: line --task (1-based) of a parameter table. Replaces the original SLURM scripts.

The line number is the random seed (as the SLURM array task id was), so re-running a table
reproduces the same trajectories.  Example:

  workflows/run_task.py --params tables/smooth_l6.dat --task 17 --model activation --delta 4 \
      --run-name coop_data_out_smartScan_L{LX}_xtalkingTFs{NTX}_eta{PAR}_alpha{ALPHA}_delta{D0}_Npop{NPOP}

Output goes to  <outroot>/<run-name>/eps<EPS>_l<L>_label<LABEL>/{fitness,gene_exp,selection,sequences}/.
Run-name fields: {LX} {NT} {NTX}=NT-1 {PARNAME} {PAR} {ALPHA} {D0} {NPOP} {R} {CMAX} {EPS} {LC}.
On a SLURM cluster use workflows/slurm_array.sbatch, which calls this script.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from creevo.runner import DEFAULT_RUN_NAME, run_task  # noqa: E402


def add_run_arguments(ap):
    ap.add_argument("--params", required=True, help="parameter table")
    ap.add_argument("--model", default="activation", choices=["activation", "dimer_approx", "dimer_full"])
    ap.add_argument("--delta", required=True, help="activation steepness delta (4 = smooth, 1e7 = sharp/STLC)")
    ap.add_argument("--R", default="2", help="log10(cmax/cmin)")
    ap.add_argument("--lx", type=int, default=256, help="CRE length")
    ap.add_argument("--nrep", type=int, default=0, help="number of repressors (activation model)")
    ap.add_argument("--extra", default="", help='extra build flags used for the binary, e.g. "-DSAVE_RHO"')
    ap.add_argument("--binary", default=None, help="executable (default: src/build/grn_<model>_LC.._NT..)")
    ap.add_argument("--seqdir", default=None, help="folder with the start sequences")
    ap.add_argument("--inputs-root", default=None, help="parent of initialSequences_* (default: <repo>/inputs)")
    ap.add_argument("--homodimer", action="store_true", help="use the initialSequencesHomoDimer_* folder")
    ap.add_argument("--outroot", default=None, help="output root (default: <repo>/data_out)")
    ap.add_argument("--run-name", default=DEFAULT_RUN_NAME, help="output sub-folder pattern")
    ap.add_argument("--seed-offset", type=int, default=0)
    ap.add_argument("--build", action="store_true", help="build the executable if it is missing")
    ap.add_argument("--skip-existing", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="print the command only")


def kwargs_from(a):
    return dict(model=a.model, delta=a.delta, R=a.R, lx=a.lx, nrep=a.nrep, extra=a.extra, binary=a.binary,
                seqdir=a.seqdir, inputs_root=a.inputs_root, outroot=a.outroot, run_name=a.run_name,
                homodimer=a.homodimer, seed_offset=a.seed_offset, auto_build=a.build)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_run_arguments(ap)
    ap.add_argument("--task", required=True, type=int, help="line of the table (1-based); also the seed")
    a = ap.parse_args()
    cmd, outdir, status = run_task(a.params, a.task, skip_existing=a.skip_existing, dry_run=a.dry_run, **kwargs_from(a))
    print(f"[{status}] task {a.task} -> {outdir}", file=sys.stderr)
    if a.dry_run:
        print(" ".join(cmd))


if __name__ == "__main__":
    main()
