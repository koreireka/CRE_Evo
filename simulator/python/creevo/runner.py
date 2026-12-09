"""Run one simulation of a parameter table (replaces the ~50 SLURM scripts of the original code)."""
import os
import subprocess
import sys

from .params import read_row
from .paths import BUILD_DIR, SIMULATOR_DIR, SRC_DIR

# default folder name of a set of runs; the same name pattern the analysis notebooks expect
DEFAULT_RUN_NAME = "coop_data_out_L{LX}_xtalkingTFs{NTX}_{PARNAME}{PAR}_alpha{ALPHA}_delta{D0}_Npop{NPOP}"


def binary_path(model, lc, lx, nt, nrep=0, extra="", bin_dir=None):
    """Path of the executable that `make -C simulator/src MODEL=... LC=... NT=...` produces."""
    bin_dir = bin_dir or str(BUILD_DIR)
    tag = "_".join(extra.replace("-D", "").replace("=", "").split())
    suffix = (f"_NREP{nrep}" if nrep else "") + (f"_{tag}" if tag else "")
    return os.path.join(bin_dir, f"grn_{model}_LC{lc}_LX{lx}_NT{nt}{suffix}")


def build(model, lc, lx, nt, nrep=0, extra=""):
    cmd = ["make", "-C", str(SRC_DIR), f"MODEL={model}", f"LC={lc}", f"LX={lx}", f"NT={nt}",
           f"NREP={nrep}", f"EXTRA={extra}"]
    subprocess.run(cmd, check=True, stdout=sys.stderr)


def task_command(params, task, model, delta, R=2, lx=256, nrep=0, extra="", binary=None, seqdir=None,
                 inputs_root=None, outroot=None, run_name=DEFAULT_RUN_NAME, homodimer=False, seed_offset=0,
                 auto_build=False):
    """Returns (command list, output directory) for line `task` (1-based) of the table."""
    row = read_row(params, task)
    lc, nt = int(row["l"]), int(row["nt"])
    ntx = nt - 1
    parname = "eta" if model == "activation" else "ec"

    outroot = outroot or str(SIMULATOR_DIR / "data_out")
    run = run_name.format(LX=lx, NT=nt, NTX=ntx, PARNAME=parname, PAR=row["par"], ALPHA=row["alpha"], D0=delta,
                          NPOP=row["npop"], R=R, CMAX=row["cmax"], EPS=row["eps"], LC=lc)
    outdir = os.path.join(outroot, run, f"eps{row['eps']}_l{lc}_label{row['label']}")

    if seqdir is None:
        inputs_root = inputs_root or str(SIMULATOR_DIR / "inputs")
        prefix = "initialSequencesHomoDimer" if homodimer else "initialSequences"
        seqdir = os.path.join(inputs_root, f"{prefix}_l{lc}_L{lx}_xtalkingTFs{ntx}")

    exe = binary or binary_path(model, lc, lx, nt, nrep, extra)
    if not os.path.exists(exe):
        if auto_build:
            build(model, lc, lx, nt, nrep, extra)
        else:
            raise FileNotFoundError(f"{exe} not found. Build it first:\n  make -C {SRC_DIR} MODEL={model} LC={lc} LX={lx} NT={nt}"
                                    + (f" NREP={nrep}" if nrep else "") + (f' EXTRA="{extra}"' if extra else ""))

    # T alpha Npop delta eps mu PAR cmax R fitLevel index seed outdir seqdir
    cmd = [exe, row["tsim"], row["alpha"], row["npop"], str(delta), row["eps"], row["mu"], row["par"], row["cmax"],
           str(R), row["fitLevel"], row["index"], str(task + seed_offset), outdir, seqdir]
    return cmd, outdir


def run_task(*args, skip_existing=False, dry_run=False, **kw):
    cmd, outdir = task_command(*args, **kw)
    if dry_run:
        return cmd, outdir, "dry-run"
    index = cmd[11]
    seqdir = cmd[-1]
    if not os.path.isdir(seqdir):
        raise FileNotFoundError(f"start-sequence folder {seqdir} not found. Create it with\n  {BUILD_DIR}/generate_start_sequences "
                                f"<LC> <LX> <NT> {seqdir}   (add --homodimer for homodimer runs; make -C {SRC_DIR} tools builds it)\n"
                                "or point --seqdir / --inputs-root to the existing folder.")
    if skip_existing and os.path.exists(os.path.join(outdir, "fitness", f"out_fitness{index}.dat")):
        return cmd, outdir, "skipped"
    subprocess.run(cmd, check=True)
    return cmd, outdir, "done"
