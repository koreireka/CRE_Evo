"""Run one simulation of a parameter table."""
import os
import subprocess
import sys

from .params import read_row
from .paths import BUILD_DIR, RUNS_DIR, SRC_DIR, START_DIR

# default folder name of a set of runs (its sub-folders are eps<EPS>_l<L>_label<LABEL>/); the names of the scan files use the same tokens
DEFAULT_RUN_NAME = "Npop{NPOP}_{PARNAME}{PAR}_noncog{NTX}_alpha{ALPHA}_delta{D0}"


def binary_path(model, lc, lx, nt, nrep=0, extra="", bin_dir=None):
    """Path of the executable that `make -C simulator/src MODEL=... LC=... NT=...` produces."""
    bin_dir = bin_dir or str(BUILD_DIR)
    tag = "_".join(extra.replace("-D", "").replace("=", "").split())
    suffix = (f"_rep{nrep}" if nrep else "") + (f"_{tag}" if tag else "")
    return os.path.join(bin_dir, f"creevo_{model}_l{lc}_L{lx}_NT{nt}{suffix}")


def start_dir(lc, lx, nt, homodimer=False, root=None):
    """Folder with the start sequences of a set of runs (create it with build/generate_start_sequences <l> <LX> <NT> <folder>)."""
    return os.path.join(root or str(START_DIR), f"{'homodimer_' if homodimer else ''}l{lc}_L{lx}_NT{nt}")


def build(model, lc, lx, nt, nrep=0, extra=""):
    cmd = ["make", "-C", str(SRC_DIR), f"MODEL={model}", f"LC={lc}", f"LX={lx}", f"NT={nt}",
           f"NREP={nrep}", f"EXTRA={extra}"]
    subprocess.run(cmd, check=True, stdout=sys.stderr)


def task_command(params, task, model, delta, R=2, lx=256, nrep=0, extra="", binary=None, seqdir=None,
                 start_root=None, outroot=None, run_name=DEFAULT_RUN_NAME, homodimer=False, seed_offset=0,
                 auto_build=False):
    """Returns (command list, output directory) for row `task` (1-based) of the table."""
    row = read_row(params, task)
    lc, nt = int(row["l"]), int(row["nt"])
    ntx = nt - 1 - nrep
    parname = "eta" if model == "activation" else "ec"

    outroot = outroot or str(RUNS_DIR)
    g = lambda key: f"{float(row[key]):g}"          # "3", "3.0" and "3.00" are the same number: one folder name
    run = run_name.format(LX=lx, NT=nt, NTX=ntx, PARNAME=parname, PAR=g("par"), ALPHA=g("alpha"), D0=delta,
                          NPOP=row["npop"], R=R, CMAX=g("cmax"), EPS=g("eps"), LC=lc)
    outdir = os.path.join(outroot, run, f"eps{g('eps')}_l{lc}_label{row['label']}")

    if seqdir is None:
        seqdir = start_dir(lc, lx, nt, homodimer, start_root)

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
                                f"<l> <LX> <NT> {seqdir}   (add --homodimer for homodimer runs; make -C {SRC_DIR} tools builds it)\n"
                                "or point --seqdir / --start-root to the existing folder.")
    if skip_existing and os.path.exists(os.path.join(outdir, "fitness", f"fitness_{index}.dat")):
        return cmd, outdir, "skipped"
    subprocess.run(cmd, check=True)
    return cmd, outdir, "done"
