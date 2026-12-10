#!/usr/bin/env python3
"""Run (a range of) the simulations of a parameter table on this machine, in parallel.

  workflows/run_local.py --params tables/smooth_l6.dat --tasks 1-500 -j 8 --model activation --delta 4 --build

--tasks accepts a range (1-500), a single line (17) or 'all'. Finished runs are skipped
with --skip-existing, so an interrupted scan can simply be started again.
Options for the model and the output location are the same as in run_task.py.
"""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_task import add_run_arguments, kwargs_from  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from creevo.params import data_lines  # noqa: E402
from creevo.runner import run_task  # noqa: E402


def _one(args):
    params, task, kw, skip = args
    try:
        return task, run_task(params, task, skip_existing=skip, **kw)[2]
    except (subprocess.CalledProcessError, FileNotFoundError) as e:
        return task, "FAILED: " + str(e).splitlines()[0] + (" ..." if len(str(e).splitlines()) > 1 else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    add_run_arguments(ap)
    ap.add_argument("--tasks", default="all")
    ap.add_argument("-j", "--jobs", type=int, default=os.cpu_count())
    a = ap.parse_args()

    n_lines = len(data_lines(a.params))
    if a.tasks == "all":
        tasks = range(1, n_lines + 1)
    elif "-" in a.tasks:
        lo, hi = (int(x) for x in a.tasks.split("-"))
        tasks = range(lo, min(hi, n_lines) + 1)
    else:
        tasks = [int(a.tasks)]

    kw = kwargs_from(a)
    if a.dry_run:
        for t in tasks:
            print(" ".join(run_task(a.params, t, dry_run=True, **kw)[0]))
        return

    done = skipped = 0
    failed = []
    with ProcessPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(_one, (a.params, t, kw, a.skip_existing)) for t in tasks]
        for i, f in enumerate(as_completed(futs), 1):
            t, status = f.result()
            done += status == "done"
            skipped += status == "skipped"
            if status.startswith("FAILED"):
                failed.append(t)
                if len(failed) <= 3:
                    print(f"line {t}: {status}", file=sys.stderr)
            if i % 50 == 0 or i == len(futs):
                print(f"{i}/{len(futs)} finished ({done} run, {skipped} skipped, {len(failed)} failed)", file=sys.stderr)
    if failed:
        print(f"{len(failed)} tasks failed, e.g. lines {sorted(failed)[:10]}; rerun with --skip-existing after fixing the cause",
              file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
