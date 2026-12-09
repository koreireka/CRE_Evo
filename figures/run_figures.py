#!/usr/bin/env python3
"""Run the figure notebooks from the command line.

    python run_figures.py --list                     # what there is, what each notebook computes, how long a first run takes
    python run_figures.py fig04 figS12               # run these notebooks (ids as in figures.yaml; "figS09" also matches figS09_S10)
    python run_figures.py --main                     # the six main figures
    python run_figures.py --si                       # S1-S14
    python run_figures.py --si-text                  # the in-text supplementary figures (F1-F13)
    python run_figures.py --all                      # everything (hours on a first run; results are cached)
    python run_figures.py fig04 --keep-going         # do not stop at the first failing notebook

The notebooks in notebooks/ are never modified. Each one is executed as a copy (its folder is the working directory) and the executed
copy, with all outputs, is written to output/executed/<name>.ipynb; the figures themselves are written by the notebooks to
output/<notebook id>/. A notebook that needs a part of the C code compiles it on demand (needs `make` and a C compiler).

Environment variables: NB_TIMEOUT (seconds per cell, default 3600 - single cells such as a first-time re-simulation can be long).
"""
import argparse
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
GROUPS = {"main": "main", "si": "si", "si_text": "si-text"}


def load_index():
    try:
        import yaml
    except ImportError:
        sys.exit("run_figures.py needs PyYAML: pip install pyyaml   (or `pip install -e figures[notebooks]`)")
    with open(HERE / "figures.yaml") as f:
        d = yaml.safe_load(f)
    entries = []
    for group, items in d.items():
        for e in items:
            entries.append(dict(e, group=group))
    return entries


def select(entries, args):
    if args.all:
        return entries
    chosen = []
    for g, flag in (("main", args.main), ("si", args.si), ("si_text", args.si_text)):
        if flag:
            chosen += [e for e in entries if e["group"] == g]
    for name in args.ids:
        hits = [e for e in entries if e["id"] == name or e["id"].startswith(name + "_") or name in e["figures"]]
        if not hits:
            sys.exit(f"unknown notebook '{name}'; see --list")
        chosen += hits
    seen, out = set(), []
    for e in chosen:
        if e["id"] not in seen:
            seen.add(e["id"])
            out.append(e)
    return out


def show_list(entries):
    group = None
    for e in entries:
        if e["group"] != group:
            group = e["group"]
            print(f"\n[{group}]")
        figs = ", ".join(e["figures"])
        comp = ", ".join(e.get("computes", [])) or "-"
        print(f"  {e['id']:<16} {figs:<14} {e['title']}")
        print(f"  {'':<16} computes: {comp:<20} first run: {e.get('time', '-')}")
    print()


def run_notebook(entry, outdir, timeout):
    import nbformat
    from nbclient import NotebookClient
    path = HERE / entry["notebook"]
    nb = nbformat.read(path, as_version=4)
    os.environ.setdefault("MPLBACKEND", "Agg")
    client = NotebookClient(nb, timeout=timeout, kernel_name="python3", allow_errors=True,
                            resources={"metadata": {"path": str(path.parent)}})
    t0 = time.time()
    client.execute()
    errors = []
    for i, c in enumerate(nb.cells):
        if c.cell_type == "code":
            for o in c.get("outputs", []):
                if o.output_type == "error":
                    errors.append((i, o.ename, o.evalue))
    outdir.mkdir(parents=True, exist_ok=True)
    nbformat.write(nb, outdir / path.name)
    return errors, time.time() - t0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="*", help="notebook ids (e.g. fig04 figS12) or figure labels (e.g. S9)")
    ap.add_argument("--list", action="store_true", help="list the notebooks and exit")
    ap.add_argument("--main", action="store_true", help="the main figures 1-6")
    ap.add_argument("--si", action="store_true", help="the supplementary figures S1-S14")
    ap.add_argument("--si-text", action="store_true", help="the in-text supplementary figures F1-F13")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--keep-going", action="store_true", help="continue after a notebook with errors")
    ap.add_argument("--timeout", type=int, default=int(os.environ.get("NB_TIMEOUT", 3600)), help="seconds per cell")
    ap.add_argument("--out", default=str(HERE / "output" / "executed"), help="where the executed copies go")
    a = ap.parse_args(argv)

    entries = load_index()
    if a.list:
        show_list(entries)
        return 0
    chosen = select(entries, a)
    if not chosen:
        ap.print_usage()
        print("nothing selected (use ids, --main, --si, --si-text, --all or --list)")
        return 2

    failed = []
    for e in chosen:
        print(f"== {e['id']}  ({', '.join(e['figures'])}): {e['title']}", flush=True)
        errors, dt = run_notebook(e, Path(a.out), a.timeout)
        for i, name, msg in errors:
            print(f"   ERROR in cell {i}: {name}: {msg[:300]}")
        print(f"   {'FAILED' if errors else 'ok'} in {dt:.0f} s; figures in output/{e['id']}/", flush=True)
        if errors:
            failed.append(e["id"])
            if not a.keep_going:
                break
    if failed:
        print("failed:", ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
