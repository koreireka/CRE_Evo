#!/usr/bin/env python3
"""Rebuild the big parameter tables (one line per simulation) from the small "label" tables.

The original runs used two kinds of tables: a small *label table* (one line per grid point, shipped in
data/input_tables/) and a big table with one line per simulation = label table x replicates, with the
replicate index inserted after (cmax,) mu and, for most scans, the stopping fitness inserted before the
number of TFs. data/table_recipes.json records, for every shipped label table, how each big table of the
original project was obtained (verified to be reproduced exactly, byte for byte).

  workflows/expand_param_table.py --list
  workflows/expand_param_table.py --table input_params_smartScan_eps_l_eta_cmax_mu_label_l6_delta4_eta2_alpha1.dat --out tables/
  workflows/expand_param_table.py --all --out tables/

Tables for new scans are better made with workflows/make_param_table.py.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
from creevo.tables import expand  # noqa: E402

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recipes", default=os.path.join(REPO, "data", "table_recipes.json"))
    ap.add_argument("--labels-dir", default=os.path.join(REPO, "data", "input_tables"))
    ap.add_argument("--table", help="file name of a label table")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--out", default="tables")
    a = ap.parse_args()

    recipes = json.load(open(a.recipes))
    keys = sorted(recipes)
    if a.list:
        for k in keys:
            for r in recipes[k]:
                print(f"{k}\n    -> {r['big_table']}  (replicates {r['rep_start']}..{r['rep_stop'] - 1})")
        return
    sel = keys if a.all else [k for k in keys if k.split("/", 1)[1] == a.table]
    if not sel:
        sys.exit(f"no recipe for {a.table!r}; see --list")
    for k in sel:
        model, name = k.split("/", 1)
        lines = open(os.path.join(a.labels_dir, model, name)).read().splitlines()
        lines = [l for l in lines if l.strip()]
        for r in recipes[k]:
            dest = os.path.join(a.out, r.get("big_model", model))
            os.makedirs(dest, exist_ok=True)
            with open(os.path.join(dest, r["big_table"]), "w") as f:
                f.writelines(expand(lines, r))
            print("wrote", os.path.join(dest, r["big_table"]))


if __name__ == "__main__":
    main()
