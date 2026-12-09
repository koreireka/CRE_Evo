"""Label tables (one line per grid point) and the big tables (one line per simulation) derived from them."""
import json

from .paths import INPUT_TABLES as LABEL_DIR, RECIPES


def load_recipes(path=RECIPES):
    with open(path) as f:
        return json.load(f)


def expand(label_lines, rec):
    """label_lines: lines of a label table; rec: one recipe of simulator/data/table_recipes.json.
    Returns the lines of the big table (label table x replicates, index and stopping fitness inserted)."""
    pi, pf, fmap, tok = rec["index_pos"], rec["insert_pos"], rec.get("fitlevel_by_alpha"), rec.get("insert_token")
    end = " \n" if rec.get("trailing_space") else "\n"
    out = []
    for line in label_lines:
        t = line.split()
        for j in range(rec["rep_start"], rec["rep_stop"]):
            row = t[:pi] + [str(j)] + t[pi:]
            if pf is not None:
                row.insert(pf, fmap[row[pf - 3]] if fmap else tok)  # ... alpha npop Tsim [fitLevel] nt ...
            out.append(" ".join(row) + end)
    return out


def read_label_table(key):
    """key = '<project folder>/<file name>' as in table_recipes.json."""
    with open(LABEL_DIR / key) as f:
        return [l for l in f.read().splitlines() if l.strip()]


def big_table_rows(key, label, recipe=0):
    """Lines (1-based line number = random seed, text) of the big table that belong to grid point `label`
    of label table `key`. `recipe` selects which of the big tables derived from that label table."""
    rec = load_recipes()[key][recipe]
    lines = read_label_table(key)
    # label tables have `label` as 6th column; replicates of a label are consecutive in the big table
    n_rep = rec["rep_stop"] - rec["rep_start"]
    out = []
    for i, line in enumerate(lines):
        if int(line.split()[5]) == int(label):
            chunk = expand([line], rec)
            out.extend((i * n_rep + j + 1, chunk[j]) for j in range(n_rep))
    return out, rec
