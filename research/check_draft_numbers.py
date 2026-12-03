"""Check that the numbers in a manuscript draft appear in the result tables.

Usage:  ../.venv/bin/python check_draft_numbers.py paper1/DRAFT_v0.8.md [older_draft.md]

Every number written with three or more decimals in the draft is looked up (as an absolute
value, at the precision written) among the numeric cells of the pooled summary tables listed in TABLES.
Per-protein and per-family tables are left out: with tens of thousands of values they
would match almost anything. A number passes if some table cell rounds to it.
If an older draft is given, unmatched numbers that it also contains are listed separately
(they were checked when that draft was made).

How it can fail: a number can match a cell from the wrong row by coincidence, so a pass
means "this value exists in the tables", not "this value is in the right sentence". Numbers
with fewer than three decimals are not checked.
"""
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = ("confirm_confirmatory_primary", "confirm_confirmatory_secondary",
          "confirm_exploratory_primary", "confirm_exploratory_secondary", "signatures_summary",
          "tree_summary", "tree_cluster", "secondary_lopo", "secondary_sasa", "pooled_summary",
          "calibrate_summary", "encom_all_summary", "short_summary",
          "secondary_sasa_tree", "referee_tree", "salt_bridge_his", "tree_selftest")
NUM = re.compile(r"(?<![\w.])[+\-−]?\d+\.\d{3,}(?!\d)")


def table_values():
    vals = []
    for name in TABLES:
        f = os.path.join(HERE, "data", name + ".csv")
        if not os.path.exists(f):
            print("missing table:", name)
            continue
        d = pd.read_csv(f)
        v = d.select_dtypes("number").to_numpy(dtype=float).ravel()
        vals.append(np.abs(v[np.isfinite(v)]))
    return np.concatenate(vals)


def numbers(path):
    out = []
    for i, line in enumerate(open(path, encoding="utf-8"), 1):
        if "doi:" in line:
            continue
        for m in NUM.finditer(line):
            out.append((i, m.group(0), line[max(0, m.start() - 45):m.end() + 15].strip()))
    return out


def main():
    vals = table_values()
    old = {n for _, n, _ in numbers(sys.argv[2])} if len(sys.argv) > 2 else set()
    found = numbers(sys.argv[1])
    cache, bad_new, bad_old = {}, [], []
    for line, s, ctx in found:
        dec = len(s.split(".")[1])
        x = abs(float(s.replace("−", "-").replace("+", "")))
        key = (x, dec)
        if key not in cache:
            cache[key] = bool(np.any(np.abs(np.round(vals, dec) - x) < 10 ** (-dec) / 10))
        if not cache[key]:
            (bad_old if s in old else bad_new).append((line, s, ctx))
    print(f"{len(found)} numbers checked against {len(vals)} table cells; "
          f"{len(found) - len(bad_new) - len(bad_old)} matched")
    for name, bad in (("NOT IN TABLES, new in this draft", bad_new),
                      ("not in tables, also in the older draft", bad_old)):
        print(f"\n{name}: {len(bad)}")
        for line, s, ctx in bad:
            print(f"  line {line}: {s}   ...{ctx}...")


if __name__ == "__main__":
    main()
