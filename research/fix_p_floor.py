"""One-off correction of the two-sided P floor in the primary result tables (2026-12-03).

Usage:  ../.venv/bin/python fix_p_floor.py

confirm.two_sided_p floored bootstrap P values at 1/(B+1); the smallest two-sided value B
draws can support is 2/(B+1). The code is fixed. This script applies the same correction to
the tables already written, without refitting: two-sided tests (T1a, T2, T3) whose P sat at
the old floor are raised to the new floor, then Holm is recomputed over the 12 tests and the
Holm part of the confirmation rule is re-evaluated. Equivalence tests (T1b, T4) are
one-sided and keep the 1/(B+1) floor. Safe to run twice (it does nothing the second time).
B: 5,000 draws for the confirmatory run, 200 for the exploratory dry run.
"""
import os

import numpy as np
import pandas as pd

import confirm as CF

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
for name, B in (("confirmatory", 5000), ("exploratory", 200)):
    f = os.path.join(DATA, f"confirm_{name}_primary.csv")
    d = pd.read_csv(f)
    two = d.test.isin(["T1a", "T2", "T3"])
    at_floor = two & np.isclose(d.p, 1 / (B + 1), rtol=0.02)
    old = d[["p", "p_holm", "confirmed"]].copy()
    d.loc[at_floor, "p"] = 2 / (B + 1)
    d["p_holm"] = CF.holm(d.p.values)
    d["confirmed"] = d.criterion & d.family_criterion & (d.p_holm <= 0.05)
    d.to_csv(f, index=False, float_format="%.5g")
    print(name, "raised:", int(at_floor.sum()), "| confirmed before/after:", int(old.confirmed.sum()), int(d.confirmed.sum()))
    print(d[["test", "quantity", "p", "p_holm", "confirmed"]].to_string(index=False))
