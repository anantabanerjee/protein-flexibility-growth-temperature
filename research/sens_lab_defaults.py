"""POST-HOC sensitivity check for paper 1 (PI decision 2026-12-04, "Yes, G + check").

The pre-specified secondary analysis (PREREGISTRATION section 7) excluded species at the
default laboratory temperatures 28, 30 and 37 C. Toki et al. 2026 (mSystems) also exclude
25 C. This script reruns the same secondary fits on the 57 held-out families:
  run "orig": exclusion set {28, 30, 37}, must reproduce the committed rows of
              data/confirm_confirmatory_secondary.csv (correctness check of this wrapper);
  run "plus25": exclusion set {25, 28, 30, 37}.
Quantities: flexibility slope (within phylum) and the T3 + T4 signatures at level L4,
pooled with Hartung-Knapp, exactly as confirm.py does. No pre-specified code is changed;
the exclusion list is swapped in memory only.

Output: data/sens_lab_defaults.csv (new file; nothing existing is overwritten).
Usage: ../.venv/bin/python sens_lab_defaults.py
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import confirm as C  # noqa: E402
import short as S  # noqa: E402

DATA = C.DATA
genes = open(os.path.join(DATA, "confirmatory_families.txt")).read().split()
table = pd.read_csv(os.path.join(DATA, "confirm_confirmatory_signatures.csv"))
QUANT = C.T3 + C.T4


def run(special):
    S.SPECIAL_OGT = list(special)
    flex, sig, n_drop = [], {s: [] for s in QUANT}, 0
    for g in genes:
        if C.flex_fit(g) is None:          # same skip rule as confirm.py
            continue
        f = C.flex_fit(g, drop_defaults=True)
        if f is not None:
            f.own_bootstrap()
        flex.append(f)
        pil, _ = A.load(g, DATA)
        ref_n = pil[pil.domain == "Bacteria"].n.median()
        fam = table[table.gene == g].reset_index(drop=True).copy()
        for s in QUANT:
            v = fam[s].values.astype(float)
            fin = np.isfinite(v)
            z = np.full(len(fam), np.nan)
            z[fin] = (v[fin] - v[fin].mean()) / v[fin].std(ddof=1)   # z over ALL species, as confirm.py
            fam["z_" + s] = z
            ft = C.sig_fit(fam, s, "L4", ref_n, drop_defaults=True)
            ft.own_bootstrap()
            sig[s].append(ft)
    rows = []
    for name, level, fits in [("flex_slope", "phylum", flex)] + [(s, "L4", sig[s]) for s in QUANT]:
        p = C.pooled(fits)
        if p is None:
            continue
        t = p["mu"] / p["se_hk"]
        rows.append(dict(exclude="/".join(map(str, special)), quantity=name, level=level, k=p["k"],
                         est=p["mu"], lo_hk=p["lo_hk"], hi_hk=p["hi_hk"], I2=p["I2"],
                         p_hk_vs0=2 * stats.t.sf(abs(t), p["k"] - 1)))
    return rows


def main():
    out = pd.DataFrame(run([28, 30, 37]) + run([25, 28, 30, 37]))
    out.to_csv(os.path.join(DATA, "sens_lab_defaults.csv"), index=False, float_format="%.5g")
    ref = pd.read_csv(os.path.join(DATA, "confirm_confirmatory_secondary.csv"))
    ref = ref[ref.note == "excluding 28/30/37 C"].set_index("quantity")
    o = out[out.exclude == "28/30/37"].set_index("quantity")
    diff = (o.est - ref.est.reindex(o.index)).abs().max()
    print(out.to_string(index=False))
    print(f"reproduction check vs committed rows: max |diff| in est = {diff:.2e}")


if __name__ == "__main__":
    main()
