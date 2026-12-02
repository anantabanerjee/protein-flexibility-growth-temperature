"""Describe the Meltome-derived Tm data (ProMelt CSVs, Zenodo 20067528).

Part 3: per species and per Method (experimental source) summary of Tm,
        with growth temperature from data/temperature_data.tsv.
Part 4: safety-margin check on the Meltome/TPP rows only.

Outputs:
  data/meltome_species.csv
  data/meltome_margin.csv
  figures/meltome_margin.png
Run with: ../.venv/bin/python -I meltome.py
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
MELT = os.path.join(DATA, "meltome")
FIG = os.path.join(ROOT, "figures")
FILES = ["train_promelt_seq.csv", "val_promelt_seq.csv", "test_promelt_seq.csv"]
COLS = ["ProteinID", "Organism", "Tm", "Method"]
MARGIN_METHOD = "Meltome/TPP"


def load_tm():
    frames = [pd.read_csv(os.path.join(MELT, f), usecols=COLS) for f in FILES]
    d = pd.concat(frames, ignore_index=True)
    n_all = len(d)
    d = d.dropna(subset=["Tm"])
    print(f"rows read: {n_all}, rows with Tm: {len(d)}, duplicate ProteinID: {d.ProteinID.duplicated().sum()}")
    return d


def growth_lookup():
    t = pd.read_csv(os.path.join(DATA, "temperature_data.tsv"), sep="\t")
    # exact name match: "Genus species" -> "genus_species"
    return dict(zip(t["organism"], t["temperature"]))


def pct(x):
    q = np.percentile(x, [10, 25, 50, 75, 90])
    return q


def summarize(d, growth):
    rows = []
    for (org, method), g in d.groupby(["Organism", "Method"]):
        key = org.lower().replace(" ", "_")
        gt = growth.get(key, "unknown")
        p10, p25, med, p75, p90 = pct(g["Tm"].values)
        rows.append({
            "species": org, "condition": method, "n_proteins": len(g),
            "median_Tm": round(med, 2), "p10_Tm": round(p10, 2), "p25_Tm": round(p25, 2),
            "p75_Tm": round(p75, 2), "p90_Tm": round(p90, 2),
            "growth_temp_C": gt,
        })
    return pd.DataFrame(rows)


def margin(d, growth):
    m = d[d["Method"] == MARGIN_METHOD]
    rows = []
    for org, g in m.groupby("Organism"):
        key = org.lower().replace(" ", "_")
        gt = growth.get(key)
        if gt is None:
            continue
        p10, p25, med, p75, p90 = pct(g["Tm"].values)
        rows.append({
            "species": org, "n_proteins": len(g), "median_Tm": med, "p10_Tm": p10,
            "p90_Tm": p90, "growth_temp_C": float(gt),
            "gap_median": med - float(gt), "gap_p10": p10 - float(gt),
        })
    out = pd.DataFrame(rows).sort_values("growth_temp_C")
    return out


def main():
    d = load_tm()
    growth = growth_lookup()

    s = summarize(d, growth)
    s_path = os.path.join(DATA, "meltome_species.csv")
    s.to_csv(s_path, index=False)
    print(f"wrote {s_path} ({len(s)} rows)")
    print(s.to_string(index=False))

    print()
    print(f"species in file: {d.Organism.nunique()}; conditions (Method): {sorted(d.Method.unique())}")
    print(f"species with growth temperature: {sum(1 for o in d.Organism.unique() if o.lower().replace(' ', '_') in growth)}")
    print(f"species with unknown growth temperature: "
          f"{sorted(o for o in d.Organism.unique() if o.lower().replace(' ', '_') not in growth)}")

    m = margin(d, growth)
    m_path = os.path.join(DATA, "meltome_margin.csv")
    m.round(3).to_csv(m_path, index=False)
    print()
    print(f"Part 4 (Method == {MARGIN_METHOD}), species with known growth temperature: {len(m)}")
    print(m.round(2).to_string(index=False))

    x = m["growth_temp_C"].values
    y = m["median_Tm"].values
    sp = stats.spearmanr(x, y)
    pr = stats.pearsonr(x, y)
    lr = stats.linregress(x, y)
    n = len(x)
    tcrit = stats.t.ppf(0.975, n - 2)
    lo, hi = lr.slope - tcrit * lr.stderr, lr.slope + tcrit * lr.stderr
    print()
    print(f"Spearman rho={sp.correlation:.3f} p={sp.pvalue:.4g}")
    print(f"Pearson r={pr.statistic:.3f} p={pr.pvalue:.4g}")
    print(f"OLS median_Tm ~ growth: slope={lr.slope:.3f} (95% CI {lo:.3f} to {hi:.3f}), "
          f"intercept={lr.intercept:.2f}, n={n}")

    os.makedirs(FIG, exist_ok=True)
    fig, ax = plt.subplots(figsize=(6, 5))
    yerr = np.vstack([m["median_Tm"] - m["p10_Tm"], m["p90_Tm"] - m["median_Tm"]])
    ax.errorbar(x, y, yerr=yerr, fmt="o", capsize=3, label="median Tm (bars: 10th to 90th pct)")
    for xi, yi, name in zip(x, y, m["species"]):
        ax.annotate(name, (xi, yi), textcoords="offset points", xytext=(4, 4), fontsize=7)
    grid = np.linspace(min(x) - 5, max(x) + 5, 10)
    ax.plot(grid, grid + 0, "--", color="grey", label="slope 1 (constant gap = 0)")
    ax.set_xlabel("optimal growth temperature (C)")
    ax.set_ylabel("Tm (C)")
    ax.set_title(f"Meltome/TPP, {n} species")
    ax.legend(fontsize=8)
    fig.tight_layout()
    f_path = os.path.join(FIG, "meltome_margin.png")
    fig.savefig(f_path, dpi=150)
    print(f"wrote {f_path}")


if __name__ == "__main__":
    main()
