"""Do measurements made outside Meltome/TPP (TPP/ProTherm, LiP-MS) show the same
Tm-vs-growth-temperature pattern as Meltome/TPP?

Input: data/meltome/{train,val,test}_promelt_seq.csv (ProMelt, Zenodo 20067528),
       data/temperature_data.tsv (growth temperature by organism name).
Outputs:
  data/isolated_summary.csv
  figures/isolated.png
Run with: ../.venv/bin/python -I isolated.py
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
COLS = ["ProteinID", "Organism", "Tm", "Method", "sequence"]
METHODS = ["Meltome/TPP", "TPP/ProTherm", "LiP-MS"]
MIN_PROT = 5
N_BOOT = 2000
SEED = 0
RANGE_LO, RANGE_HI = 28, 71  # growth range spanned by the LiP-MS species
OUT = []
# label placement (points offset, alignment) to keep names from overlapping
LABEL_POS = {
    ("Meltome/TPP", "Escherichia coli"): ((6, -9), "left"),
    ("Meltome/TPP", "Saccharomyces cerevisiae"): ((-6, -9), "right"),
    ("Meltome/TPP", "Picrophilus torridus"): ((-6, 5), "right"),
    ("Meltome/TPP", "Geobacillus stearothermophilus"): ((6, -9), "left"),
    ("TPP/ProTherm", "Toxoplasma gondii"): ((-6, 6), "right"),
    ("LiP-MS", "Saccharomyces cerevisiae"): ((6, 4), "left"),
    ("LiP-MS", "Escherichia coli"): ((6, -9), "left"),
}


def rec(section, method, metric, value, note=""):
    OUT.append({"section": section, "method": method, "metric": metric, "value": value, "note": note})


def key(org):
    return org.lower().replace(" ", "_")


def load():
    d = pd.concat([pd.read_csv(os.path.join(MELT, f), usecols=COLS) for f in FILES], ignore_index=True)
    return d.dropna(subset=["Tm"]).reset_index(drop=True)


def growth_map():
    t = pd.read_csv(os.path.join(DATA, "temperature_data.tsv"), sep="\t", usecols=["organism", "temperature"])
    dup = t.organism[t.organism.duplicated()].unique()
    print(f"organism names in temperature_data.tsv with duplicate rows: {len(dup)}")
    t = t.drop_duplicates("organism")
    return dict(zip(t.organism, t.temperature.astype(float)))


def species_set(d, growth, method, lo=None, hi=None):
    out = []
    for org, g in d[d.Method == method].groupby("Organism"):
        gt = growth.get(key(org))
        if gt is None or len(g) < MIN_PROT:
            continue
        if lo is not None and not (lo <= gt <= hi):
            continue
        tm = g.Tm.values
        out.append({"species": org, "gt": gt, "n": len(g), "tm": tm, "median": float(np.median(tm)),
                    "q25": float(np.percentile(tm, 25)), "q75": float(np.percentile(tm, 75))})
    return out


def anova_share(sp):
    """Share of protein-level Tm variance lying between species (one-way)."""
    if len(sp) < 2:
        return np.nan
    allv = np.concatenate([s["tm"] for s in sp])
    grand = allv.mean()
    between = sum(s["n"] * (s["tm"].mean() - grand) ** 2 for s in sp)
    return between / ((allv - grand) ** 2).sum()


def species_stats(sp):
    if len(sp) < 3:
        return None
    x = np.array([s["gt"] for s in sp])
    y = np.array([s["median"] for s in sp])
    sp_r = stats.spearmanr(x, y)
    lr = stats.linregress(x, y)
    tc = stats.t.ppf(0.975, len(x) - 2)
    return {"n": len(x), "rho": sp_r.correlation, "p": sp_r.pvalue, "slope": lr.slope,
            "lo": lr.slope - tc * lr.stderr, "hi": lr.slope + tc * lr.stderr}


def protein_slope_boot(sp):
    x = np.concatenate([np.full(s["n"], s["gt"]) for s in sp])
    y = np.concatenate([s["tm"] for s in sp])
    point = np.polyfit(x, y, 1)[0]
    if len(sp) < 3:
        return point, np.nan, np.nan, 0
    rng = np.random.default_rng(SEED)
    k = len(sp)
    draws, skipped = [], 0
    for _ in range(N_BOOT):
        idx = rng.integers(0, k, k)
        gts = {sp[i]["gt"] for i in idx}
        if len(gts) < 2:  # one growth temperature only: slope undefined
            skipped += 1
            continue
        bx = np.concatenate([np.full(sp[i]["n"], sp[i]["gt"]) for i in idx])
        by = np.concatenate([sp[i]["tm"] for i in idx])
        draws.append(np.polyfit(bx, by, 1)[0])
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return point, lo, hi, skipped


def main():
    d = load()
    growth = growth_map()
    print(f"rows with Tm: {len(d)}; ProteinID duplicates within file: {d.ProteinID.duplicated().sum()}")

    # ---- STEP 1: describe groups
    for m in METHODS:
        g = d[d.Method == m]
        per = g.groupby("Organism").size()
        rec("1_describe", m, "proteins", len(g))
        rec("1_describe", m, "species", per.size)
        rec("1_describe", m, "proteins_per_species_min", int(per.min()))
        rec("1_describe", m, "proteins_per_species_median", float(per.median()))
        rec("1_describe", m, "proteins_per_species_max", int(per.max()))
        rec("1_describe", m, "Tm_min", round(g.Tm.min(), 2))
        rec("1_describe", m, "Tm_max", round(g.Tm.max(), 2))
        rec("1_describe", m, "Tm_median", round(g.Tm.median(), 2))
        rec("1_describe", m, "species_list", "; ".join(f"{o} ({n})" for o, n in per.items()))
        print(f"\n{m}: {len(g)} proteins, {per.size} species, per species {per.to_dict()}, "
              f"Tm {g.Tm.min():.2f}-{g.Tm.max():.2f}")

    # ---- STEP 2: growth temperature match
    print("\nSTEP 2 growth temperature match")
    for m in METHODS:
        g = d[d.Method == m]
        orgs = sorted(g.Organism.unique())
        matched = [o for o in orgs if key(o) in growth]
        unmatched = [o for o in orgs if key(o) not in growth]
        n_matched_prot = int(g.Organism.isin(matched).sum())
        rec("2_growth", m, "species_with_growth_T", len(matched), "; ".join(f"{o}={growth[key(o)]:g}" for o in matched))
        rec("2_growth", m, "proteins_with_growth_T", n_matched_prot)
        rec("2_growth", m, "species_without_growth_T", len(unmatched), "; ".join(unmatched))
        print(f"{m}: species with growth T {len(matched)}/{len(orgs)}, proteins {n_matched_prot}/{len(g)}; "
              f"matched {[(o, growth[key(o)]) for o in matched]}; unmatched {unmatched}")

    # ---- STEP 3
    print("\nSTEP 3 analysis (species with growth T and >= 5 proteins)")
    sets = {}
    for m in METHODS:
        sets[m] = species_set(d, growth, m)
    sets["Meltome/TPP restricted"] = species_set(d, growth, "Meltome/TPP", RANGE_LO, RANGE_HI)

    for label, sp in sets.items():
        method = label.replace(" restricted", "")
        sec = "3_" + ("restricted" if "restricted" in label else "main")
        names = [s["species"] for s in sp]
        gts = [s["gt"] for s in sp]
        rec(sec, label, "species_included", len(sp), "; ".join(names))
        if sp:
            rec(sec, label, "growth_T_min", min(gts))
            rec(sec, label, "growth_T_max", max(gts))
            rec(sec, label, "proteins_included", int(sum(s["n"] for s in sp)))
        # a) species level
        a = species_stats(sp)
        if a:
            rec(sec, label, "a_species_n", a["n"])
            rec(sec, label, "a_spearman_rho", round(a["rho"], 3))
            rec(sec, label, "a_spearman_p", round(a["p"], 4))
            rec(sec, label, "a_slope", round(a["slope"], 3))
            rec(sec, label, "a_slope_CI95", f"{a['lo']:.3f} to {a['hi']:.3f}", "OLS, t-based, df=n-2")
        else:
            rec(sec, label, "a_species_n", len(sp), "fewer than 3 species: no species-level regression")
        # b) variance split
        share = anova_share(sp)
        rec(sec, label, "b_between_species_share_of_Tm_var", round(share, 4) if np.isfinite(share) else "n/a",
            "one-way, protein level; n/a if <2 species")
        # c) protein-level regression, species bootstrap
        if len(sp) >= 2:
            pt, lo, hi, skipped = protein_slope_boot(sp)
            rec(sec, label, "c_protein_slope", round(pt, 3), "pooled OLS, no species effect")
            if np.isfinite(lo):
                rec(sec, label, "c_slope_boot_CI95", f"{lo:.3f} to {hi:.3f}",
                    f"species bootstrap, {N_BOOT} draws, seed {SEED}, {skipped} draws skipped (one growth T)")
            else:
                rec(sec, label, "c_slope_boot_CI95", "n/a", "fewer than 3 species: bootstrap not run")
        else:
            rec(sec, label, "c_protein_slope", "n/a", "one species: slope not estimable")
        print(f"\n[{label}] n_species={len(sp)} {names}")
        if a:
            print(f"  a) rho={a['rho']:.3f} (p={a['p']:.3g}) slope={a['slope']:.3f} CI [{a['lo']:.3f}, {a['hi']:.3f}]")
        print(f"  b) between-species share = {share:.3f}" if np.isfinite(share) else "  b) share n/a")
        if len(sp) >= 2:
            print(f"  c) protein slope={pt:.3f} boot CI [{lo:.3f}, {hi:.3f}] skipped={skipped}")

    # ---- 3d: proteins measured by more than one method
    print("\n3d overlap")
    multi = d.groupby(["Organism", "sequence"]).Method.nunique()
    rec("3d_overlap", "all", "proteins_in_>=2_methods_by_sequence_and_organism", int((multi > 1).sum()))
    rec("3d_overlap", "all", "ProteinID_shared_between_methods",
        int((d.groupby("ProteinID").Method.nunique() > 1).sum()))
    wide = d.groupby(["Organism", "sequence", "Method"]).Tm.mean().unstack("Method")
    for a_m, b_m in [("Meltome/TPP", "LiP-MS"), ("Meltome/TPP", "TPP/ProTherm"), ("LiP-MS", "TPP/ProTherm")]:
        if a_m not in wide or b_m not in wide:
            continue
        pair = wide[[a_m, b_m]].dropna()
        lab = f"{a_m} vs {b_m}"
        if len(pair) < 3:
            rec("3d_overlap", lab, "n_shared", len(pair), "too few to compare")
            print(f"  {lab}: n={len(pair)}")
            continue
        rho, p = stats.spearmanr(pair[a_m], pair[b_m])
        diff = pair[a_m] - pair[b_m]
        rec("3d_overlap", lab, "n_shared", len(pair))
        rec("3d_overlap", lab, "spearman_rho", round(rho, 3))
        rec("3d_overlap", lab, "spearman_p", round(p, 4))
        rec("3d_overlap", lab, "mean_Tm_diff_first_minus_second", round(diff.mean(), 3))
        print(f"  {lab}: n={len(pair)} rho={rho:.3f} p={p:.3g} mean diff={diff.mean():.2f}")
    if not any(o["section"] == "3d_overlap" and o["metric"] == "n_shared" for o in OUT):
        print("  no pairs with shared proteins")

    # ---- output
    os.makedirs(FIG, exist_ok=True)
    summary = pd.DataFrame(OUT)
    summary.to_csv(os.path.join(DATA, "isolated_summary.csv"), index=False)
    print(f"\nwrote {os.path.join(DATA, 'isolated_summary.csv')} ({len(summary)} rows)")

    # ---- figure
    colors = {"Meltome/TPP": "#1f77b4", "TPP/ProTherm": "#2ca02c", "LiP-MS": "#d62728"}
    dodge = {"Meltome/TPP": -0.8, "TPP/ProTherm": 0.0, "LiP-MS": 0.8}
    fig, ax = plt.subplots(figsize=(7, 5.5))
    gap_ref = [s["median"] - s["gt"] for s in sets["Meltome/TPP"]]
    c = float(np.mean(gap_ref))
    grid = np.linspace(5, 80, 50)
    ax.plot(grid, grid + c, "--", color="grey", lw=1,
            label=f"slope 1 (offset {c:.1f} C = mean Meltome/TPP median gap)")
    for m in METHODS:
        sp = sets[m]
        if not sp:
            continue
        x = np.array([s["gt"] for s in sp]) + dodge[m]
        y = np.array([s["median"] for s in sp])
        lo_e = y - np.array([s["q25"] for s in sp])
        hi_e = np.array([s["q75"] for s in sp]) - y
        ax.errorbar(x, y, yerr=[lo_e, hi_e], fmt="o", color=colors[m], capsize=3,
                    label=f"{m} (n={len(sp)} species)")
        for xi, yi, s in zip(x, y, sp):
            name = s["species"].split()[0][0] + ". " + s["species"].split()[-1]
            off, ha = LABEL_POS.get((m, s["species"]), ((5, 3), "left"))
            ax.annotate(name, (xi, yi), textcoords="offset points", xytext=off, ha=ha,
                        fontsize=7, color=colors[m])
    ax.set_xlabel("growth temperature (C)")
    ax.set_ylabel("median Tm (C), bars = 25th to 75th percentile")
    ax.set_title("Tm vs growth temperature by method (species with >=5 proteins)")
    ax.legend(fontsize=7, loc="upper left")
    ax.text(0.99, 0.01, "x offset: Meltome/TPP -0.8, LiP-MS +0.8 C (for legibility)",
            transform=ax.transAxes, ha="right", fontsize=6, color="grey")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "isolated.png"), dpi=150)
    print(f"wrote {os.path.join(FIG, 'isolated.png')}")


if __name__ == "__main__":
    main()
