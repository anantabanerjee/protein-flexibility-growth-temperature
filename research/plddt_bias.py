"""Is AlphaFold confidence (pLDDT) higher for proteins from organisms that grow hotter?

Usage:  ../.venv/bin/python plddt_bias.py

Dataset 1: the 11 conserved families in data/pilot_<gene>.csv. The sample is the same as
           short.py / pooled.py (pooled.prep: Bacteria only, length within 15% of family
           median). Fits per family, in per-10-degree-C units:
  A  within-phylum slope of mean pLDDT on growth temperature, controlling ln(length)
  B  same for the fraction of residues with pLDDT < 70
  C  as A, adding sequence identity to the family's E. coli K12 reference and glycine fraction
  D  uncontrolled: all prokaryotes (Bacteria + Archaea), simple OLS slope, no phylum term
     (length filter as above, reference = prokaryote median of the family)
Pooling across families: DerSimonian-Laird estimate with Hartung-Knapp CI (pooled.pool).

Dataset 2: every protein in data/calibrate.csv that has an AlphaFold model (including the
           ones the calibration analysis filtered out). Species-level summaries, species-level
           correlations, and a protein-level regression with species-clustered SEs.

pLDDT features are recomputed from data/af/<acc>.pdb over ALL residues (no filtering).
Bootstrap: 2000 draws, seed 0 (analyze.N_BOOT, analyze.SEED), same resampling as analyze.bootstrap.

Outputs: data/plddt_features.csv, data/plddt_bias_summary.csv, figures/plddt_bias.png
"""
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.SeqUtils import seq1
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import pilot as P  # noqa: E402
import short as S  # noqa: E402
import motion as M  # noqa: E402
import pooled as PL  # noqa: E402

DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures", "plddt_bias.png")
CAL_PATH = os.path.join(DATA, "calibrate.csv")
MARGIN_PATH = os.path.join(DATA, "meltome_margin.csv")
FEAT_PATH = os.path.join(DATA, "plddt_features.csv")
SUM_PATH = os.path.join(DATA, "plddt_bias_summary.csv")
GENES = PL.GENES
HINGE = PL.HINGE
NON_HINGE = [g for g in GENES if g not in HINGE]
K12 = "Escherichia coli (strain K12)"
DOMAIN_2 = {  # from the taxonomy in temperature_data.tsv / pilot files (checked by grep)
    "Oleispira antarctica": "Bacteria",
    "Bacillus subtilis": "Bacteria",
    "Escherichia coli": "Bacteria",
    "Picrophilus torridus": "Archaea",
    "Thermus thermophilus": "Bacteria",
    "Saccharomyces cerevisiae": "Eukaryota",
}


# ----------------------------------------------------------------------------
# pLDDT features from the PDB, over all residues
# ----------------------------------------------------------------------------
def pdb_features(acc):
    """None if the model file is missing. Full length, pLDDT summaries, full sequence."""
    path = os.path.join(P.AF_DIR, f"{acc}.pdb")
    if not os.path.exists(path):
        return None
    names, pl = [], []
    for line in open(path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            names.append(seq1(line[17:20]) or "X")
            pl.append(float(line[60:66]))
    pl = np.asarray(pl)
    seq = "".join(names)
    return dict(length=len(pl), mean_plddt=float(pl.mean()), median_plddt=float(np.median(pl)),
                frac_lt70=float((pl < 70).mean()), frac_lt50=float((pl < 50).mean()),
                frac_gly=seq.count("G") / len(seq), seq=seq)


# ----------------------------------------------------------------------------
# Fits (bootstrap identical to analyze.bootstrap, but also returns the SE)
# ----------------------------------------------------------------------------
def boot_fit(stat, n):
    if n < 4:
        return dict(est=np.nan, se=np.nan, lo=np.nan, hi=np.nan)
    est = stat(np.arange(n))
    rng = np.random.default_rng(A.SEED)
    raw = np.array([stat(rng.integers(0, n, n)) for _ in range(A.N_BOOT)])
    d = raw[np.isfinite(raw)]
    if not np.isfinite(est) or len(d) < 0.9 * A.N_BOOT:
        return dict(est=est, se=np.nan, lo=np.nan, hi=np.nan)
    lo, hi = np.percentile(d, [2.5, 97.5])
    return dict(est=float(est), se=float(np.std(d, ddof=1)), lo=float(lo), hi=float(hi))


def within_fit(df, y, temp, covs):
    """Within-phylum slope of y on temp (deg C) controlling covs. Phyla with < MIN_GROUP species dropped."""
    G = df["phylum"].values
    yv = np.asarray(y, float)
    counts = pd.Series(G).value_counts()
    ok = np.array([pd.notna(g) and counts.get(g, 0) >= S.MIN_GROUP for g in G]) & np.isfinite(yv)
    if ok.sum() < 4:
        return dict(est=np.nan, se=np.nan, lo=np.nan, hi=np.nan, n=int(ok.sum()), n_groups=0)
    Gs, ys, ts = G[ok], yv[ok], np.asarray(temp, float)[ok]
    cs = [np.asarray(c, float)[ok] for c in covs]

    def stat(i):
        g = Gs[i]

        def dm(v):
            return A.demean_within(v[i], g)
        return A.ols(dm(ys), dm(ts), *[dm(c) for c in cs])[0]

    r = boot_fit(stat, int(ok.sum()))
    r.update(n=int(ok.sum()), n_groups=len(set(Gs)))
    return r


def simple_fit(temp, y):
    t, yv = np.asarray(temp, float), np.asarray(y, float)
    r = boot_fit(lambda i: A.ols(yv[i], t[i])[0], len(t))
    r.update(n=len(t), n_groups=0)
    return r


def per10(r):
    """Temperature slopes were fitted per degree C; report per 10 C."""
    out = dict(r)
    for k in ("est", "se", "lo", "hi"):
        out[k] = r[k] * 10
    return out


def add_feats(df, feats):
    f = pd.DataFrame([dict(acc=a, **{k: v for k, v in feats[a].items() if k != "seq"}) if feats.get(a) else dict(acc=a)
                      for a in df.acc])
    out = df.reset_index(drop=True).copy()
    for c in f.columns:
        if c != "acc":
            out[c] = f[c].values
    return out


# ----------------------------------------------------------------------------
# Dataset 1
# ----------------------------------------------------------------------------
def dataset1(feats):
    fam_rows, feat_rows, info = [], [], []
    for gene in GENES:
        raw = pd.read_csv(os.path.join(DATA, f"pilot_{gene}.csv"))
        for _, r in raw.iterrows():
            f = feats.get(r.acc)
            feat_rows.append(dict(dataset=1, scope=gene, acc=r.acc, organism=r.organism, taxid=r.taxid,
                                  domain=r.domain, ogt=r.ogt, n_pilot=r.n,
                                  pdb_found=f is not None,
                                  length=f["length"] if f else np.nan,
                                  mean_plddt=f["mean_plddt"] if f else np.nan,
                                  median_plddt=f["median_plddt"] if f else np.nan,
                                  frac_lt70=f["frac_lt70"] if f else np.nan,
                                  frac_lt50=f["frac_lt50"] if f else np.nan))
        ref_acc = raw[raw.organism.str.contains(K12, regex=False)].iloc[0].acc
        ref_seq = feats[ref_acc]["seq"]

        # A, B, C sample: Bacteria, same length filter as short.py
        keep = add_feats(PL.prep(gene), feats)
        keep = keep[keep.mean_plddt.notna()].reset_index(drop=True)
        keep["identity"] = [M.align_map(ref_seq, feats[a]["seq"])[1] for a in keep.acc]
        keep["lnL"] = np.log(keep.length.values)

        # D sample: all prokaryotes, same +-15% rule around the family prokaryote median
        prok, _ = A.load(gene, DATA)
        prok = add_feats(prok, feats)
        prok = prok[prok.mean_plddt.notna()].reset_index(drop=True)
        ref = prok.n.median()
        prok = prok[~((prok.n - ref).abs() / ref > S.LEN_TOL)].reset_index(drop=True)

        a = per10(within_fit(keep, keep.mean_plddt, keep.ogt, [keep.lnL]))
        b = per10(within_fit(keep, keep.frac_lt70, keep.ogt, [keep.lnL]))
        c = per10(within_fit(keep, keep.mean_plddt, keep.ogt, [keep.lnL, keep.identity, keep.frac_gly]))
        d = per10(simple_fit(prok.ogt, prok.mean_plddt))
        for key, r, n_sp in [("A", a, int(a["n"])), ("B", b, int(b["n"])),
                             ("C", c, int(c["n"])), ("D", d, len(prok))]:
            fam_rows.append(dict(gene=gene, fit=key, N=(len(prok) if key == "D" else len(keep)),
                                 n_species=n_sp, n_groups=int(r["n_groups"]), est=r["est"], se=r["se"],
                                 lo=r["lo"], hi=r["hi"]))
        info.append(f"{gene}: ref {ref_acc} n_L={len(ref_seq)}; Bacteria sample N={len(keep)} "
                    f"({keep.phylum.nunique()} phyla); identity median {keep.identity.median():.2f}; "
                    f"prokaryote sample N={len(prok)} (Archaea {int((prok.domain == 'Archaea').sum())})")
    return pd.DataFrame(fam_rows), pd.DataFrame(feat_rows), info


def pool(fam, fit, genes):
    s = fam[(fam.fit == fit) & fam.gene.isin(genes)]
    s = s[np.isfinite(s.est) & np.isfinite(s.se)]
    return PL.pool(s.est.values, s.se.values)


# ----------------------------------------------------------------------------
# Dataset 2
# ----------------------------------------------------------------------------
def dataset2(feats):
    cal = pd.read_csv(CAL_PATH)
    margin = pd.read_csv(MARGIN_PATH).set_index("species")
    d2 = cal[cal.status.isin(["cached", "downloaded"])].copy()
    d2["length"] = [feats[a]["length"] if feats.get(a) else np.nan for a in d2.acc]
    for k in ("mean_plddt", "median_plddt", "frac_lt70", "frac_lt50"):
        d2[k] = [feats[a][k] if feats.get(a) else np.nan for a in d2.acc]
    missing = int(d2.mean_plddt.isna().sum())
    d2 = d2[d2.mean_plddt.notna()].copy()
    d2["growth_temp_C"] = d2.species.map(margin.growth_temp_C)
    d2["domain"] = d2.species.map(DOMAIN_2)
    d2["lnL"] = np.log(d2.length)
    d2["analysed"] = d2.analysed.astype(bool)

    sp_rows = []
    for sp, g in d2.groupby("species", sort=False):
        sp_rows.append(dict(species=sp, domain=g.domain.iloc[0], growth_temp_C=g.growth_temp_C.iloc[0],
                            n=len(g), n_calibration_analysed=int(g.analysed.sum()),
                            mean_of_mean_plddt=g.mean_plddt.mean(),
                            median_of_mean_plddt=g.mean_plddt.median(),
                            p25_mean_plddt=g.mean_plddt.quantile(0.25),
                            p75_mean_plddt=g.mean_plddt.quantile(0.75),
                            mean_frac_lt70=g.frac_lt70.mean()))
    sp_tab = pd.DataFrame(sp_rows)

    rho, p_rho = stats.spearmanr(sp_tab.growth_temp_C, sp_tab.mean_of_mean_plddt)
    r, p_r = stats.pearsonr(sp_tab.growth_temp_C, sp_tab.mean_of_mean_plddt)

    # protein-level OLS: mean pLDDT ~ growth temp + ln(length), SE clustered by species (CR1)
    X = np.column_stack([np.ones(len(d2)), d2.growth_temp_C.values, d2.lnL.values])
    y = d2.mean_plddt.values
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    e = y - X @ beta
    bread = np.linalg.inv(X.T @ X)
    meat = np.zeros((3, 3))
    clusters = d2.species.values
    G = len(set(clusters))
    for sp in set(clusters):
        m = clusters == sp
        s = X[m].T @ e[m]
        meat += np.outer(s, s)
    N, K = X.shape
    V = (G / (G - 1)) * ((N - 1) / (N - K)) * bread @ meat @ bread
    se = np.sqrt(np.diag(V))
    tcrit = stats.t.ppf(0.975, G - 1)
    reg = dict(estimate_per10C=beta[1] * 10, se_per10C=se[1] * 10,
               lo=(beta[1] - tcrit * se[1]) * 10, hi=(beta[1] + tcrit * se[1]) * 10,
               lnL_coef=beta[2], lnL_se=se[2], N=N, G=G)
    return dict(d2=d2, sp=sp_tab, rho=rho, p_rho=p_rho, r=r, p_r=p_r, reg=reg, missing=missing,
                n_cal=len(cal))


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    # feature table over every pilot protein and every calibration protein with a model
    accs = set()
    for gene in GENES:
        accs.update(pd.read_csv(os.path.join(DATA, f"pilot_{gene}.csv")).acc)
    cal = pd.read_csv(CAL_PATH)
    accs.update(cal[cal.status.isin(["cached", "downloaded"])].acc)
    feats = {}
    for a in sorted(accs):
        feats[a] = pdb_features(a)
    n_missing = sum(v is None for v in feats.values())
    print(f"features computed for {len(feats)} proteins; models missing: {n_missing}")

    fam, f1, info = dataset1(feats)
    for line in info:
        print(line)
    d2res = dataset2(feats)
    d2 = d2res["d2"]

    # ---- feature file
    f2 = d2.assign(dataset=2, scope=d2.species, pdb_found=True)[
        ["dataset", "scope", "acc", "species", "domain", "growth_temp_C", "status", "skip", "analysed",
         "length", "mean_plddt", "median_plddt", "frac_lt70", "frac_lt50"]]
    feat_out = pd.concat([f1, f2], ignore_index=True)
    feat_out.to_csv(FEAT_PATH, index=False, float_format="%.5g")
    print(f"features: {FEAT_PATH} ({len(feat_out)} rows)")

    # ---- dataset 1 pooling
    rows = []
    for _, r in fam.iterrows():
        rows.append(dict(section="d1_family", scope=r.gene, outcome=r.fit, N=r.N, n_species=r.n_species,
                         n_groups=r.n_groups, estimate=r.est, se=r.se, ci_lo=r.lo, ci_hi=r.hi))
    pooled_res = {}
    for fit in ["A", "B", "C", "D"]:
        for label, genes in [("all11", GENES), ("excl_hinge8", NON_HINGE)]:
            p = pool(fam, fit, genes)
            pooled_res[(fit, label)] = p
            rows.append(dict(section="d1_pooled", scope=label, outcome=fit, N=np.nan, n_species=np.nan,
                             n_groups=np.nan, estimate=p["mu"], se=p["se_dl"], ci_lo=p["lo_dl"],
                             ci_hi=p["hi_dl"], ci_hk_lo=p["lo_hk"], ci_hk_hi=p["hi_hk"], k=p["k"],
                             tau2=p["tau2"], I2=p["I2"]))
    # ---- dataset 2 summaries
    for _, r in d2res["sp"].iterrows():
        rows.append(dict(section="d2_species", scope=r.species, outcome=r.domain, N=r.n,
                         n_species=np.nan, n_groups=np.nan, estimate=r.mean_of_mean_plddt,
                         ci_lo=r.p25_mean_plddt, ci_hi=r.p75_mean_plddt,
                         note=f"growth {r.growth_temp_C} C; median {r.median_of_mean_plddt:.2f}; "
                              f"mean frac<70 {r.mean_frac_lt70:.4f}; calibration-analysed {r.n_calibration_analysed}"))
    rows.append(dict(section="d2_corr", scope="species_means", outcome="spearman", estimate=d2res["rho"],
                     p_value=d2res["p_rho"], N=len(d2res["sp"])))
    rows.append(dict(section="d2_corr", scope="species_means", outcome="pearson", estimate=d2res["r"],
                     p_value=d2res["p_r"], N=len(d2res["sp"])))
    g = d2res["reg"]
    rows.append(dict(section="d2_regression", scope="protein_level", outcome="meanplddt_per10C",
                     estimate=g["estimate_per10C"], se=g["se_per10C"], ci_lo=g["lo"], ci_hi=g["hi"],
                     N=g["N"], n_species=g["G"],
                     note=f"OLS + ln(length), CR1 SE clustered by species (G={g['G']}, t with G-1 df); "
                          f"ln(length) coef {g['lnL_coef']:.4f} (se {g['lnL_se']:.4f})"))
    summ = pd.DataFrame(rows)
    summ.to_csv(SUM_PATH, index=False, float_format="%.5g")
    print(f"summary: {SUM_PATH}")

    # ---- figure
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
    labels = GENES + ["POOLED all 11", "POOLED 8 non-hinge"]
    n_rows = len(labels)
    for j, g_ in enumerate(GENES):
        y = n_rows - 1 - j
        r = fam[(fam.gene == g_) & (fam.fit == "A")].iloc[0]
        col = "#eb6834" if g_ in HINGE else "#2a78d6"
        ax1.errorbar(r.est, y, xerr=[[r.est - r.lo], [r.hi - r.est]], fmt="o", color=col, ecolor=col,
                     capsize=3, ms=6)
    for j, (label, lab) in enumerate([("all11", "POOLED 11"), ("excl_hinge8", "POOLED 8")]):
        p = pooled_res[("A", label)]
        y = n_rows - 1 - (len(GENES) + j)
        ax1.errorbar(p["mu"], y, xerr=[[p["mu"] - p["lo_dl"]], [p["hi_dl"] - p["mu"]]], fmt="D",
                     color="black", ecolor="black", capsize=4, ms=7)
        ax1.errorbar(p["mu"], y - 0.25, xerr=[[p["mu"] - p["lo_hk"]], [p["hi_hk"] - p["mu"]]], fmt="s",
                     color="grey", ecolor="grey", capsize=4, ms=4)
    ax1.axvline(0, color="grey", ls="--", lw=1.2)
    ax1.set_yticks(range(n_rows))
    ax1.set_yticklabels(list(reversed(labels)))
    ax1.set_ylim(-1, n_rows - 0.3)
    ax1.set_xlabel("Within-phylum slope of mean pLDDT per 10 C growth temp, controlling ln(length), 95% CI")
    ax1.set_title("Fit A per family (orange = hinge; diamonds DL CI, grey squares HK CI)", fontsize=9)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    sp = d2res["sp"].sort_values("growth_temp_C")
    col_map = {"Bacteria": "#2a78d6", "Archaea": "#eb6834", "Eukaryota": "#1a9850"}
    short_name = {"Oleispira antarctica": "O. antarctica", "Bacillus subtilis": "B. subtilis",
                  "Escherichia coli": "E. coli", "Picrophilus torridus": "P. torridus",
                  "Thermus thermophilus": "T. thermophilus", "Saccharomyces cerevisiae": "S. cerevisiae"}
    offsets = [0.012, 0.0, 0.012, 0.0, 0.012, 0.0]   # stagger labels so neighbours do not overlap
    for k, (_, r) in enumerate(sp.iterrows()):
        c = col_map[r.domain]
        ax2.vlines(r.growth_temp_C, r.p25_mean_plddt, r.p75_mean_plddt, color=c, lw=3, alpha=0.5)
        ax2.plot(r.growth_temp_C, r.mean_of_mean_plddt, "o", color=c, ms=7)
        ax2.annotate(f"{short_name[r.species]} ({r.domain[0]})", (r.growth_temp_C, r.p75_mean_plddt),
                     xytext=(0, 6 + 10 * (k % 2)), textcoords="offset points", ha="center",
                     fontsize=8, color="black")
    ax2.set_xlabel("Growth temperature (C)")
    ax2.set_ylabel("Mean pLDDT (species mean; bar = 25th to 75th percentile of proteins)")
    rho_txt = f"Spearman rho {d2res['rho']:+.2f} (p={d2res['p_rho']:.2f}); Pearson r {d2res['r']:+.2f} (p={d2res['p_r']:.2f})"
    ax2.set_title("Dataset 2: random proteome samples, 6 species\n" + rho_txt, fontsize=9)
    ax2.set_xlim(0, 85)
    ax2.set_ylim(min(sp.p25_mean_plddt) - 3, max(sp.p75_mean_plddt) + 6)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    fig.tight_layout()
    os.makedirs(os.path.dirname(FIG), exist_ok=True)
    fig.savefig(FIG, dpi=150)
    plt.close(fig)
    print(f"figure: {FIG}")

    # ---- console report
    pd.set_option("display.width", 220)
    print("\nDataset 1 per family (per 10 C):")
    for fit in ["A", "B", "C", "D"]:
        s = fam[fam.fit == fit]
        print(f"-- {fit}")
        for _, r in s.iterrows():
            print(f"  {r.gene:<6} N={r.N:>4} sp={r.n_species:>4} groups={r.n_groups:>3} "
                  f"{r.est:+.4f} [{r.lo:+.4f}, {r.hi:+.4f}]")
    print("\nPooled (DL estimate; DL normal CI; HK CI; I2):")
    for (fit, label), p in pooled_res.items():
        print(f"  {fit} {label:<12} k={p['k']:>2} mu {p['mu']:+.4f}  DL [{p['lo_dl']:+.4f},{p['hi_dl']:+.4f}]  "
              f"HK [{p['lo_hk']:+.4f},{p['hi_hk']:+.4f}]  I2 {p['I2']:.0f}%  tau2 {p['tau2']:.3g}")
    na = fam[(fam.fit == "A")]
    print(f"\nA slopes > 0: {int((na.est > 0).sum())} of {len(na)};  CI excludes 0: "
          f"{[g_ for g_, lo, hi in zip(na.gene, na.lo, na.hi) if (lo > 0 or hi < 0)]}")
    print("\nDataset 2 species:")
    print(sp.round(3).to_string(index=False))
    print(f"Spearman {d2res['rho']:+.3f} (p {d2res['p_rho']:.3f}); Pearson {d2res['r']:+.3f} (p {d2res['p_r']:.3f})")
    print(f"Protein regression per 10 C: {g['estimate_per10C']:+.4f} [{g['lo']:+.4f}, {g['hi']:+.4f}] "
          f"(N={g['N']}, G={g['G']})")
    print(f"Calibration rows: {d2res['n_cal']}; with model: {len(d2)}; models missing on disk: {d2res['missing']}")


if __name__ == "__main__":
    main()
