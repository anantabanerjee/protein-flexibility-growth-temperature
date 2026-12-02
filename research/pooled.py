"""Pooled within-phylum slope across protein families (Task A).

Usage:  ../.venv/bin/python pooled.py
Reuses short.py (filters, within_stat, MIN_GROUP, LEN_TOL) and analyze.py (load, N_BOOT, SEED).
analyze.bootstrap does not return its draws, so the same resampling (default_rng(SEED),
N_BOOT draws, same index generator) is reimplemented here with the draws kept.
Per family: estimate, SE = SD of draws, 95% percentile CI.
Pooling: DerSimonian-Laird (normal CI) and Hartung-Knapp-Sidik-Jonkman-style t interval
(plain HK, no max(1, .) truncation of the variance factor).
Outputs: data/pooled_summary.csv, figures/pooled_forest.png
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
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import short as S  # noqa: E402

DATA_DIR = os.path.join(HERE, "data")
GENES = ["tpiA", "adk", "gmk", "cmk", "rnhA", "efp", "frr", "pth", "pgk", "ndk", "ppa"]
HINGE = ["adk", "pgk", "frr"]
SETS = {"all11": GENES, "excl_hinge": [g for g in GENES if g not in HINGE]}


def prep(gene):
    """Same filters as short.analyse: Bacteria only, length within LEN_TOL of family median."""
    df, _ = A.load(gene, DATA_DIR)
    bac = df[df.domain == "Bacteria"].copy().reset_index(drop=True)
    ref = bac.n.median()
    keep = bac[~((bac.n - ref).abs() / ref > S.LEN_TOL)].reset_index(drop=True)
    return keep


def family_fit(keep):
    """Phylum fixed-effects slope (short.py 'c' fit) with the bootstrap draws kept."""
    lT = np.log(keep.T_K.values)
    lC = np.log(keep.compliance.values)
    lN = np.log(keep.n.values)
    G = keep["phylum"].values
    counts = pd.Series(G).value_counts()
    ok = np.array([pd.notna(g) and counts.get(g, 0) >= S.MIN_GROUP for g in G])
    Gs = G[ok]
    n = int(ok.sum())
    stat = S.within_stat(lT[ok], lC[ok], lN[ok], Gs)
    est = stat(np.arange(n))
    rng = np.random.default_rng(A.SEED)
    raw = np.array([stat(rng.integers(0, n, n)) for _ in range(A.N_BOOT)])
    draws = raw[np.isfinite(raw)]
    if len(draws) < 0.9 * A.N_BOOT:
        raise RuntimeError("too many degenerate resamples")
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return dict(est=est, se=np.std(draws, ddof=1), lo=lo, hi=hi, n_species=n,
                n_groups=len(set(Gs)), draws=draws)


def pool(est, se):
    est, se = np.asarray(est, float), np.asarray(se, float)
    k = len(est)
    w = 1 / se ** 2
    fe = (w * est).sum() / w.sum()
    Q = (w * (est - fe) ** 2).sum()
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - (k - 1)) / C)
    ws = 1 / (se ** 2 + tau2)
    mu = (ws * est).sum() / ws.sum()
    se_dl = np.sqrt(1 / ws.sum())
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0.0
    z = stats.norm.ppf(0.975)
    var_hk = (ws * (est - mu) ** 2).sum() / ((k - 1) * ws.sum())
    se_hk = np.sqrt(var_hk)
    t = stats.t.ppf(0.975, k - 1)
    return dict(k=k, mu=mu, se_dl=se_dl, lo_dl=mu - z * se_dl, hi_dl=mu + z * se_dl,
                se_hk=se_hk, lo_hk=mu - t * se_hk, hi_hk=mu + t * se_hk,
                tau2=tau2, I2=I2, Q=Q, d_dl=(mu + 1) / se_dl, d_hk=(mu + 1) / se_hk)


def main():
    fam = {}
    for g in GENES:
        keep = prep(g)
        fam[g] = family_fit(keep)
        f = fam[g]
        print(f"{g:<6} N={len(keep)} species={f['n_species']} groups={f['n_groups']} "
              f"est {f['est']:+.4f} se {f['se']:.4f} CI [{f['lo']:+.4f}, {f['hi']:+.4f}]")

    # check against short_summary.csv (phylum fit c)
    short = pd.read_csv(os.path.join(DATA_DIR, "short_summary.csv")).set_index("gene")
    print("\nCheck vs data/short_summary.csv (c_slope, c_lo, c_hi):")
    for g in GENES:
        r = short.loc[g]
        d = fam[g]
        dif = max(abs(d["est"] - r.c_slope), abs(d["lo"] - r.c_lo), abs(d["hi"] - r.c_hi))
        flag = "  <-- differs > 0.03" if abs(d["est"] - r.c_slope) > 0.03 else ""
        print(f"  {g:<6} est {d['est']:+.4f} vs {r.c_slope:+.4f}; lo {d['lo']:+.4f} vs {r.c_lo:+.4f}; "
              f"hi {d['hi']:+.4f} vs {r.c_hi:+.4f}; max|diff| {dif:.2g}{flag}")

    rows, pooled = [], {}
    for g in GENES:
        f = fam[g]
        rows.append(dict(row_type="family", analysis="", gene=g, n_species=f["n_species"],
                         n_groups=f["n_groups"], slope=f["est"], se=f["se"], ci_lo=f["lo"],
                         ci_hi=f["hi"], ci_hk_lo=np.nan, ci_hk_hi=np.nan, k=np.nan, tau2=np.nan,
                         I2=np.nan, dist_from_minus1_se=np.nan, dist_from_minus1_se_hk=np.nan))
    for label, sel in SETS.items():
        p = pool([fam[g]["est"] for g in sel], [fam[g]["se"] for g in sel])
        pooled[label] = p
        rows.append(dict(row_type="pooled_DL_normal", analysis=label, gene="POOLED", n_species=np.nan,
                         n_groups=np.nan, slope=p["mu"], se=p["se_dl"], ci_lo=p["lo_dl"],
                         ci_hi=p["hi_dl"], ci_hk_lo=p["lo_hk"], ci_hk_hi=p["hi_hk"], k=p["k"],
                         tau2=p["tau2"], I2=p["I2"], dist_from_minus1_se=p["d_dl"],
                         dist_from_minus1_se_hk=p["d_hk"]))

    out = pd.DataFrame(rows)
    out_path = os.path.join(DATA_DIR, "pooled_summary.csv")
    out.to_csv(out_path, index=False, float_format="%.4g")
    print(f"\nsummary: {out_path}")
    for label, p in pooled.items():
        print(f"\n{label} (k={p['k']}): pooled {p['mu']:+.4f}")
        print(f"  DL normal CI  [{p['lo_dl']:+.4f}, {p['hi_dl']:+.4f}]  SE {p['se_dl']:.4f}")
        print(f"  HK t CI       [{p['lo_hk']:+.4f}, {p['hi_hk']:+.4f}]  SE {p['se_hk']:.4f}")
        print(f"  tau2 {p['tau2']:.4g}  I2 {p['I2']:.1f}%  Q {p['Q']:.3g}")
        print(f"  distance from -1: {p['d_dl']:+.2f} SE (normal), {p['d_hk']:+.2f} SE (HK)")

    # forest plot
    labels = GENES + ["POOLED all11", "POOLED excl. hinge"]
    fig, ax = plt.subplots(figsize=(8.5, 6.2))
    n_rows = len(labels)
    for j, g in enumerate(GENES):
        y = n_rows - 1 - j
        f = fam[g]
        col = "#eb6834" if g in HINGE else "#2a78d6"
        ax.errorbar(f["est"], y, xerr=[[f["est"] - f["lo"]], [f["hi"] - f["est"]]], fmt="o",
                    color=col, ecolor=col, capsize=3, ms=6)
    for j, (label, sel) in enumerate([("all11", None), ("excl_hinge", None)]):
        p = pooled[label]
        y = n_rows - 1 - (len(GENES) + j)
        ax.errorbar(p["mu"], y, xerr=[[p["mu"] - p["lo_dl"]], [p["hi_dl"] - p["mu"]]], fmt="D",
                    color="black", ecolor="black", capsize=4, ms=7)
        ax.errorbar(p["mu"], y - 0.22, xerr=[[p["mu"] - p["lo_hk"]], [p["hi_hk"] - p["mu"]]],
                    fmt="s", color="grey", ecolor="grey", capsize=4, ms=5)
    ax.axvline(0, color="grey", ls="--", lw=1.2)
    ax.axvline(-1, color="#1a9850", ls="--", lw=1.2)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(list(reversed(labels)))
    ax.set_ylim(-1, n_rows - 0.2)
    ax.set_xlabel("Within-phylum slope of ln(compliance) against ln(T_K), controlling ln(n)")
    ax.set_title("Pooled flexibility-temperature slope (orange = hinge; diamonds DL normal CI, "
                 "squares HK CI)", fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig_path = os.path.join(HERE, "figures", "pooled_forest.png")
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)
    print(f"figure: {fig_path}")


if __name__ == "__main__":
    main()
