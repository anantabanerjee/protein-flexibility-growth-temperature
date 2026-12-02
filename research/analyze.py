"""Analyse the pilot: does GNM compliance fall with growth temperature the way
"corresponding states" predicts?

Usage:  ../.venv/bin/python analyze.py tpiA [gene2 ...]
        (optional, for testing:  --data DIR  where pilot_<gene>.csv lives,
                                 --out DIR   where figures/ and pilot_summary.csv go)

The idea in one paragraph
-------------------------
Real thermal jiggling at temperature T is proportional to T_K * compliance
(T_K = growth temperature in kelvin). If every organism's protein jiggles by the
same amount at its OWN growth temperature, then compliance must go as 1/T_K.
On a log-log plot that is a straight line of slope -1. If the fold's stiffness
does not adapt at all, the slope is 0. So we fit

        ln(compliance) = a + slope * ln(T_K)

and ask which of 0 and -1 the data can rule out.
"""
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import matplotlib

matplotlib.use("Agg")                      # draw to a file, no window needed
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

np.seterr(all="ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
N_BOOT = 2000        # bootstrap resamples
SEED = 0             # fixed so the numbers are the same every run
MIN_PER_PHYLUM = 3   # a phylum needs this many species to say anything about a slope
COLD, HOT = 20, 50   # degrees C; "cold-loving" and "heat-loving" thresholds
COLOURS = {"Bacteria": "#2a78d6", "Archaea": "#eb6834"}


# ----------------------------------------------------------------------------
# Small statistics helpers
# ----------------------------------------------------------------------------
def ols(y, *predictors):
    """Ordinary least squares with an intercept.

    Returns the coefficients in the order the predictors were given
    (the intercept is dropped). NaN if the fit is impossible, e.g. every
    species has the same temperature.
    """
    X = np.column_stack([np.ones(len(y))] + list(predictors))
    if len(y) <= X.shape[1] or np.linalg.matrix_rank(X) < X.shape[1]:
        return np.full(len(predictors), np.nan)
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    return coef[1:]


def demean_within(values, groups):
    """Subtract each group's own mean. This is what "fixed effects" means:
    we only compare species with other species of the same group."""
    return values - pd.Series(values).groupby(np.asarray(groups)).transform("mean").values


def bootstrap(stat, n_rows):
    """Estimate, and a 95% confidence interval by the bootstrap.

    stat(idx) must compute the number we care about using only rows `idx`.
    We re-draw the species list with replacement N_BOOT times, recompute the
    number each time, and take the middle 95% of those answers.
    """
    estimate = stat(np.arange(n_rows))
    if n_rows < 4 or not np.isfinite(estimate):
        return estimate, np.nan, np.nan
    rng = np.random.default_rng(SEED)
    draws = np.array([stat(rng.integers(0, n_rows, n_rows)) for _ in range(N_BOOT)])
    draws = draws[np.isfinite(draws)]
    if len(draws) < 0.9 * N_BOOT:          # too many resamples were degenerate
        return estimate, np.nan, np.nan
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return estimate, lo, hi


def loglog_fit(x, y):
    """Slope of ln(y) against ln(x) with bootstrap CI, plus Spearman rank correlation."""
    lx, ly = np.log(np.asarray(x, float)), np.log(np.asarray(y, float))
    slope, lo, hi = bootstrap(lambda i: ols(ly[i], lx[i])[0], len(lx))
    rho, p = stats.spearmanr(lx, ly) if len(lx) >= 3 else (np.nan, np.nan)
    return dict(n=len(lx), slope=slope, lo=lo, hi=hi, rho=rho, p=p)


def inside(value, fit):
    """Is `value` inside the fit's 95% CI? Returns 'yes', 'no' or 'n/a'."""
    if not (np.isfinite(fit["lo"]) and np.isfinite(fit["hi"])):
        return "n/a"
    return "yes" if fit["lo"] <= value <= fit["hi"] else "no"


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------
def load(gene, data_dir):
    """Read the pilot CSV, keep Bacteria + Archaea, add T_K and the phylum."""
    df = pd.read_csv(os.path.join(data_dir, f"pilot_{gene}.csv"))
    n_all = len(df)
    df = df[df.domain.isin(["Bacteria", "Archaea"])].copy()
    cols = ["ogt", "n", "compliance", "compliance_median", "contacts", "rg"]
    df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=cols)
    df = df[(df[cols[1:]] > 0).all(axis=1)].reset_index(drop=True)
    df["T_K"] = df.ogt + 273.15
    df["compactness"] = df.rg / df.n ** (1 / 3)   # Rg of a compact globule grows as n^(1/3)

    # Taxonomy lives in the growth-temperature table (always the project's copy).
    tax = pd.read_csv(os.path.join(HERE, "data", "temperature_data.tsv"), sep="\t",
                      usecols=["taxid", "phylum", "class", "order", "family", "genus"])
    df = df.merge(tax.drop_duplicates("taxid"), on="taxid", how="left")
    return df, n_all


# ----------------------------------------------------------------------------
# The analysis for one gene
# ----------------------------------------------------------------------------
def analyse(gene, data_dir, out_dir):
    df, n_all = load(gene, data_dir)
    n = len(df)
    lT, lC, lN = np.log(df.T_K.values), np.log(df.compliance.values), np.log(df.n.values)
    is_arch = (df.domain == "Archaea").values.astype(float)
    fits = {}

    # 2. Simple log-log fits against T_K
    fits["main"] = loglog_fit(df.T_K, df.compliance)
    fits["median"] = loglog_fit(df.T_K, df.compliance_median)
    fits["contacts"] = loglog_fit(df.T_K, df.contacts)
    fits["compact"] = loglog_fit(df.T_K, df.compactness)

    # 3. Longer proteins have different compliance, so let length explain what it can
    s, lo, hi = bootstrap(lambda i: ols(lC[i], lT[i], lN[i])[0], n)
    fits["length"] = dict(n=n, slope=s, lo=lo, hi=hi, rho=np.nan, p=np.nan)

    # 4a. Bacteria only
    bac = df[df.domain == "Bacteria"]
    fits["bacteria"] = loglog_fit(bac.T_K, bac.compliance)

    # 4b. Let Archaea sit on their own parallel line (domain indicator)
    s, lo, hi = bootstrap(lambda i: ols(lC[i], lT[i], is_arch[i])[0], n)
    fits["domain"] = dict(n=n, slope=s, lo=lo, hi=hi, rho=np.nan, p=np.nan)

    # 4c. Phylum fixed effects: compare species only with others of the same phylum
    counts = df.phylum.value_counts()
    big = df.phylum.isin(counts[counts >= MIN_PER_PHYLUM].index).values
    pT, pC, pG = lT[big], lC[big], df.phylum.values[big]
    n_phyla = len(set(pG))

    def within_slope(i):
        x, y = demean_within(pT[i], pG[i]), demean_within(pC[i], pG[i])
        return (x @ y) / (x @ x) if (x @ x) > 1e-12 else np.nan

    if n_phyla >= 1 and big.sum() > n_phyla + 2:
        s, lo, hi = bootstrap(within_slope, int(big.sum()))
    else:
        s = lo = hi = np.nan
    fits["phylum"] = dict(n=int(big.sum()), slope=s, lo=lo, hi=hi, rho=np.nan, p=np.nan)

    # Outliers: species far from the main line (more than 3 robust standard deviations)
    slope = fits["main"]["slope"]
    intercept = lC.mean() - slope * lT.mean() if np.isfinite(slope) else lC.mean()
    resid = lC - (intercept + (slope if np.isfinite(slope) else 0) * lT)
    robust_sd = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    outliers = df[np.abs(resid - np.median(resid)) > 3 * robust_sd] if robust_sd > 0 else df.iloc[:0]

    # ---------------- 1 + 5. Printed report ----------------
    dom = df.domain.value_counts()
    n_cold, n_hot = int((df.ogt <= COLD).sum()), int((df.ogt >= HOT).sum())
    print("=" * 78)
    print(f"{gene}: {n} species kept (Bacteria {dom.get('Bacteria', 0)}, "
          f"Archaea {dom.get('Archaea', 0)}); {n_all - n} dropped (Eukaryota or bad values)")
    print(f"OGT range {df.ogt.min():.1f} to {df.ogt.max():.1f} C (median {df.ogt.median():.1f}); "
          f"{n_cold} species with OGT<={COLD}, {n_hot} with OGT>={HOT}")
    print(f"protein length n: {df.n.min()} to {df.n.max()} (median {df.n.median():.0f}); "
          f"phylum fit uses {fits['phylum']['n']} species in {n_phyla} phyla "
          f"with >={MIN_PER_PHYLUM} species")
    print()
    print("Slopes of ln(y) against ln(T_K). Corresponding states predicts -1 for compliance.")
    print(f"{'fit':<44}{'n':>5}{'slope':>8}  {'95% CI':<18}{'rho':>7}{'p':>10}")
    print("-" * 92)
    labels = [("main", "compliance (main fit)"),
              ("median", "compliance_median"),
              ("contacts", "contacts per residue"),
              ("compact", "compactness rg/n^(1/3)"),
              ("length", "compliance, controlling for ln(n)"),
              ("bacteria", "compliance, Bacteria only"),
              ("domain", "compliance, with domain indicator"),
              ("phylum", "compliance, within phylum (fixed effects)")]
    for key, label in labels:
        f = fits[key]
        ci = f"[{f['lo']:+.2f}, {f['hi']:+.2f}]"
        rho = f"{f['rho']:+.2f}" if np.isfinite(f["rho"]) else "-"
        p = f"{f['p']:.2g}" if np.isfinite(f["p"]) else "-"
        print(f"{label:<44}{f['n']:>5}{f['slope']:>+8.2f}  {ci:<18}{rho:>7}{p:>10}")
    print()
    m, ph = fits["main"], fits["phylum"]
    print(f"VERDICT {gene}: main fit slope {m['slope']:+.2f}: 0 inside CI? {inside(0, m)}; "
          f"-1 inside CI? {inside(-1, m)} | within-phylum slope {ph['slope']:+.2f}: "
          f"0 inside CI? {inside(0, ph)}; -1 inside CI? {inside(-1, ph)}")

    # Honest warnings about what the data cannot support
    if n_cold < 5 or n_hot < 5:
        print(f"WARNING: only {n_cold} cold (<={COLD} C) and {n_hot} hot (>={HOT} C) species; "
              "the slope leans on very few points at the ends of the temperature range.")
    if dom.get("Archaea", 0) < 3:
        print("WARNING: fewer than 3 Archaea; the domain-indicator fit says little.")
    if len(outliers):
        print(f"Outliers (>3 robust SD from the main line): {len(outliers)}")
        for _, r in outliers.iterrows():
            print(f"   {r.acc}  {str(r.organism)[:40]:<40} OGT {r.ogt:.0f} C  n={r.n}  "
                  f"compliance {r.compliance:.3f}")
    else:
        print("Outliers (>3 robust SD from the main line): none")

    # ---------------- 6. Figure ----------------
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)
    fig_path = os.path.join(fig_dir, f"pilot_{gene}.png")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))

    grid_c = np.linspace(df.ogt.min() - 2, df.ogt.max() + 2, 200)
    grid_k = grid_c + 273.15
    med_T, med_C = np.median(df.T_K), np.median(df.compliance)
    for d, colour in COLOURS.items():
        sub = df[df.domain == d]
        if len(sub):
            ax1.scatter(sub.ogt, sub.compliance, s=22, color=colour, alpha=0.75,
                        edgecolor="white", linewidth=0.4, label=f"{d} (n={len(sub)})")
            ax2.scatter(sub.ogt, sub.T_K * sub.compliance / np.median(df.T_K * df.compliance),
                        s=22, color=colour, alpha=0.75, edgecolor="white", linewidth=0.4,
                        label=f"{d} (n={len(sub)})")
    if np.isfinite(slope):
        ax1.plot(grid_c, np.exp(intercept) * grid_k ** slope, color="black", lw=1.8,
                 label=f"fit: slope {slope:+.2f} [{m['lo']:+.2f}, {m['hi']:+.2f}]")
    ax1.plot(grid_c, np.full_like(grid_c, med_C), color="grey", ls="--", lw=1.2,
             label="slope 0 (no adaptation)")
    ax1.plot(grid_c, med_C * (grid_k / med_T) ** -1.0, color="#1a9850", ls="--", lw=1.2,
             label="slope -1 (corresponding states)")
    ax1.set_xlabel("Organism growth temperature (°C)")
    ax1.set_ylabel("GNM compliance (mean fluctuation per kT/spring)")
    ax1.set_title("Structural compliance")
    ax1.legend(fontsize=8, frameon=False)

    ax2.axhline(1, color="#1a9850", ls="--", lw=1.2, label="corresponding states (flat)")
    ax2.set_xlabel("Organism growth temperature (°C)")
    ax2.set_ylabel("T × compliance, relative to median")
    ax2.set_title("Predicted flexibility at own growth temperature")
    ax2.legend(fontsize=8, frameon=False)
    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.suptitle(f"{gene}: GNM compliance vs growth temperature (n = {n} species)")
    fig.tight_layout()
    fig.savefig(fig_path, dpi=200)
    plt.close(fig)
    print(f"figure: {fig_path}")

    # ---------------- 7. One summary row ----------------
    row = dict(gene=gene, n=n, n_bacteria=int(dom.get("Bacteria", 0)),
               n_archaea=int(dom.get("Archaea", 0)), ogt_min=df.ogt.min(), ogt_max=df.ogt.max(),
               n_cold=n_cold, n_hot=n_hot, n_outliers=len(outliers))
    for key, _ in labels:
        f = fits[key]
        row.update({f"{key}_slope": f["slope"], f"{key}_lo": f["lo"], f"{key}_hi": f["hi"]})
        if key in ("main", "median", "contacts", "compact"):
            row.update({f"{key}_rho": f["rho"], f"{key}_p": f["p"]})
    row.update(phylum_n=ph["n"], n_phyla=n_phyla,
               main_ci_has_0=inside(0, m), main_ci_has_minus1=inside(-1, m),
               phylum_ci_has_0=inside(0, ph), phylum_ci_has_minus1=inside(-1, ph))
    return row


def save_summary(rows, out_dir):
    """Add these genes to pilot_summary.csv, replacing older rows for the same gene."""
    path = os.path.join(out_dir, "data", "pilot_summary.csv")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    new = pd.DataFrame(rows)
    if os.path.exists(path):
        old = pd.read_csv(path)
        new = pd.concat([old[~old.gene.isin(new.gene)], new], ignore_index=True)
    new.to_csv(path, index=False, float_format="%.4g")
    print(f"summary: {path}")


def main(argv):
    data_dir, out_dir, genes = os.path.join(HERE, "data"), HERE, []
    args = list(argv)
    while args:
        a = args.pop(0)
        if a == "--data":
            data_dir = args.pop(0)
        elif a == "--out":
            out_dir = args.pop(0)
        else:
            genes.append(a)
    if not genes:
        sys.exit(__doc__)
    rows = []
    for gene in genes:
        if not os.path.exists(os.path.join(data_dir, f"pilot_{gene}.csv")):
            print(f"{gene}: no file pilot_{gene}.csv in {data_dir} (run pilot.py {gene} first)")
            continue
        rows.append(analyse(gene, data_dir, out_dir))
    if rows:
        save_summary(rows, out_dir)


if __name__ == "__main__":
    main(sys.argv[1:])
