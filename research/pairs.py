"""
pairs.py -- phylogeny-controlled test of the "corresponding states" hypothesis.

Usage:   ../.venv/bin/python pairs.py [gene ...]
         (no genes given = every data/pilot_<gene>.csv that exists)
         optional: --data-dir DIR  --fig-dir DIR   (used for testing on synthetic data)

THE QUESTION
    Thermal fluctuation of a protein at the organism's own growth temperature is
    proportional to  T_K * compliance.  If evolution keeps that product constant
    ("corresponding states"), then   ln(compliance) = const - 1 * ln(T_K),
    i.e. a slope of -1.  A slope of 0 means the backbone does not adapt at all.

THE PROBLEM
    Species are not independent points.  Hot species sit in a few lineages
    (Archaea, Thermotogae, ...).  A plain regression over all species can be
    driven by "which lineage are you in" rather than by temperature.

THE FIXES USED HERE (no phylogenetic tree needed, only NCBI taxonomy)
    1. Sister pairs: compare two close relatives (same genus, or same family) that
       live at different temperatures.  Whatever they inherited from their common
       ancestor cancels in the difference.  Each pair is one independent "natural
       experiment".
    2. Hierarchical demeaning: subtract the group mean (phylum, class, ..., genus)
       from both variables before regressing, so only differences *inside* a
       group count.  Tighter group = stricter control.
    3. Pool the sister pairs of all genes; also summarise the per-gene slopes.

Outputs: data/pairs_all.csv, data/pairs_summary.csv, figures/pairs.png, printed verdict.
"""
import argparse
import glob
import os
import sys
import warnings

warnings.filterwarnings("ignore")  # keep the printed report clean

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")  # draw to file, no window needed
import matplotlib.pyplot as plt
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
RANKS = ["phylum", "class", "order", "family", "genus"]  # loose -> tight
MIN_DOGT = 10.0      # a pair must differ by at least this many deg C
MIN_GROUP = 3        # demeaning uses groups with at least this many species
N_BOOT = 2000        # bootstrap resamples
SEED = 12345         # fixed seed -> same numbers every run
MIN_PAIRS = 3        # below this we do not report a slope at all


def merge_by_gene(new, path, drop=()):
    """Rows for the genes in `new` replace their old rows in place; other genes' rows are kept;
    genes not in the file yet are appended. Rows whose gene is in `drop` (e.g. POOLED) are removed."""
    if not os.path.exists(path):
        return new
    old = pd.read_csv(path)
    old = old[~old.gene.isin(list(drop))]
    order = list(old.gene) + [g for g in new.gene if g not in set(old.gene)]
    combined = pd.concat([old, new], ignore_index=True).drop_duplicates("gene", keep="last")
    return combined.set_index("gene").loc[order].reset_index()


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------
def load_taxonomy(data_dir):
    """Table taxid -> phylum/class/order/family/genus (one row per taxid)."""
    tax = pd.read_csv(os.path.join(data_dir, "temperature_data.tsv"), sep="\t")
    return tax.drop_duplicates("taxid")[["taxid"] + RANKS]


def load_gene(gene, data_dir, tax):
    """Read one gene's table, keep prokaryotes, attach taxonomy and log columns."""
    df = pd.read_csv(os.path.join(data_dir, "pilot_%s.csv" % gene))
    df = df[df["domain"].isin(["Bacteria", "Archaea"])].copy()
    df = df[(df["compliance"] > 0) & (df["n"] > 0) & df["ogt"].notna()]
    df = df.drop_duplicates("taxid")           # one protein per species
    df = df.merge(tax, on="taxid", how="left")
    df["gene"] = gene
    df["ln_c"] = np.log(df["compliance"])
    df["ln_T"] = np.log(df["ogt"] + 273.15)     # absolute temperature
    df["ln_n"] = np.log(df["n"])
    # Length adjustment: longer chains are floppier for trivial reasons, so remove
    # the part of ln(compliance) that is predicted by ln(length) within this gene.
    if len(df) >= 3 and df["ln_n"].std() > 0:
        b, a = np.polyfit(df["ln_n"], df["ln_c"], 1)
        df["ln_c_adj"] = df["ln_c"] - (a + b * df["ln_n"])
    else:
        df["ln_c_adj"] = df["ln_c"] - df["ln_c"].mean()
    return df.reset_index(drop=True)


# ----------------------------------------------------------------------------
# 1. Sister pairs
# ----------------------------------------------------------------------------
def greedy_pairs(group):
    """Sort by OGT, pair coldest with hottest, 2nd coldest with 2nd hottest, ...
    Stop as soon as the temperature gap drops below MIN_DOGT.
    Returns a list of (cold_row_index, hot_row_index)."""
    g = group.sort_values("ogt")
    idx = list(g.index)
    out = []
    lo, hi = 0, len(idx) - 1
    while lo < hi and g.loc[idx[hi], "ogt"] - g.loc[idx[lo], "ogt"] >= MIN_DOGT:
        out.append((idx[lo], idx[hi]))
        lo += 1
        hi -= 1
    return out


def make_pairs(df):
    """Build the non-overlapping sister pairs for one gene.
    First inside each genus; then inside each family using only the species
    that were NOT used in a genus pair.  Every species appears at most once."""
    rows, used = [], set()
    for rank in ["genus", "family"]:
        pool = df[~df.index.isin(used) & df[rank].notna()]
        for taxon, group in pool.groupby(rank):
            if len(group) < 2:
                continue
            for i_cold, i_hot in greedy_pairs(group):
                used.update([i_cold, i_hot])
                c, h = df.loc[i_cold], df.loc[i_hot]
                rows.append(dict(
                    gene=c["gene"], level=rank, taxon=int(taxon),
                    # cluster label for the pooled bootstrap: pairs sharing this
                    # label (same genus, or same family for family-level pairs)
                    # are treated as one block because they share ancestry
                    cluster="%s:%d" % (rank, int(taxon)),
                    acc_cold=c["acc"], organism_cold=c["organism"], ogt_cold=c["ogt"],
                    acc_hot=h["acc"], organism_hot=h["organism"], ogt_hot=h["ogt"],
                    d_ogt=h["ogt"] - c["ogt"],
                    # all differences are HOT minus COLD
                    d_lnT=h["ln_T"] - c["ln_T"],
                    d_lnC=h["ln_c"] - c["ln_c"],
                    d_lnN=h["ln_n"] - c["ln_n"],
                    d_lnC_adj=h["ln_c_adj"] - c["ln_c_adj"],
                ))
    cols = ["gene", "level", "taxon", "cluster", "acc_cold", "organism_cold", "ogt_cold",
            "acc_hot", "organism_hot", "ogt_hot", "d_ogt", "d_lnT", "d_lnC", "d_lnN",
            "d_lnC_adj"]
    return pd.DataFrame(rows, columns=cols)


def origin_slope_boot(x, y, clusters=None, seed=SEED):
    """Slope of y on x for a line forced through (0,0):  b = sum(xy) / sum(xx).
    Through the origin because a pair with zero temperature difference should
    show zero compliance difference.

    Bootstrap CI: resample the pairs with replacement N_BOOT times.  If
    `clusters` is given, whole clusters are resampled together (cluster
    bootstrap), which respects the fact that pairs in a cluster are related.
    Returns (slope, lo95, hi95, bootstrap_SE)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < MIN_PAIRS:
        return (np.nan,) * 4
    if clusters is None:
        clusters = np.arange(len(x))
    # Per-cluster sums are all we need: resampling clusters = resampling these sums.
    codes = pd.factorize(np.asarray(clusters))[0]
    k = codes.max() + 1
    sxy = np.bincount(codes, x * y, k)
    sxx = np.bincount(codes, x * x, k)
    slope = sxy.sum() / sxx.sum()
    if k < MIN_PAIRS:
        return slope, np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, k, size=(N_BOOT, k))
    boots = sxy[pick].sum(1) / sxx[pick].sum(1)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return slope, lo, hi, boots.std(ddof=1)


def sign_test(d):
    """How often is the hotter species stiffer (compliance difference < 0)?
    Under 'no effect' this is a fair coin, so use a two-sided binomial test.
    Returns (number stiffer, number of non-tied pairs, fraction, p)."""
    d = np.asarray(d, float)
    d = d[d != 0]
    n, k = len(d), int((d < 0).sum())
    if n == 0:
        return 0, 0, np.nan, np.nan
    return k, n, k / n, stats.binomtest(k, n, 0.5, alternative="two-sided").pvalue


def pair_stats(pairs, clusters=None):
    """All sister-pair numbers for one set of pairs (one gene, or pooled)."""
    out = dict(n_pairs=len(pairs),
               n_genus_pairs=int((pairs["level"] == "genus").sum()),
               n_family_pairs=int((pairs["level"] == "family").sum()),
               median_d_ogt=pairs["d_ogt"].median() if len(pairs) else np.nan)
    for tag, col in [("", "d_lnC"), ("_adj", "d_lnC_adj")]:
        s, lo, hi, se = origin_slope_boot(pairs["d_lnT"], pairs[col], clusters)
        k, n, frac, p = sign_test(pairs[col])
        out.update({"pair_slope" + tag: s, "pair_lo" + tag: lo, "pair_hi" + tag: hi,
                    "pair_se" + tag: se, "n_hot_stiffer" + tag: k,
                    "frac_hot_stiffer" + tag: frac, "sign_p" + tag: p})
    return out


# ----------------------------------------------------------------------------
# 2. Hierarchical demeaning
# ----------------------------------------------------------------------------
def raw_slope_boot(df, seed=SEED):
    """Ordinary regression of ln(compliance) on ln(T_K) over all species, with
    species-level bootstrap.  This is the *uncontrolled* number for comparison."""
    # subtract each gene's own mean first, so that stacking several genes does
    # not mix up "gene A is floppier than gene B" with a temperature trend
    x = (df["ln_T"] - df.groupby("gene")["ln_T"].transform("mean")).values
    y = (df["ln_c"] - df.groupby("gene")["ln_c"].transform("mean")).values
    if len(x) < 5:
        return (np.nan,) * 3
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, len(x), size=(N_BOOT, len(x)))
    xb, yb = x[pick], y[pick]
    xb = xb - xb.mean(1, keepdims=True)
    yb = yb - yb.mean(1, keepdims=True)
    boots = (xb * yb).sum(1) / (xb * xb).sum(1)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return np.polyfit(x, y, 1)[0], lo, hi


def demeaned_slope_boot(df, rank, seed=SEED):
    """Slope of ln(compliance) on ln(T_K) using only variation INSIDE groups.

    For every group at this rank (e.g. every family) with >= MIN_GROUP species
    we subtract the group's mean from both variables, then fit one common slope.
    A group that is simply 'hot and floppy' on average can no longer move the
    slope; only hot-vs-cold members of the same group can.  Groups can come from
    several genes at once (then a group is gene+taxon and the bootstrap cluster
    is the taxon).  CI: cluster bootstrap that resamples whole taxa.
    Returns (slope, lo, hi, n_species, n_groups)."""
    d = df[df[rank].notna()]
    size = d.groupby(["gene", rank])["ln_c"].transform("size")
    d = d[size >= MIN_GROUP]
    if len(d) == 0:
        return np.nan, np.nan, np.nan, 0, 0
    grp = d.groupby(["gene", rank])
    x = (d["ln_T"] - grp["ln_T"].transform("mean")).values
    y = (d["ln_c"] - grp["ln_c"].transform("mean")).values
    codes = pd.factorize(d[rank])[0]
    k = codes.max() + 1
    sxy = np.bincount(codes, x * y, k)
    sxx = np.bincount(codes, x * x, k)
    if sxx.sum() <= 0:
        return np.nan, np.nan, np.nan, len(d), k
    slope = sxy.sum() / sxx.sum()
    if k < 3:
        return slope, np.nan, np.nan, len(d), k
    rng = np.random.default_rng(seed)
    pick = rng.integers(0, k, size=(N_BOOT, k))
    den = sxx[pick].sum(1)
    boots = sxy[pick].sum(1)[den > 0] / den[den > 0]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return slope, lo, hi, len(d), k


def demean_stats(df):
    """Raw slope, then the slope under tighter and tighter taxonomic control."""
    out = {}
    s, lo, hi = raw_slope_boot(df)
    out.update(raw_slope=s, raw_lo=lo, raw_hi=hi)
    for rank in RANKS:
        s, lo, hi, n, k = demeaned_slope_boot(df, rank)
        out.update({"%s_slope" % rank: s, "%s_lo" % rank: lo, "%s_hi" % rank: hi,
                    "%s_n" % rank: n, "%s_groups" % rank: k})
    return out


# ----------------------------------------------------------------------------
# 3. Combining genes
# ----------------------------------------------------------------------------
def meta_summary(summary):
    """Simple across-gene summary of the per-gene sister-pair slopes.
    - plain mean and SD of the slopes (each gene counts once);
    - inverse-variance weighted mean (precise genes count more), with 95% CI;
    - DerSimonian-Laird random-effects mean, which widens the CI if genes
      genuinely disagree with each other (tau = between-gene SD)."""
    g = summary[np.isfinite(summary["pair_slope"]) & np.isfinite(summary["pair_se"])
                & (summary["pair_se"] > 0)]
    out = dict(meta_n_genes=len(g))
    if len(g) == 0:
        return out
    b, v = g["pair_slope"].values, g["pair_se"].values ** 2
    out["meta_mean"] = b.mean()
    out["meta_sd"] = b.std(ddof=1) if len(b) > 1 else np.nan
    w = 1 / v
    ivw = (w * b).sum() / w.sum()
    se = np.sqrt(1 / w.sum())
    out.update(meta_ivw=ivw, meta_ivw_lo=ivw - 1.96 * se, meta_ivw_hi=ivw + 1.96 * se)
    if len(b) > 1:
        q = (w * (b - ivw) ** 2).sum()                       # heterogeneity statistic
        tau2 = max(0.0, (q - (len(b) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
        wr = 1 / (v + tau2)
        re = (wr * b).sum() / wr.sum()
        se_re = np.sqrt(1 / wr.sum())
        out.update(meta_re=re, meta_re_lo=re - 1.96 * se_re, meta_re_hi=re + 1.96 * se_re,
                   meta_tau=np.sqrt(tau2))
    return out


# ----------------------------------------------------------------------------
# Reporting
# ----------------------------------------------------------------------------
def ci_text(s, lo, hi):
    """'slope [lo, hi]' plus a plain statement about 0 and -1."""
    if not np.isfinite(s):
        return "not estimable (too few pairs/groups)"
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "%+.3f (no CI: too few independent units)" % s
    in0 = "INSIDE" if lo <= 0 <= hi else "outside"
    in1 = "INSIDE" if lo <= -1 <= hi else "outside"
    return "%+.3f  95%% CI [%+.3f, %+.3f]   0 is %s, -1 is %s" % (s, lo, hi, in0, in1)


def sign_text(k, n, frac, p):
    if not n:
        return "no pairs"
    return "hotter species stiffer in %d/%d pairs (%.0f%%), sign-test p = %.3g" % (
        k, n, 100 * frac, p)


def print_block(name, r):
    """Print the verdict for one gene (or the pooled row)."""
    n = r["n_pairs"]
    print("\n=== %s ===" % name)
    print("species (prokaryotes): %d    sister pairs with dOGT >= %g C: %d "
          "(%d within genus, %d within family; median dOGT %.1f C)"
          % (r["n_species"], MIN_DOGT, n, r["n_genus_pairs"], r["n_family_pairs"],
             r["median_d_ogt"] if n else float("nan")))
    if n < 10:
        print("  WARNING: fewer than 10 pairs -- the slope, CI and sign test below are"
              " too weak to support any conclusion on their own")
    print("  sister-pair slope            : " + ci_text(r["pair_slope"], r["pair_lo"], r["pair_hi"]))
    print("  sign test                    : " + sign_text(r["n_hot_stiffer"], n,
                                                           r["frac_hot_stiffer"], r["sign_p"]))
    print("  sister-pair slope, length-adj: " + ci_text(r["pair_slope_adj"], r["pair_lo_adj"],
                                                         r["pair_hi_adj"]))
    print("  sign test, length-adj        : " + sign_text(r["n_hot_stiffer_adj"], n,
                                                           r["frac_hot_stiffer_adj"],
                                                           r["sign_p_adj"]))
    print("  slope as the taxonomic control gets tighter (groups with >= %d species):" % MIN_GROUP)
    print("    %-22s: %s" % ("no control (raw)", ci_text(r["raw_slope"], r["raw_lo"], r["raw_hi"])))
    for rank in RANKS:
        label = "within %s (n=%d, g=%d)" % (rank, r["%s_n" % rank], r["%s_groups" % rank])
        print("    %-22s: %s" % (label, ci_text(r["%s_slope" % rank], r["%s_lo" % rank],
                                                r["%s_hi" % rank])))


def make_figure(pairs, summary, pooled, path):
    """Left: every pair. Right: forest plot of per-gene slopes + pooled."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.5))

    # --- left: scatter of pair differences ---
    genes = list(summary["gene"])
    cmap = plt.get_cmap("tab20")
    for i, g in enumerate(genes):
        p = pairs[pairs["gene"] == g]
        for level, marker in [("genus", "o"), ("family", "^")]:
            q = p[p["level"] == level]
            ax1.scatter(q["d_lnT"], q["d_lnC"], s=22, marker=marker, color=cmap(i % 20),
                        alpha=0.75, linewidths=0, label=g if level == "genus" else None)
    xmax = max(pairs["d_lnT"].max() * 1.08, 0.05) if len(pairs) else 0.2
    xs = np.array([0, xmax])
    ax1.plot(xs, 0 * xs, "k--", lw=1)
    ax1.plot(xs, -1 * xs, "k--", lw=1)
    ax1.text(xmax, 0, " slope 0", va="bottom", ha="right", fontsize=8)
    ax1.text(xmax, -xmax, " slope -1", va="top", ha="right", fontsize=8)
    if np.isfinite(pooled["pair_slope"]):
        ax1.plot(xs, pooled["pair_slope"] * xs, "r-", lw=2,
                 label="fit: %.2f [%.2f, %.2f]" % (pooled["pair_slope"], pooled["pair_lo"],
                                                   pooled["pair_hi"]))
    ax1.set_xlim(0, xmax)
    ax1.set_xlabel(r"$\Delta \ln T_K$  (hot $-$ cold relative)")
    ax1.set_ylabel(r"$\Delta \ln$ compliance  (hot $-$ cold)")
    ax1.set_title("Sister pairs (n = %d; circle = same genus, triangle = same family)"
                  % len(pairs), fontsize=10)
    ax1.legend(fontsize=7, ncol=2, frameon=False)

    # --- right: forest plot ---
    rows = [(r["gene"] + " (%d)" % r["n_pairs"], r["pair_slope"], r["pair_lo"], r["pair_hi"], "C0")
            for _, r in summary.iterrows()]
    rows.append(("POOLED pairs (%d)" % pooled["n_pairs"], pooled["pair_slope"],
                 pooled["pair_lo"], pooled["pair_hi"], "r"))
    if np.isfinite(pooled.get("meta_ivw", np.nan)):
        rows.append(("inv-var mean of genes", pooled["meta_ivw"], pooled["meta_ivw_lo"],
                     pooled["meta_ivw_hi"], "darkred"))
    ys = np.arange(len(rows))[::-1]
    for y, (label, s, lo, hi, col) in zip(ys, rows):
        if np.isfinite(s):
            if np.isfinite(lo):
                ax2.plot([lo, hi], [y, y], color=col, lw=1.8)
            ax2.plot(s, y, "s" if col == "C0" else "D", color=col, ms=6)
    ax2.set_yticks(ys)
    ax2.set_yticklabels([r[0] for r in rows], fontsize=9)
    ax2.axvline(0, color="k", ls="--", lw=1)
    ax2.axvline(-1, color="k", ls="--", lw=1)
    ends = [v for r in rows for v in r[1:4] if np.isfinite(v)] + [-1.0, 0.0]
    # zoom to the data, but clip absurdly wide CIs from tiny samples at +-3
    ax2.set_xlim(max(min(ends) - 0.25, -3), min(max(ends) + 0.25, 3))
    ax2.set_xlabel("sister-pair slope of ln compliance vs ln $T_K$ (95% bootstrap CI)")
    ax2.set_title("0 = no adaptation,  -1 = corresponding states  (n pairs in brackets)",
                  fontsize=10)
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("genes", nargs="*", help="gene names (default: all pilot_*.csv)")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"))
    ap.add_argument("--fig-dir", default=os.path.join(HERE, "figures"))
    args = ap.parse_args()

    genes = args.genes or sorted(
        os.path.basename(f)[len("pilot_"):-len(".csv")]
        for f in glob.glob(os.path.join(args.data_dir, "pilot_*.csv")))
    genes = [g for g in genes if g != "summary"]      # pilot_summary.csv is not a gene
    missing = [g for g in genes
               if not os.path.exists(os.path.join(args.data_dir, "pilot_%s.csv" % g))]
    for g in missing:
        print("(skipping %s: no data/pilot_%s.csv yet)" % (g, g))
    genes = [g for g in genes if g not in missing]
    if not genes:
        sys.exit("No pilot_<gene>.csv files found in %s" % args.data_dir)

    tax = load_taxonomy(args.data_dir)
    all_species, all_pairs, summary_rows = [], [], []
    for gene in genes:
        df = load_gene(gene, args.data_dir, tax)
        pairs = make_pairs(df)
        row = dict(gene=gene, n_species=len(df))
        row.update(pair_stats(pairs))        # per gene: each pair is its own unit
        row.update(demean_stats(df))
        summary_rows.append(row)
        all_species.append(df)
        all_pairs.append(pairs)
        print_block(gene, row)

    summary = pd.DataFrame(summary_rows)
    pairs = pd.concat(all_pairs, ignore_index=True)
    species = pd.concat(all_species, ignore_index=True)

    # Pooled: stack the pairs of all genes.  The same genus shows up in many
    # genes (same two organisms, different protein), so those pairs are not
    # independent -> bootstrap whole genera (families for family-level pairs).
    pooled = dict(gene="POOLED", n_species=len(species))
    pooled.update(pair_stats(pairs, clusters=pairs["cluster"].values))
    pooled.update(demean_stats(species))
    pooled.update(meta_summary(summary))
    pooled["n_clusters"] = pairs["cluster"].nunique()
    print_block("POOLED over %d gene(s): %s" % (len(genes), ", ".join(genes)), pooled)
    print("  (pooled CIs use a cluster bootstrap over %d genus/family clusters;"
          " the pooled sign test treats pairs as independent, so its p is optimistic)"
          % pooled["n_clusters"])
    print("\n  across-gene summary of sister-pair slopes (%d gene(s) with a usable slope):"
          % pooled["meta_n_genes"])
    if pooled["meta_n_genes"] >= 1:
        print("    mean of per-gene slopes   : %+.3f   SD between genes: %s"
              % (pooled["meta_mean"],
                 "%.3f" % pooled["meta_sd"] if np.isfinite(pooled["meta_sd"]) else "n/a (1 gene)"))
        print("    inverse-variance mean     : " + ci_text(pooled["meta_ivw"], pooled["meta_ivw_lo"],
                                                            pooled["meta_ivw_hi"]))
        if "meta_re" in pooled:
            print("    random-effects (DL) mean  : " + ci_text(pooled["meta_re"], pooled["meta_re_lo"],
                                                                pooled["meta_re_hi"])
                  + "   tau = %.3f" % pooled["meta_tau"])
    else:
        print("    none")

    # ---- files ----
    summary_genes = merge_by_gene(summary, os.path.join(args.data_dir, "pairs_summary.csv"),
                                  drop=("POOLED",))
    summary_out = pd.concat([summary_genes, pd.DataFrame([pooled])], ignore_index=True)
    for tag in ["", "_adj"]:   # explicit yes/no columns for the two reference slopes
        lo, hi = summary_out["pair_lo" + tag], summary_out["pair_hi" + tag]
        ok = lo.notna() & hi.notna()
        summary_out["zero_in_ci" + tag] = np.where(ok, np.where((lo <= 0) & (hi >= 0), "yes", "no"), "")
        summary_out["minus1_in_ci" + tag] = np.where(ok, np.where((lo <= -1) & (hi >= -1), "yes", "no"), "")
    pairs.to_csv(os.path.join(args.data_dir, "pairs_all.csv"), index=False, float_format="%.6g")
    summary_out.to_csv(os.path.join(args.data_dir, "pairs_summary.csv"), index=False,
                       float_format="%.4g")
    fig_path = os.path.join(args.fig_dir, "pairs.png")
    make_figure(pairs, summary, pooled, fig_path)
    print("\nwrote %s, %s, %s" % (os.path.join(args.data_dir, "pairs_all.csv"),
                                  os.path.join(args.data_dir, "pairs_summary.csv"), fig_path))


if __name__ == "__main__":
    main()
