"""Short version of the corresponding-states test, one row per gene.

Usage:  ../.venv/bin/python short.py tpiA adk rnhA gmk [more genes]

Reuses ols, demean_within, bootstrap, loglog_fit and load from analyze.py
(imported, not copied). Fits ln(compliance) = a + slope * ln(T_K) on Bacteria
only, after dropping species whose protein length is more than 15% away from
their family's median length.
Outputs: data/short_summary.csv and figures/short_forest.png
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

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402  (reuse helpers, analyze.py is not edited)

DATA_DIR = os.path.join(HERE, "data")
MIN_BACTERIA = 30       # skip a gene with fewer Bacteria than this

def merge_by_gene(new, path):
    """Rows for the genes in `new` replace their old rows in place; other genes' rows are kept;
    genes not in the file yet are appended. Row order of the existing file is preserved."""
    if not os.path.exists(path):
        return new
    old = pd.read_csv(path)
    order = list(old.gene) + [g for g in new.gene if g not in set(old.gene)]
    combined = pd.concat([old, new], ignore_index=True).drop_duplicates("gene", keep="last")
    return combined.set_index("gene").loc[order].reset_index()

MIN_GROUP = 3           # phylum / family needs this many species for a fixed effect
LEN_TOL = 0.15          # drop if |n - family median n| / family median n > this
SPECIAL_OGT = [28, 30, 37]   # common default lab temperatures
COLD, HOT = 20, 50


def within_stat(lT, lC, lN, G):
    """Slope of ln(compliance) on ln(T_K) controlling ln(n), with group fixed effects.

    Demeaning inside each group is done on the bootstrap sample itself, so the
    group means are recomputed for every resample.
    """
    def stat(i):
        g = G[i]
        t = A.demean_within(lT[i], g)
        c = A.demean_within(lC[i], g)
        nn = A.demean_within(lN[i], g)
        return A.ols(c, t, nn)[0]
    return stat


def fe_fit(keep, col, lT, lC, lN):
    """Within-group fit controlling ln(n); groups with fewer than MIN_GROUP species are dropped."""
    G = keep[col].values
    counts = pd.Series(G).value_counts()
    ok = np.array([pd.notna(g) and counts.get(g, 0) >= MIN_GROUP for g in G])
    if ok.sum() < 4:
        return dict(slope=np.nan, lo=np.nan, hi=np.nan, n_species=int(ok.sum()), n_groups=0)
    Gs = G[ok]
    est, lo, hi = A.bootstrap(within_stat(lT[ok], lC[ok], lN[ok], Gs), int(ok.sum()))
    return dict(slope=est, lo=lo, hi=hi, n_species=int(ok.sum()), n_groups=len(set(Gs)))


def plain_ln_n_fit(lT, lC, lN):
    n = len(lT)
    est, lo, hi = A.bootstrap(lambda i: A.ols(lC[i], lT[i], lN[i])[0], n)
    return dict(slope=est, lo=lo, hi=hi)


def analyse(gene):
    """Return (row dict, status message). row is None when the gene is skipped."""
    path = os.path.join(DATA_DIR, f"pilot_{gene}.csv")
    if not os.path.exists(path):
        return None, f"{gene}: SKIPPED, {path} is missing"
    if os.path.getsize(path) == 0:
        return None, f"{gene}: SKIPPED, {path} is empty"
    try:
        df, _ = A.load(gene, DATA_DIR)
    except Exception as exc:  # file mid-rewrite or unreadable
        return None, f"{gene}: SKIPPED, could not read {path} ({type(exc).__name__}: {exc})"
    if len(df) == 0:
        return None, f"{gene}: SKIPPED, no usable rows in {path}"

    bac = df[df.domain == "Bacteria"].copy().reset_index(drop=True)
    if len(bac) < MIN_BACTERIA:
        return None, f"{gene}: SKIPPED, only {len(bac)} Bacteria (need {MIN_BACTERIA})"

    # Length filter: reference = median n of this protein family (all bacteria for this gene)
    n_no_family = 0
    ref = bac.n.median()
    rel = (bac.n - ref).abs() / ref
    drop = rel > LEN_TOL
    keep = bac[~drop].reset_index(drop=True)
    n_dropped = int(drop.sum())
    if len(keep) < MIN_BACTERIA:
        return None, f"{gene}: SKIPPED, only {len(keep)} Bacteria left after length filter"

    lT = np.log(keep.T_K.values)
    lC = np.log(keep.compliance.values)
    lN = np.log(keep.n.values)

    a = A.loglog_fit(keep.T_K, keep.compliance)
    b = plain_ln_n_fit(lT, lC, lN)
    c = fe_fit(keep, "phylum", lT, lC, lN)
    d = fe_fit(keep, "family", lT, lC, lN)
    mask_e = ~np.isclose(keep.ogt.values[:, None], SPECIAL_OGT).any(axis=1)
    e = plain_ln_n_fit(lT[mask_e], lC[mask_e], lN[mask_e])

    n = len(keep)
    row = dict(
        gene=gene, status="ok", n_bacteria_raw=len(bac), n_dropped_length=n_dropped,
        n_no_family_ref_used=n_no_family, N=n,
        ogt_min=keep.ogt.min(), ogt_max=keep.ogt.max(),
        n_ogt_le20=int((keep.ogt <= COLD).sum()), n_ogt_ge50=int((keep.ogt >= HOT).sum()),
        sd_ln_compliance=float(np.std(lC, ddof=1)),
        a_slope=a["slope"], a_lo=a["lo"], a_hi=a["hi"],
        b_slope=b["slope"], b_lo=b["lo"], b_hi=b["hi"],
        c_slope=c["slope"], c_lo=c["lo"], c_hi=c["hi"],
        c_n_species=c["n_species"], c_n_groups=c["n_groups"],
        d_slope=d["slope"], d_lo=d["lo"], d_hi=d["hi"],
        d_n_species=d["n_species"], d_n_groups=d["n_groups"],
        e_slope=e["slope"], e_lo=e["lo"], e_hi=e["hi"], e_N=int(mask_e.sum()),
        power_min_detectable=(b["hi"] - b["lo"]) / 2,
    )
    msg = (f"{gene}: ok. Bacteria {len(bac)} raw, {n_dropped} dropped by length filter "
           f"({n_no_family} used gene-wide median ref), N={n}")
    return row, msg


def make_figure(rows, path):
    ok = [r for r in rows if r["status"] == "ok"]
    if not ok:
        print("figure: no genes analysed, figure not written")
        return
    fig, ax = plt.subplots(figsize=(8.5, 1.2 + 0.9 * len(ok)))
    for i, r in enumerate(ok):
        y = len(ok) - 1 - i
        for dy, key, colour, marker, lab in [
            (0.14, "b", "#2a78d6", "o", "controlling for length"),
            (-0.14, "c", "#eb6834", "s", "within phylum, controlling for length"),
        ]:
            est, lo, hi = r[f"{key}_slope"], r[f"{key}_lo"], r[f"{key}_hi"]
            if np.isfinite(est):
                ax.errorbar(est, y + dy, xerr=[[est - lo], [hi - est]], fmt=marker,
                            color=colour, ecolor=colour, capsize=3, ms=6,
                            label=lab if i == 0 else None)
    labels = [f"{r['gene']}  (N={r['N']})" for r in reversed(ok)]
    ax.set_yticks(range(len(ok)))
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.6, len(ok) - 0.4)
    ax.axvline(0, color="grey", ls="--", lw=1.2)
    ax.axvline(-1, color="#1a9850", ls="--", lw=1.2)
    top = len(ok) - 0.45
    ax.text(0, top, "0: no adaptation", color="grey", ha="center", va="bottom", fontsize=9)
    ax.text(-1, top, "-1: corresponding states", color="#1a9850", ha="center", va="bottom",
            fontsize=9)
    ax.set_xlabel("Slope of ln(compliance) against ln(growth temperature in K), 95% CI")
    ax.set_title("Does protein flexibility track growth temperature? (Bacteria only)", pad=22)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"figure: {path}")


def main(genes):
    if not genes:
        sys.exit(__doc__)
    rows, msgs = [], []
    for gene in genes:
        row, msg = analyse(gene)
        msgs.append(msg)
        if row is None:
            row = dict(gene=gene, status=msg)
        rows.append(row)
    for m in msgs:
        print(m)

    summary = pd.DataFrame(rows)
    out_csv = os.path.join(DATA_DIR, "short_summary.csv")
    merge_by_gene(summary, out_csv).to_csv(out_csv, index=False, float_format="%.4g")
    print(f"summary: {out_csv}")
    make_figure(rows, os.path.join(HERE, "figures", "short_forest.png"))

    ok = summary[summary.status == "ok"]
    if len(ok):
        print()
        print(f"{'gene':<8}{'N':>5}  {'a plain':>22}  {'b +ln(n)':>22}  {'c phylum':>22}  "
              f"{'d family':>22}  {'e robust':>22}  {'min|slope|':>10}")
        for _, r in ok.iterrows():
            def cell(k):
                return f"{r[k + '_slope']:+.2f} [{r[k + '_lo']:+.2f},{r[k + '_hi']:+.2f}]"
            print(f"{r.gene:<8}{int(r.N):>5}  {cell('a'):>22}  {cell('b'):>22}  {cell('c'):>22}  "
                  f"{cell('d'):>22}  {cell('e'):>22}  {r.power_min_detectable:>10.2f}")
        print()
        for _, r in ok.iterrows():
            print(f"{r.gene}: ogt {r.ogt_min:.1f} to {r.ogt_max:.1f} C; "
                  f"ogt<=20: {int(r.n_ogt_le20)}, ogt>=50: {int(r.n_ogt_ge50)}; "
                  f"SD ln(compliance) {r.sd_ln_compliance:.3f}; "
                  f"within-phylum used {int(r.c_n_species)} species in {int(r.c_n_groups)} phyla; "
                  f"within-family used {int(r.d_n_species)} species in {int(r.d_n_groups)} families; "
                  f"robust fit N={int(r.e_N)}")


if __name__ == "__main__":
    main(sys.argv[1:])
