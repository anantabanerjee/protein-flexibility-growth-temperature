"""ENCoM across all 11 families, within-phylum slopes, sensitivity fits, pooling.

Usage:  ../.venv/bin/python encom_all.py

Reuses (not edited):
  encom_pilot.py  filter_pdb (pLDDT-filtered copy of each AlphaFold model in data/af_filt/)
  pooled.py       GENES, HINGE, pool() (DerSimonian-Laird + Hartung-Knapp)
  short.py        LEN_TOL, MIN_GROUP
  analyze.py      load(), ols(), demean_within(), N_BOOT, SEED
  pilot.py        read_ca(), MIN_PLDDT

Steps
1. Species list per family = data/pilot_<gene>.csv through analyze.load (Bacteria + Archaea).
   ENCoM is run on every species (one worker per species, multiprocessing).
   Saved per family to data/encom_<gene>.csv with: acc, domain, ogt, n, phylum, plddt_kept
   (mean C-alpha pLDDT of kept residues), gnm_compliance, encom_mean_fluct, encom_median_fluct,
   encom_entropy_per_mode, n_masses, error.
2. Analysis set per family: Bacteria only, length within LEN_TOL of the family median n
   (same reference as pooled.py prep), and every outcome plus pLDDT finite and positive.
   The same species are used for all four outcomes.
3. Fits (within-phylum fixed effects, groups with >= MIN_GROUP species, slope of ln(y) on
   ln(T_K) controlling ln(n); bootstrap with analyze.N_BOOT draws, seed analyze.SEED):
   A  main fit
   B  main fit + mean pLDDT covariate
   C  main fit after dropping species whose ENCoM mean fluctuation > 3 x family median
4. Pool per outcome x fit across all 11 families and across the 8 non-hinge families
   with pooled.pool (DL normal CI and HK CI, tau2, I2).
5. Outputs: data/encom_all_summary.csv, figures/encom_all_forest.png.
"""
import os
import sys
import time
import warnings
import multiprocessing as mp

warnings.filterwarnings("ignore")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

np.seterr(all="ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import short as S  # noqa: E402
import pilot as P  # noqa: E402
import pooled as Pl  # noqa: E402
import encom_pilot as E  # noqa: E402
from nrgten.encom import ENCoM  # noqa: E402

DATA = os.path.join(HERE, "data")
FILT_DIR = E.FILT_DIR
FIG = os.path.join(HERE, "figures", "encom_all_forest.png")
GENES = Pl.GENES
HINGE = Pl.HINGE
NON_HINGE = [g for g in GENES if g not in HINGE]
OUTCOMES = [("gnm_compliance", "ln GNM compliance"),
            ("encom_mean_fluct", "ln ENCoM mean fluctuation"),
            ("encom_median_fluct", "ln ENCoM median fluctuation"),
            ("encom_entropy_per_mode", "ln ENCoM entropy per mode")]
FITS = ["A", "B", "C"]
OUTLIER_MULT = 3.0


# ----------------------------------------------------------------------------
# Step 1: ENCoM per species
# ----------------------------------------------------------------------------
def run_one(acc):
    """Filter the model (encom_pilot.filter_pdb), then ENCoM. Runs in a worker process."""
    out = dict(acc=acc, plddt_kept=np.nan, encom_mean_fluct=np.nan, encom_median_fluct=np.nan,
               encom_entropy_per_mode=np.nan, n_masses=np.nan, error="")
    try:
        E.filter_pdb(acc)
        path = os.path.join(FILT_DIR, f"{acc}.pdb")
        _, pl = P.read_ca(path)
        out["plddt_kept"] = float(pl.mean())
        m = ENCoM(path)
        b = np.asarray(m.compute_bfactors(), dtype=float)
        n_modes = len(m.eigvals) - 6
        ent = float(m.compute_vib_entropy())
        if not (np.isfinite(b).all() and np.isfinite(ent) and n_modes > 0):
            raise ValueError("non-finite ENCoM output")
        out.update(encom_mean_fluct=float(b.mean()), encom_median_fluct=float(np.median(b)),
                   encom_entropy_per_mode=ent / n_modes, n_masses=len(b))
    except Exception as exc:
        out["error"] = f"{type(exc).__name__}: {exc}"[:200]
    return out


def run_gene(gene, pool):
    path = os.path.join(DATA, f"encom_{gene}.csv")
    df, _ = A.load(gene, DATA)
    df = df.reset_index(drop=True)
    t0 = time.perf_counter()
    recs = pool.map(run_one, list(df.acc), chunksize=4)
    dt = time.perf_counter() - t0
    enc = pd.DataFrame(recs)
    res = df[["acc", "domain", "ogt", "n", "phylum", "compliance"]].rename(
        columns={"compliance": "gnm_compliance"}).merge(enc, on="acc", how="left")
    res.to_csv(path, index=False, float_format="%.6g")
    n_fail = int((res.error != "").sum())
    print(f"{gene}: {len(res)} species, {n_fail} failed, {dt:.0f} s wall", flush=True)
    for _, f in res[res.error != ""].iterrows():
        print(f"  FAILED {gene} {f.acc}: {f.error}", flush=True)
    return res


# ----------------------------------------------------------------------------
# Step 2: analysis set
# ----------------------------------------------------------------------------
def analysis_set(gene, res):
    """Bacteria, length filter as in pooled.prep (reference = all Bacteria median n)."""
    bac_all = res[res.domain == "Bacteria"]
    ref = bac_all.n.median()
    bac = res[res.domain == "Bacteria"].copy()
    keep = bac[~((bac.n - ref).abs() / ref > S.LEN_TOL)].copy()
    cols = [c for c, _ in OUTCOMES] + ["plddt_kept"]
    keep = keep[np.isfinite(keep[cols]).all(axis=1)]
    keep = keep[(keep[[c for c, _ in OUTCOMES]] > 0).all(axis=1)]
    keep = keep.reset_index(drop=True)
    keep["T_K"] = keep.ogt + 273.15
    return keep, int(len(bac_all)), int(len(bac)), int(len(keep))


# ----------------------------------------------------------------------------
# Step 3: fits
# ----------------------------------------------------------------------------
def fam_fit(keep, ycol, covar=False):
    """Within-phylum fit of ln(y) on ln(T_K) controlling ln(n) (and pLDDT if covar).

    Same bootstrap convention as pooled.family_fit: default_rng(SEED), N_BOOT draws, percentile CI,
    SE = SD of the draws. Groups with fewer than S.MIN_GROUP species are dropped.
    """
    lT = np.log(keep.T_K.values)
    lY = np.log(keep[ycol].values)
    lN = np.log(keep.n.values)
    pl = keep.plddt_kept.values
    G = keep["phylum"].values
    counts = pd.Series(G).value_counts()
    ok = np.array([pd.notna(g) and counts.get(g, 0) >= S.MIN_GROUP for g in G])
    Gs = G[ok]
    n = int(ok.sum())
    lT, lY, lN, pl = lT[ok], lY[ok], lN[ok], pl[ok]

    def stat(i):
        g = Gs[i]
        t = A.demean_within(lT[i], g)
        y = A.demean_within(lY[i], g)
        nn = A.demean_within(lN[i], g)
        if covar:
            p = A.demean_within(pl[i], g)
            return A.ols(y, t, nn, p)[0]
        return A.ols(y, t, nn)[0]

    if n < 4:
        return dict(est=np.nan, se=np.nan, lo=np.nan, hi=np.nan, n_species=n, n_groups=0, draws=None)
    est = stat(np.arange(n))
    rng = np.random.default_rng(A.SEED)
    raw = np.array([stat(rng.integers(0, n, n)) for _ in range(A.N_BOOT)])
    draws = raw[np.isfinite(raw)]
    if len(draws) < 0.9 * A.N_BOOT:
        return dict(est=est, se=np.nan, lo=np.nan, hi=np.nan, n_species=n,
                    n_groups=len(set(Gs)), draws=None)
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return dict(est=est, se=np.std(draws, ddof=1), lo=lo, hi=hi, n_species=n,
                n_groups=len(set(Gs)), draws=draws)


def fits_for_family(keep):
    """Returns {(outcome, fit): result dict} and the number of outlier species dropped (fit C)."""
    med = keep.encom_mean_fluct.median()
    outl = keep.encom_mean_fluct > OUTLIER_MULT * med
    kept_C = keep[~outl].reset_index(drop=True)
    out = {}
    for ycol, _ in OUTCOMES:
        out[(ycol, "A")] = fam_fit(keep, ycol, covar=False)
        out[(ycol, "B")] = fam_fit(keep, ycol, covar=True)
        out[(ycol, "C")] = fam_fit(kept_C, ycol, covar=False)
    return out, int(outl.sum()), med


# ----------------------------------------------------------------------------
# Pooling
# ----------------------------------------------------------------------------
def pool_rows(fam_res, sets):
    """fam_res: {gene: {(outcome, fit): dict}}. Returns list of summary dicts for pooled rows."""
    rows = []
    for setname, members in sets.items():
        for ycol, ylab in OUTCOMES:
            for fit in FITS:
                ests = [fam_res[g][(ycol, fit)]["est"] for g in members]
                ses = [fam_res[g][(ycol, fit)]["se"] for g in members]
                p = Pl.pool(ests, ses)
                rows.append(dict(row_type="pooled", set=setname, outcome=ycol, fit=fit, gene="POOLED",
                                 k=p["k"], estimate=p["mu"], se_dl=p["se_dl"], ci_dl_lo=p["lo_dl"],
                                 ci_dl_hi=p["hi_dl"], se_hk=p["se_hk"], ci_hk_lo=p["lo_hk"],
                                 ci_hk_hi=p["hi_hk"], tau2=p["tau2"], I2=p["I2"],
                                 n_species=np.nan, n_groups=np.nan, n_dropped=np.nan,
                                 spearman_plddt_ogt=np.nan, median_ref=np.nan))
    return rows


def main():
    os.makedirs(FILT_DIR, exist_ok=True)
    os.makedirs(os.path.dirname(FIG), exist_ok=True)
    ctx = mp.get_context("fork")
    workers = min(8, os.cpu_count() or 1)
    print(f"workers {workers}")
    fam_res, fam_keep, fam_counts, rows = {}, {}, {}, []
    with ctx.Pool(workers) as pool:
        for gene in GENES:
            res = run_gene(gene, pool)
            keep, n_bac_all, n_bac, n_keep = analysis_set(gene, res)
            fam_keep[gene] = keep
            fits, n_drop, med = fits_for_family(keep)
            fam_res[gene] = fits
            rho, p_rho = stats.spearmanr(keep.plddt_kept, keep.ogt)
            fam_counts[gene] = dict(n_all=len(res), n_bac_all=n_bac_all, n_bac_len=n_bac,
                                    n_keep=n_keep, n_drop=n_drop, med=med, rho=rho, p_rho=p_rho,
                                    n_fail=int((res.error != "").sum()))
            print(f"{gene}: analysis N={n_keep} (Bacteria {n_bac_all} -> length {n_bac}), "
                  f"outliers dropped for C = {n_drop}, rho(pLDDT,ogt)={rho:.3f}", flush=True)
            for (ycol, fit), r in fits.items():
                rows.append(dict(row_type="family", set="", outcome=ycol, fit=fit, gene=gene,
                                 k=np.nan, estimate=r["est"], se_dl=r["se"], ci_dl_lo=r["lo"],
                                 ci_dl_hi=r["hi"], se_hk=np.nan, ci_hk_lo=np.nan, ci_hk_hi=np.nan,
                                 tau2=np.nan, I2=np.nan, n_species=r["n_species"],
                                 n_groups=r["n_groups"], n_dropped=n_drop if fit == "C" else np.nan,
                                 spearman_plddt_ogt=rho, median_ref=med))

    sets = {"all11": GENES, "non_hinge8": NON_HINGE}
    rows += pool_rows(fam_res, sets)
    summ = pd.DataFrame(rows)
    out_csv = os.path.join(DATA, "encom_all_summary.csv")
    summ.to_csv(out_csv, index=False, float_format="%.4g")
    print(f"summary: {out_csv}")

    # ---- printed table
    pooled = summ[summ.row_type == "pooled"]
    for setname in sets:
        print(f"\nPOOLED {setname}")
        for _, r in pooled[pooled.set == setname].iterrows():
            print(f"  {r.outcome:<26} {r.fit}  k={int(r.k)}  est {r.estimate:+.4f}  "
                  f"HK [{r.ci_hk_lo:+.4f}, {r.ci_hk_hi:+.4f}]  DL [{r.ci_dl_lo:+.4f}, {r.ci_dl_hi:+.4f}]  "
                  f"tau2 {r.tau2:.3g}  I2 {r.I2:.1f}%")
    print("\nFAMILY fit A: est [CI] for ENCoM median fluct and GNM")
    for g in GENES:
        a1 = fam_res[g][("encom_median_fluct", "A")]
        a2 = fam_res[g][("gnm_compliance", "A")]
        print(f"  {g:<6} median {a1['est']:+.3f} [{a1['lo']:+.3f}, {a1['hi']:+.3f}]  "
              f"GNM {a2['est']:+.3f} [{a2['lo']:+.3f}, {a2['hi']:+.3f}]")

    # ---- forest plot: fit A, GNM (left) and ENCoM median (right)
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.2), sharey=True)
    labels = GENES + ["POOLED all11", "POOLED non-hinge8"]
    n_rows = len(labels)
    for ax, ycol, title in [(axes[0], "gnm_compliance", "GNM compliance (fit A)"),
                            (axes[1], "encom_median_fluct", "ENCoM median fluctuation (fit A)")]:
        for j, g in enumerate(GENES):
            y = n_rows - 1 - j
            r = fam_res[g][(ycol, "A")]
            col = "#eb6834" if g in HINGE else "#2a78d6"
            ax.errorbar(r["est"], y, xerr=[[r["est"] - r["lo"]], [r["hi"] - r["est"]]], fmt="o",
                        color=col, ecolor=col, capsize=3, ms=6)
        for j, setname in enumerate(sets):
            pr = pooled[(pooled.set == setname) & (pooled.outcome == ycol) & (pooled.fit == "A")].iloc[0]
            y = n_rows - 1 - (len(GENES) + j)
            ax.errorbar(pr.estimate, y, xerr=[[pr.estimate - pr.ci_dl_lo], [pr.ci_dl_hi - pr.estimate]],
                        fmt="D", color="black", ecolor="black", capsize=4, ms=7)
            ax.errorbar(pr.estimate, y - 0.22, xerr=[[pr.estimate - pr.ci_hk_lo], [pr.ci_hk_hi - pr.estimate]],
                        fmt="s", color="grey", ecolor="grey", capsize=4, ms=5)
        ax.axvline(0, color="grey", ls="--", lw=1.2)
        ax.axvline(-1, color="#1a9850", ls="--", lw=1.2)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("within-phylum slope of ln(y) on ln(T_K), controlling ln(n)", fontsize=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_yticks(range(n_rows))
    axes[0].set_yticklabels(list(reversed(labels)))
    axes[0].set_ylim(-1, n_rows - 0.2)
    fig.suptitle("Fit A per family (orange = hinge; diamonds DL CI, squares HK CI)", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG, dpi=150)
    plt.close(fig)
    print(f"figure: {FIG}")


if __name__ == "__main__":
    main()
