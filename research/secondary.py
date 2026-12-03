"""Two secondary analyses owed by PREREGISTRATION.md section 7 (secondary, not confirmatory).

Usage (run from a file, never pasted into a shell: it starts worker processes):
  ../.venv/bin/python secondary.py lopo   # leave one phylum out, confirmatory families
  ../.venv/bin/python secondary.py sasa   # apolar-surface signature, both sets

lopo: every phylum present in at least 40 confirmatory families is removed in turn; all
  per-family fits behind the 12 primary tests are refitted and pooled (DerSimonian-Laird
  mean, Hartung-Knapp interval). z-scores keep the full-family scale so slopes stay
  comparable. Output: data/secondary_lopo.csv
sasa: apolar fraction of solvent-accessible surface (signatures.apolar_sasa_fraction) for
  every protein in the two feature tables, then the four ancestry levels.
  Outputs: data/secondary_sasa_proteins.csv, data/secondary_sasa.csv
sasa_tree: the same signature under the tree model of tree.py (Pagel's lambda; version A
  without and B with genome GC). Added after the sasa result was seen, so it is post hoc.
  Outputs: data/secondary_sasa_tree_families.csv, data/secondary_sasa_tree.csv
"""
import os
import sys
import warnings
from multiprocessing import Pool

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import confirm as CF  # noqa: E402
import pilot as P  # noqa: E402
import pooled as PL  # noqa: E402
import short as S  # noqa: E402
import signatures as SG  # noqa: E402

DATA = os.path.join(HERE, "data")
MIN_FAMILIES = 40
WORKERS = 8
CONF = open(os.path.join(DATA, "confirmatory_families.txt")).read().split()


def zscore(fam, sigs):
    for s in sigs:
        v = fam[s].values.astype(float)
        fin = np.isfinite(v)
        z = np.full(len(fam), np.nan)
        z[fin] = (v[fin] - v[fin].mean()) / v[fin].std(ddof=1)
        fam["z_" + s] = z
    return fam


def flex_fit_without(gene, drop):
    """confirm.flex_fit with one phylum removed after the length filter."""
    keep = PL.prep(gene)
    if len(keep) < S.MIN_BACTERIA:
        return None
    if drop is not None:
        keep = keep[keep.phylum != drop]
    G = keep["phylum"].values
    counts = pd.Series(G).value_counts()
    ok = np.array([pd.notna(g) and counts.get(g, 0) >= S.MIN_GROUP for g in G])
    if ok.sum() < 4 or len(set(G[ok])) < 1:
        return None
    k = keep[ok]
    stat = S.within_stat(np.log(k.T_K.values), np.log(k.compliance.values), np.log(k.n.values), G[ok])
    return CF.Fit(stat, k.taxid.values, n_groups=len(set(G[ok])))


def hk_row(fits, level=95):
    p = CF.pooled(fits)
    if p is None:
        return dict(k=0, est=np.nan, lo=np.nan, hi=np.nan)
    t = stats.t.ppf(0.5 + level / 200, p["k"] - 1)
    return dict(k=p["k"], est=p["mu"], lo=p["mu"] - t * p["se_hk"], hi=p["mu"] + t * p["se_hk"])


def lopo_one(drop):
    table = pd.read_csv(os.path.join(DATA, "confirm_confirmatory_signatures.csv"))
    keys = [(s, lv) for s in CF.T2 for lv in ("L1", "L4")] + [(s, "L4") for s in CF.T3 + CF.T4]
    sigs = sorted({s for s, _ in keys})
    flex, sig = [], {k: [] for k in keys}
    n_removed = 0
    for g in CONF:
        if CF.flex_fit(g) is None:              # same family set as the primary run
            continue
        f = flex_fit_without(g, drop)
        if f is not None:
            f.own_bootstrap()
        flex.append(f)
        pil, _ = A.load(g, DATA)
        ref_n = pil[pil.domain == "Bacteria"].n.median()
        fam = zscore(table[table.gene == g].reset_index(drop=True).copy(), sigs)
        if drop is not None:
            n_removed += int((fam.phylum == drop).sum())
            fam = fam[fam.phylum != drop].reset_index(drop=True)
        for (s, lv) in keys:
            ft = CF.sig_fit(fam, s, lv, ref_n)
            ft.own_bootstrap()
            sig[(s, lv)].append(ft)
    rows = []
    def add(test, q, r, ok):
        rows.append(dict(dropped=("none" if drop is None else int(drop)), proteins_removed=n_removed,
                         test=test, quantity=q, **r, criterion=bool(ok)))
    r = hk_row(flex, 95)
    add("T1a", "flex_slope", r, r["lo"] > CF.FLEX_NULL or r["hi"] < CF.FLEX_NULL)
    r = hk_row(flex, 90)
    add("T1b", "flex_slope", r, r["lo"] > -CF.FLEX_BOUND and r["hi"] < CF.FLEX_BOUND)
    for s, sgn in CF.T2.items():
        dif = np.array([sgn * (a.est - b.est) for a, b in zip(sig[(s, "L1")], sig[(s, "L4")])])
        dif = dif[np.isfinite(dif)]
        half = stats.t.ppf(0.975, len(dif) - 1) * dif.std(ddof=1) / np.sqrt(len(dif))
        add("T2", s, dict(k=len(dif), est=dif.mean(), lo=dif.mean() - half, hi=dif.mean() + half),
            dif.mean() - half > 0)
    for s in CF.T3:
        r = hk_row(sig[(s, "L4")], 95)
        add("T3", s, r, r["lo"] > 0)
    for s in CF.T4:
        r = hk_row(sig[(s, "L4")], 90)
        add("T4", s, r, r["lo"] > -CF.SIG_BOUND and r["hi"] < CF.SIG_BOUND)
    return rows


def lopo():
    table = pd.read_csv(os.path.join(DATA, "confirm_confirmatory_signatures.csv"))
    bac = table[table.domain == "Bacteria"]
    fams = bac.groupby("phylum").gene.nunique()
    phyla = [None] + [int(p) for p in fams[fams >= MIN_FAMILIES].index]
    print("phyla left out in turn:", phyla[1:], flush=True)
    with Pool(min(WORKERS, len(phyla))) as pool:
        out = [r for rows in pool.imap(lopo_one, phyla) for r in rows]
    out = pd.DataFrame(out)
    out.to_csv(os.path.join(DATA, "secondary_lopo.csv"), index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(out.pivot(index="dropped", columns=["test", "quantity"], values="est").round(3).to_string())
    print("\ncriterion failed in:")
    print(out[~out.criterion].to_string(index=False))


# ------------------------------------------------------------------ apolar surface
def _sasa(acc):
    try:
        return acc, SG.apolar_sasa_fraction(os.path.join(P.AF_DIR, f"{acc}.pdb"))
    except Exception:
        return acc, np.nan


def sasa():
    cache = os.path.join(DATA, "secondary_sasa_proteins.csv")
    tabs = {k: pd.read_csv(os.path.join(DATA, f"confirm_{k}_signatures.csv")) for k in ("exploratory", "confirmatory")}
    if os.path.exists(cache):
        val = pd.read_csv(cache).set_index("acc").apolar_sasa_frac
    else:
        accs = sorted(set(tabs["exploratory"].acc) | set(tabs["confirmatory"].acc))
        with Pool(WORKERS) as pool:
            res = pool.map(_sasa, accs, chunksize=25)
        val = pd.Series(dict(res), name="apolar_sasa_frac")
        val.rename_axis("acc").reset_index().to_csv(cache, index=False, float_format="%.8g")
        print(f"surface computed for {val.notna().sum()} of {len(val)} proteins", flush=True)
    rows = []
    s = "apolar_sasa_frac"
    for setname, table in tabs.items():
        table = table.assign(**{s: table.acc.map(val)})
        fits = {lv: [] for lv in SG.LEVELS}
        genes = CF.EXPLORATORY if setname == "exploratory" else CONF
        for g in genes:
            if CF.flex_fit(g) is None:
                continue
            pil, _ = A.load(g, DATA)
            ref_n = pil[pil.domain == "Bacteria"].n.median()
            fam = zscore(table[table.gene == g].reset_index(drop=True).copy(), [s])
            for lv in SG.LEVELS:
                ft = CF.sig_fit(fam, s, lv, ref_n)
                ft.own_bootstrap()
                fits[lv].append(ft)
                rows.append(dict(set=setname, gene=g, level=lv, est=ft.est, se=ft.se, n=ft.n))
        for lv in SG.LEVELS:
            p = CF.pooled(fits[lv])
            t = p["mu"] / p["se_hk"]
            rows.append(dict(set=setname, gene="POOLED", level=lv, est=p["mu"], se=p["se_hk"], n=p["k"],
                             lo95=p["lo_hk"], hi95=p["hi_hk"], I2=p["I2"],
                             p_hk_vs0=2 * stats.t.sf(abs(t), p["k"] - 1)))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "secondary_sasa.csv"), index=False, float_format="%.5g")
    print(out[out.gene == "POOLED"].round(4).to_string(index=False))


def sasa_tree():
    import tree as T
    s = "apolar_sasa_frac"
    val = pd.read_csv(os.path.join(DATA, "secondary_sasa_proteins.csv")).set_index("acc")[s]
    smap = pd.read_csv(os.path.join(DATA, "gtdb_species_map.csv"))
    need = set()
    for k in T.SETS:
        t = pd.read_csv(os.path.join(DATA, f"confirm_{k}_signatures.csv"))
        need |= set(smap[smap.taxid.isin(t[t.domain == "Bacteria"].taxid)].tip)
    labels, C = T.shared_path_matrix(need)
    pos = {lab: i for i, lab in enumerate(labels)}
    rows = []
    for setname, genes in T.SETS.items():
        table = pd.read_csv(os.path.join(DATA, f"confirm_{setname}_signatures.csv"))
        table = table.assign(**{s: table.acc.map(val)})
        for g in genes:
            if not os.path.exists(os.path.join(DATA, f"pilot_{g}.csv")):
                continue
            pil, _ = A.load(g, DATA)
            ref_n = pil[pil.domain == "Bacteria"].n.median()
            fam = zscore(table[table.gene == g].reset_index(drop=True).copy(), [s])
            fam = fam[(fam.domain == "Bacteria") & ((fam.n - ref_n).abs() / ref_n <= S.LEN_TOL)]
            fam = fam.assign(x=fam.ogt / 10.0, lnN=np.log(fam.n))
            fam = fam.merge(smap[["taxid", "tip", "gc"]], on="taxid", how="inner")
            df = fam.groupby("tip")[["z_" + s, "x", "lnN", "gc"]].mean().reset_index()
            df = df[df.tip.isin(pos) & np.isfinite(df["z_" + s]) & np.isfinite(df.gc)].reset_index(drop=True)
            if len(df) < T.MIN_TIPS:
                continue
            ii = [pos[t] for t in df.tip]
            Cq = T.to_correlation(C[np.ix_(ii, ii)])
            base = [np.ones(len(df)), df.x.values, df.lnN.values]
            for version, X in (("A", np.column_stack(base)), ("B", np.column_stack(base + [df.gc.values]))):
                est, se, lam = T.pgls(df["z_" + s].values, X, Cq)
                o_est, o_se, _ = T.pgls(df["z_" + s].values, X, Cq, lambdas=[0.0])
                rows.append(dict(set=setname, gene=g, version=version, n_tips=len(df), est=est, se=se,
                                 lam=lam, ols_est=o_est, ols_se=o_se))
    fam = pd.DataFrame(rows)
    fam.to_csv(os.path.join(DATA, "secondary_sasa_tree_families.csv"), index=False, float_format="%.6g")
    out = []
    for setname in ("exploratory", "confirmatory", "all"):
        sub = fam if setname == "all" else fam[fam.set == setname]
        for v, d in sub.groupby("version"):
            d = d[np.isfinite(d.est) & np.isfinite(d.se) & (d.se > 0)]
            p, po = PL.pool(d.est.values, d.se.values), PL.pool(d.ols_est.values, d.ols_se.values)
            out.append(dict(set=setname, version=v, k=p["k"], est=p["mu"], lo95=p["lo_hk"], hi95=p["hi_hk"],
                            I2=p["I2"], median_lambda=d.lam.median(), no_tree_est=po["mu"],
                            no_tree_lo95=po["lo_hk"], no_tree_hi95=po["hi_hk"]))
    out = pd.DataFrame(out)
    out.to_csv(os.path.join(DATA, "secondary_sasa_tree.csv"), index=False, float_format="%.5g")
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    {"lopo": lopo, "sasa": sasa, "sasa_tree": sasa_tree}[sys.argv[1]]()
