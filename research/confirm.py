"""Preregistered confirmatory analysis (see PREREGISTRATION.md).

Usage:
  ../.venv/bin/python confirm.py exploratory     # the 11 already-analysed families (code test)
  ../.venv/bin/python confirm.py confirmatory    # the 60 held-out families
Options: --draws N (default 5000), --workers N (default 6)

Reuses the fixed code: analyze.load, short.within_stat, pooled.pool,
signatures.structure_features / sequence_features / family_fit / slope_stat.
New here: the species-cluster bootstrap (preregistration section 4) and the
12 primary tests with Holm correction (section 5).

Outputs (SET = exploratory or confirmatory):
  data/confirm_SET_signatures.csv   one row per protein (cached; delete to rebuild)
  data/confirm_SET_families.csv     per-family estimates and standard errors
  data/confirm_SET_secondary.csv    pooled Hartung-Knapp table, every signature and level
  data/confirm_SET_primary.csv      the 12 primary tests
"""
import argparse
import os
import sys
import warnings
from multiprocessing import Pool

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import pilot as P  # noqa: E402
import pooled as PL  # noqa: E402
import short as S  # noqa: E402
import signatures as SG  # noqa: E402

DATA = os.path.join(HERE, "data")
EXPLORATORY = ["tpiA", "adk", "gmk", "cmk", "rnhA", "efp", "frr", "pth", "pgk", "ndk", "ppa"]
SEED_CLUSTER = 1
SIGS = [s for s in SG.SIGS if s != "apolar_sasa_frac"]   # SASA is secondary and slow; not built here
T2 = {"frac_charged": +1, "ek_qh": +1, "frac_ala": -1}
T3 = ["ivywrel", "cvp_bias", "frac_pro", "salt_bridges_per100"]
T4 = ["contacts_per_res", "rg_over_n13", "rel_contact_order"]
FLEX_NULL, FLEX_BOUND, SIG_BOUND = -1.0, 0.25, 0.05


# ------------------------------------------------------------------ feature table
def _features(args):
    gene, acc = args
    path = os.path.join(P.AF_DIR, f"{acc}.pdb")
    if not os.path.exists(path):
        return gene, acc, None, "missing"
    try:
        feats, why = SG.structure_features(path)
        if feats is None:
            return gene, acc, None, why
        feats.update(SG.sequence_features(feats.pop("seq")))
        return gene, acc, feats, None
    except Exception as exc:
        return gene, acc, None, "error:" + type(exc).__name__


def build_table(genes, path, workers):
    if os.path.exists(path):
        return pd.read_csv(path)
    meta, jobs = {}, []
    for g in genes:
        df, _ = A.load(g, DATA)
        for _, r in df.iterrows():
            meta[(g, r.acc)] = r
            jobs.append((g, r.acc))
    rows, fails = [], {}
    with Pool(workers) as pool:
        for gene, acc, feats, why in pool.imap_unordered(_features, jobs, chunksize=20):
            if feats is None:
                fails[why] = fails.get(why, 0) + 1
                continue
            r = meta[(gene, acc)]
            rows.append(dict(gene=gene, acc=acc, taxid=r.taxid, ogt=r.ogt, domain=r.domain,
                             phylum=r.phylum, family=r.family, n=feats.pop("n_kept"), **feats))
    out = pd.DataFrame(rows).sort_values(["gene", "acc"]).reset_index(drop=True)
    for col in ("taxid", "phylum", "family"):      # ID numbers must not pass through float formatting
        out[col] = out[col].astype("Int64")
    out.to_csv(path, index=False, float_format="%.10g")
    out = pd.read_csv(path)                        # always analyse exactly what is stored
    print(f"feature table: {len(out)} proteins of {len(jobs)}; not used: {fails}")
    return out


# ------------------------------------------------------------- per-family problems
class Fit:
    """One (family, quantity) fit: stat(idx) on a fixed set of rows, plus each row's species."""

    def __init__(self, stat, taxid, n_groups=np.nan):
        self.stat, self.taxid, self.n = stat, np.asarray(taxid), len(taxid)
        self.n_groups = n_groups
        self.est = stat(np.arange(self.n)) if self.n >= 4 else np.nan
        self.se = np.nan

    def own_bootstrap(self):
        """Standard error from the existing per-family bootstrap (seed 0, 2,000 draws)."""
        if not np.isfinite(self.est):
            return
        rng = np.random.default_rng(A.SEED)
        d = np.array([self.stat(rng.integers(0, self.n, self.n)) for _ in range(A.N_BOOT)])
        d = d[np.isfinite(d)]
        if len(d) >= 0.9 * A.N_BOOT:
            self.se = float(np.std(d, ddof=1))


def flex_fit(gene, drop_defaults=False):
    keep = PL.prep(gene)                      # Bacteria, length filter (short.py rules)
    if len(keep) < S.MIN_BACTERIA:
        return None
    if drop_defaults:
        keep = keep[~np.isclose(keep.ogt.values[:, None], S.SPECIAL_OGT).any(axis=1)]
    G = keep["phylum"].values
    counts = pd.Series(G).value_counts()
    ok = np.array([pd.notna(g) and counts.get(g, 0) >= S.MIN_GROUP for g in G])
    if ok.sum() < 4:
        return None
    k = keep[ok]
    stat = S.within_stat(np.log(k.T_K.values), np.log(k.compliance.values), np.log(k.n.values), G[ok])
    return Fit(stat, k.taxid.values, n_groups=len(set(G[ok])))


def sig_fit(fam, sig, level, ref_n, drop_defaults=False):
    """Same row selection as signatures.family_fit; fam is one family, already z-scored."""
    sub = fam[np.isfinite(fam["z_" + sig].values)]
    if level != "L1":
        sub = sub[sub.domain == "Bacteria"]
        sub = sub[(sub.n - ref_n).abs() / ref_n <= S.LEN_TOL]
    if drop_defaults:
        sub = sub[~np.isclose(sub.ogt.values[:, None], S.SPECIAL_OGT).any(axis=1)]
    codes, G = None, 0
    if level in ("L3", "L4"):
        col = "phylum" if level == "L3" else "family"
        sub = sub[sub[col].notna()]
        sub = sub[sub[col].map(sub[col].value_counts()) >= S.MIN_GROUP]
        uniq, codes = np.unique(sub[col].values, return_inverse=True)
        G = len(uniq)
    stat = SG.slope_stat(sub["z_" + sig].values.astype(float), (sub.ogt.values / 10.0).astype(float),
                         np.log(sub.n.values.astype(float)), codes, G)
    return Fit(stat, sub.taxid.values, n_groups=G if codes is not None else np.nan)


def pooled(fits):
    """DerSimonian-Laird pooling of a list of Fit; returns dict with weights aligned to fits."""
    est = np.array([f.est if f is not None else np.nan for f in fits])
    se = np.array([f.se if f is not None else np.nan for f in fits])
    ok = np.isfinite(est) & np.isfinite(se) & (se > 0)
    if ok.sum() < 2:
        return None
    p = PL.pool(est[ok], se[ok])
    w = np.zeros(len(fits))
    w[ok] = 1 / (se[ok] ** 2 + p["tau2"])
    p["w"], p["k"] = w, int(ok.sum())
    return p


def cluster_draws(fit_lists, weights, species, draws):
    """Species-cluster bootstrap. fit_lists: {name: [Fit or None per family]}.

    Returns {name: array of pooled values, one per draw}. Every quantity is
    recomputed from the same drawn species, so differences between quantities
    (the attenuation test) are taken within a draw.
    """
    code = {t: i for i, t in enumerate(species)}
    rows = {name: [None if f is None else np.array([code[t] for t in f.taxid]) for f in fl]
            for name, fl in fit_lists.items()}
    rng = np.random.default_rng(SEED_CLUSTER)
    out = {name: np.full(draws, np.nan) for name in fit_lists}
    for b in range(draws):
        cnt = np.bincount(rng.integers(0, len(species), len(species)), minlength=len(species))
        for name, fl in fit_lists.items():
            w, num, den = weights[name], 0.0, 0.0
            for j, f in enumerate(fl):
                if f is None or w[j] == 0:
                    continue
                idx = np.repeat(np.arange(f.n), cnt[rows[name][j]])
                if len(idx) < 4:
                    continue
                v = f.stat(idx)
                if np.isfinite(v):
                    num += w[j] * v
                    den += w[j]
            if den > 0:
                out[name][b] = num / den
    return out


def two_sided_p(d, null):
    d = d[np.isfinite(d)]
    p = 2 * min((d <= null).mean(), (d >= null).mean())
    # smallest two-sided value B draws can support is 2/(B+1). Until 2026-12-03 this floor was
    # 1/(B+1), which halved the P values of tests at the floor (see fix_p_floor.py).
    return float(min(1.0, max(p, 2 / (len(d) + 1))))


def tost_p(d, bound):
    d = d[np.isfinite(d)]
    return float(max(max((d >= bound).mean(), (d <= -bound).mean()), 1 / (len(d) + 1)))


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    adj = np.empty(len(p))
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (len(p) - rank) * p[i])
        adj[i] = min(1.0, run)
    return adj


def bh(p):
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    adj = np.full(len(p), np.nan)
    pv = p[ok]
    order = np.argsort(pv)[::-1]
    q, run = np.empty(len(pv)), 1.0
    for rank, i in enumerate(order):
        run = min(run, pv[i] * len(pv) / (len(pv) - rank))
        q[i] = run
    adj[ok] = q
    return adj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("set", choices=["exploratory", "confirmatory"])
    ap.add_argument("--draws", type=int, default=5000)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    genes = EXPLORATORY if a.set == "exploratory" else \
        open(os.path.join(DATA, "confirmatory_families.txt")).read().split()
    tag = os.path.join(DATA, f"confirm_{a.set}_")
    table = build_table(genes, tag + "signatures.csv", a.workers)

    # ---- per-family fits
    flex, flex_nd, skipped = [], [], []
    sig = {(s, lv): [] for s in SIGS for lv in SG.LEVELS}
    sig_nd = {(s, "L4"): [] for s in T3 + T4}
    used = []
    for g in genes:
        f = flex_fit(g)
        if f is None:
            skipped.append(g)
            continue
        used.append(g)
        f.own_bootstrap()
        flex.append(f)
        fnd = flex_fit(g, drop_defaults=True)
        if fnd is not None:
            fnd.own_bootstrap()
        flex_nd.append(fnd)
        pil, _ = A.load(g, DATA)
        ref_n = pil[pil.domain == "Bacteria"].n.median()
        fam = table[table.gene == g].reset_index(drop=True).copy()
        for s in SIGS:
            v = fam[s].values.astype(float)
            fin = np.isfinite(v)
            z = np.full(len(fam), np.nan)
            z[fin] = (v[fin] - v[fin].mean()) / v[fin].std(ddof=1)
            fam["z_" + s] = z
        for (s, lv) in sig:
            ft = sig_fit(fam, s, lv, ref_n)
            ft.own_bootstrap()
            sig[(s, lv)].append(ft)
        for (s, lv) in sig_nd:
            ft = sig_fit(fam, s, lv, ref_n, drop_defaults=True)
            ft.own_bootstrap()
            sig_nd[(s, lv)].append(ft)
        print(f"{g}: fitted", flush=True)
    print(f"families used {len(used)}; skipped by the fixed rules: {skipped}")

    fam_rows = []
    for j, g in enumerate(used):
        fam_rows.append(dict(gene=g, quantity="flex_slope", level="phylum", est=flex[j].est, se=flex[j].se,
                             n=flex[j].n, n_groups=flex[j].n_groups))
        for (s, lv), fl in sig.items():
            fam_rows.append(dict(gene=g, quantity=s, level=lv, est=fl[j].est, se=fl[j].se, n=fl[j].n,
                                 n_groups=fl[j].n_groups))
    pd.DataFrame(fam_rows).to_csv(tag + "families.csv", index=False, float_format="%.6g")

    # ---- secondary table: Hartung-Knapp pooling, all signatures and levels
    sec = []
    def add(name, level, fits, note=""):
        p = pooled(fits)
        if p is None:
            return
        t = (p["mu"] - 0) / p["se_hk"]
        from scipy import stats
        sec.append(dict(quantity=name, level=level, note=note, k=p["k"], est=p["mu"], lo_hk=p["lo_hk"],
                        hi_hk=p["hi_hk"], I2=p["I2"], p_hk_vs0=2 * stats.t.sf(abs(t), p["k"] - 1)))
    add("flex_slope", "phylum", flex)
    add("flex_slope", "phylum", flex_nd, "excluding 28/30/37 C")
    for (s, lv), fl in sig.items():
        add(s, lv, fl)
    for (s, lv), fl in sig_nd.items():
        add(s, lv, fl, "excluding 28/30/37 C")
    sec = pd.DataFrame(sec)
    primary_keys = set([(s, "L4") for s in T3 + T4] + [(s, lv) for s in T2 for lv in ("L1", "L4")])
    nonprim = (sec.quantity != "flex_slope") & (sec.note == "") & \
        ~sec.apply(lambda r: (r.quantity, r.level) in primary_keys, axis=1)
    sec["q_bh_nonprimary"] = np.nan
    sec.loc[nonprim, "q_bh_nonprimary"] = bh(sec.loc[nonprim, "p_hk_vs0"].values)
    sec.to_csv(tag + "secondary.csv", index=False, float_format="%.5g")

    # ---- primary: species-cluster bootstrap
    lists = {"flex": flex}
    for s in T2:
        lists[f"{s}|L1"] = sig[(s, "L1")]
        lists[f"{s}|L4"] = sig[(s, "L4")]
    for s in T3 + T4:
        lists[f"{s}|L4"] = sig[(s, "L4")]
    pools = {k: pooled(v) for k, v in lists.items()}
    weights = {k: pools[k]["w"] for k in lists}
    species = sorted({t for fl in lists.values() for f in fl if f is not None for t in f.taxid})
    print(f"cluster bootstrap: {len(species)} species, {a.draws} draws", flush=True)
    D = cluster_draws(lists, weights, species, a.draws)

    def ci(d, level=95):
        d = d[np.isfinite(d)]
        q = (100 - level) / 2
        return np.percentile(d, [q, 100 - q])

    rows = []
    mu, d = pools["flex"]["mu"], D["flex"]
    lo, hi = ci(d)
    rows.append(dict(test="T1a", quantity="flex_slope", claim="slope differs from -1", est=mu, lo=lo, hi=hi,
                     interval="95%", p=two_sided_p(d, FLEX_NULL), criterion=bool(lo > FLEX_NULL or hi < FLEX_NULL)))
    lo, hi = ci(d, 90)
    rows.append(dict(test="T1b", quantity="flex_slope", claim="slope within +/-0.25 of 0", est=mu, lo=lo, hi=hi,
                     interval="90%", p=tost_p(d, FLEX_BOUND), criterion=bool(lo > -FLEX_BOUND and hi < FLEX_BOUND)))
    for s, sgn in T2.items():
        est = sgn * (pools[f"{s}|L1"]["mu"] - pools[f"{s}|L4"]["mu"])
        d = sgn * (D[f"{s}|L1"] - D[f"{s}|L4"])
        lo, hi = ci(d)
        rows.append(dict(test="T2", quantity=s, claim="naive minus within-family effect > 0", est=est, lo=lo,
                         hi=hi, interval="95%", p=two_sided_p(d, 0.0), criterion=bool(lo > 0),
                         L1=pools[f"{s}|L1"]["mu"], L4=pools[f"{s}|L4"]["mu"]))
    for s in T3:
        d = D[f"{s}|L4"]
        lo, hi = ci(d)
        rows.append(dict(test="T3", quantity=s, claim="within-family slope > 0", est=pools[f"{s}|L4"]["mu"],
                         lo=lo, hi=hi, interval="95%", p=two_sided_p(d, 0.0), criterion=bool(lo > 0)))
    for s in T4:
        d = D[f"{s}|L4"]
        lo, hi = ci(d, 90)
        rows.append(dict(test="T4", quantity=s, claim="within-family slope within +/-0.05 of 0",
                         est=pools[f"{s}|L4"]["mu"], lo=lo, hi=hi, interval="90%", p=tost_p(d, SIG_BOUND),
                         criterion=bool(lo > -SIG_BOUND and hi < SIG_BOUND)))
    out = pd.DataFrame(rows)
    out["p_holm"] = holm(out.p.values)

    # Amendment 1: the conventional across-family interval must agree as well.
    from scipy import stats

    def hk(name, level):
        p = pools[name]
        t = stats.t.ppf(0.5 + level / 200, p["k"] - 1)
        return p["mu"] - t * p["se_hk"], p["mu"] + t * p["se_hk"]

    hk_iv = [hk("flex", 95), hk("flex", 90)]
    for s, sgn in T2.items():
        dif = np.array([sgn * (f1.est - f4.est) for f1, f4 in zip(sig[(s, "L1")], sig[(s, "L4")])])
        dif = dif[np.isfinite(dif)]
        half = stats.t.ppf(0.975, len(dif) - 1) * dif.std(ddof=1) / np.sqrt(len(dif))
        hk_iv.append((dif.mean() - half, dif.mean() + half))
    hk_iv += [hk(f"{s}|L4", 95) for s in T3] + [hk(f"{s}|L4", 90) for s in T4]
    out["fam_lo"], out["fam_hi"] = [v[0] for v in hk_iv], [v[1] for v in hk_iv]
    crit2 = []
    for (_, r) in out.iterrows():
        if r.test == "T1a":
            crit2.append(r.fam_lo > FLEX_NULL or r.fam_hi < FLEX_NULL)
        elif r.test == "T1b":
            crit2.append(r.fam_lo > -FLEX_BOUND and r.fam_hi < FLEX_BOUND)
        elif r.test in ("T2", "T3"):
            crit2.append(r.fam_lo > 0)
        else:
            crit2.append(r.fam_lo > -SIG_BOUND and r.fam_hi < SIG_BOUND)
    out["family_criterion"] = crit2
    out["confirmed"] = out.criterion & (out.p_holm <= 0.05) & out.family_criterion
    out["k_families"] = [pools["flex"]["k"]] * 2 + [pools[f"{s}|L4"]["k"] for s in list(T2) + T3 + T4]
    out.to_csv(tag + "primary.csv", index=False, float_format="%.5g")
    pd.set_option("display.width", 220)
    print(out[["test", "quantity", "est", "lo", "hi", "interval", "p", "p_holm", "criterion", "fam_lo", "fam_hi", "family_criterion", "confirmed",
               "k_families"]].to_string(index=False))


if __name__ == "__main__":
    main()
