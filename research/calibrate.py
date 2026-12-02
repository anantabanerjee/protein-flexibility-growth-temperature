"""Calibration: within one species, do structure-based flexibility measures predict measured Tm?

Usage (run from research/ with the project venv, -I):
  ../.venv/bin/python -I calibrate.py sample     # step 1: draw the sample, check identifiers
  ../.venv/bin/python -I calibrate.py fetch      # step 2: AlphaFold models, one download at a time
  ../.venv/bin/python -I calibrate.py features   # step 3: features -> data/calibrate.csv
  ../.venv/bin/python -I calibrate.py analyze    # step 4: stats, summary, figure, log line

Reuses (not edited):
  pilot.py        fetch_model (retry/backoff, cache in data/af), read_ca, gnm, MIN_PLDDT
  encom_pilot.py  filter_pdb (pLDDT-filtered copy in data/af_filt)  (via encom_all.run_one)
  encom_all.py    run_one (ENCoM median fluctuation, entropy per mode on filtered models)
  meltome.py      same Zenodo ProMelt CSVs, same Method = Meltome/TPP filter

Identifier: the ProteinID column of data/meltome/*_promelt_seq.csv is a UniProt accession
(checked: every eligible row matches the UniProt accession pattern).
"""
import os
import re
import sys
import time
import warnings

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import pilot as P  # noqa: E402

DATA = os.path.join(HERE, "data")
MELT = os.path.join(DATA, "meltome")
FILES = ["train_promelt_seq.csv", "val_promelt_seq.csv", "test_promelt_seq.csv"]
SPECIES = ["Oleispira antarctica", "Bacillus subtilis", "Escherichia coli",
           "Geobacillus stearothermophilus", "Picrophilus torridus",
           "Thermus thermophilus", "Saccharomyces cerevisiae"]
MARGIN_METHOD = "Meltome/TPP"
N_PER = 300
LEN_LO, LEN_HI = 80, 600
SEED = 0
SAMPLE_PATH = os.path.join(DATA, "calibrate_sample.csv")
FETCH_PATH = os.path.join(DATA, "calibrate_fetch.csv")
CALIB_PATH = os.path.join(DATA, "calibrate.csv")
SUMMARY_PATH = os.path.join(DATA, "calibrate_summary.csv")
FIG_PATH = os.path.join(HERE, "figures", "calibrate.png")
LOG_PATH = os.path.join(HERE, "RESEARCH_LOG.md")
N_BOOT = 1000
UNIPROT_RE = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
PACE_S = 0.3   # pilot.py sleeps 0.3 s after each download; we never go faster


# ----------------------------------------------------------------------------
# Step 1: sample
# ----------------------------------------------------------------------------
def load_meltome():
    frames = [pd.read_csv(os.path.join(MELT, f), usecols=["ProteinID", "Organism", "Tm", "Method", "Length"])
              for f in FILES]
    d = pd.concat(frames, ignore_index=True)
    return d[d.Method == MARGIN_METHOD].dropna(subset=["Tm"])


def step_sample():
    d = load_meltome()
    out = []
    for sp in SPECIES:
        g = d[(d.Organism == sp) & d.Length.between(LEN_LO, LEN_HI)]
        ok = g.ProteinID.map(lambda x: bool(UNIPROT_RE.match(str(x))))
        print(f"{sp}: eligible {len(g)}, UniProt-accession-like {int(ok.sum())}, "
              f"sampling {min(N_PER, len(g))}", flush=True)
        if not ok.all():
            raise SystemExit(f"{sp}: identifiers are not all UniProt accessions; stop after step 1")
        s = g.sample(n=min(N_PER, len(g)), random_state=SEED)
        out.append(s)
    s = pd.concat(out, ignore_index=True)
    s = s.rename(columns={"ProteinID": "acc", "Organism": "species"})[["acc", "species", "Tm", "Length"]]
    s.to_csv(SAMPLE_PATH, index=False)
    print(f"wrote {SAMPLE_PATH} ({len(s)} rows)")


# ----------------------------------------------------------------------------
# Step 2: structures (sequential)
# ----------------------------------------------------------------------------
RETRY_EXHAUSTED = []
_orig_get_retry = P.get_retry


def _tracked_get_retry(url, tries=6):
    r = _orig_get_retry(url, tries)
    if r is None:
        RETRY_EXHAUSTED.append(url)
    return r


P.get_retry = _tracked_get_retry   # fetch_model looks this name up at call time


def step_fetch():
    s = pd.read_csv(SAMPLE_PATH)
    rows = []
    t0 = time.perf_counter()
    for i, r in enumerate(s.itertuples(), 1):
        path = os.path.join(P.AF_DIR, f"{r.acc}.pdb")
        cached = os.path.exists(path)
        nf, ne = len(P.FAILED), len(RETRY_EXHAUSTED)
        got = P.fetch_model(r.acc)
        if not cached:
            time.sleep(PACE_S)
        if got:
            status = "cached" if cached else "downloaded"
        elif len(P.FAILED) > nf:
            status = "download_fail"          # download or API exception (pilot.py records these)
        elif len(RETRY_EXHAUSTED) > ne:
            status = "retry_exhausted"        # 429/5xx never cleared after retries
        else:
            status = "no_model"               # AlphaFold has no model for this accession
        rows.append(dict(acc=r.acc, species=r.species, status=status))
        if i % 25 == 0 or i == len(s):
            pd.DataFrame(rows).to_csv(FETCH_PATH, index=False)
            el = time.perf_counter() - t0
            counts = pd.Series([x["status"] for x in rows]).value_counts().to_dict()
            print(f"[{i}/{len(s)}] {el/60:.1f} min  {counts}", flush=True)
    pd.DataFrame(rows).to_csv(FETCH_PATH, index=False)
    f = pd.DataFrame(rows)
    print(pd.crosstab(f.species, f.status).to_string())


# ----------------------------------------------------------------------------
# Step 3: features per protein
# ----------------------------------------------------------------------------
CHARGED = ["ASP", "GLU", "LYS", "ARG"]


def resnames(path):
    """Three-letter residue name of each C-alpha, in the same order as pilot.read_ca."""
    return np.array([line[17:20].strip() for line in open(path)
                     if line.startswith("ATOM") and line[12:16].strip() == "CA"])


def features_one(acc):
    """Runs in a worker process. Same pLDDT filter and GNM as pilot.py; ENCoM via encom_all.run_one."""
    import encom_all as EA   # noqa: E402  (reused; imports nrgten)
    out = dict(acc=acc, skip="", error="")
    path = os.path.join(P.AF_DIR, f"{acc}.pdb")
    xyz, pl = P.read_ca(path)
    keep = pl >= P.MIN_PLDDT
    if keep.mean() < 0.8 or keep.sum() < 50:
        out["skip"] = "plddt_filter"
        return out
    msf, deg = P.gnm(xyz[keep])
    if msf is None:
        out["skip"] = "gnm_disconnected"
        return out
    enc = EA.run_one(acc)
    if enc["error"]:
        out.update(skip="encom_error", error=enc["error"])
        return out
    names = resnames(path)[keep]
    out.update(
        n=int(keep.sum()), mean_plddt=float(pl[keep].mean()),
        gnm_compliance=float(msf.mean()), contacts_per_res=float(deg.mean()),
        encom_median_fluct=enc["encom_median_fluct"], encom_mean_fluct=enc["encom_mean_fluct"],
        encom_entropy_per_mode=enc["encom_entropy_per_mode"],
        frac_charged=float(np.isin(names, CHARGED).mean()),
        frac_pro=float((names == "PRO").mean()), frac_gly=float((names == "GLY").mean()),
    )
    return out


def step_features():
    import multiprocessing as mp
    os.makedirs(P.AF_DIR, exist_ok=True)
    s = pd.read_csv(SAMPLE_PATH)
    f = pd.read_csv(FETCH_PATH)
    m = s.merge(f[["acc", "status"]], on="acc", how="left")
    todo = list(m.loc[m.status.isin(["cached", "downloaded"]), "acc"])
    print(f"sampled {len(m)}, with model {len(todo)}", flush=True)
    ctx = mp.get_context("fork")
    workers = min(8, os.cpu_count() or 1)
    with ctx.Pool(workers) as pool:
        recs = pool.map(features_one, todo, chunksize=4)
    feat = pd.DataFrame(recs)
    res = m.merge(feat, on="acc", how="left")
    res["skip"] = res["skip"].fillna("")
    res["error"] = res["error"].fillna("")
    res["analysed"] = res.status.isin(["cached", "downloaded"]) & (res.skip == "")
    res.to_csv(CALIB_PATH, index=False, float_format="%.6g")
    print(f"wrote {CALIB_PATH}")
    rows = []
    for sp, g in res.groupby("species", sort=False):
        rows.append(dict(species=sp, sampled=len(g),
                         models_found=int(g.status.isin(["cached", "downloaded"]).sum()),
                         no_model=int((g.status == "no_model").sum()),
                         download_fail=int((g.status == "download_fail").sum()),
                         retry_exhausted=int((g.status == "retry_exhausted").sum()),
                         skip_plddt=int((g.skip == "plddt_filter").sum()),
                         skip_gnm=int((g.skip == "gnm_disconnected").sum()),
                         skip_encom=int((g.skip == "encom_error").sum()),
                         analysed=int(g.analysed.sum())))
    print(pd.DataFrame(rows).to_string(index=False))
    if (res.error != "").any():
        print("ENCoM errors:")
        print(res.loc[res.error != "", ["acc", "error"]].to_string(index=False))


# ----------------------------------------------------------------------------
# Step 4: analysis
# ----------------------------------------------------------------------------
from scipy import stats  # noqa: E402

FLEX = [("gnm_compliance", "GNM compliance"),
        ("encom_median_fluct", "ENCoM median fluctuation"),
        ("encom_entropy_per_mode", "ENCoM entropy per mode")]
SPEARMAN_FEATS = ["n", "mean_plddt", "gnm_compliance", "encom_median_fluct", "encom_entropy_per_mode",
                  "contacts_per_res", "frac_charged", "frac_pro", "frac_gly"]
COMP = ["frac_charged", "frac_pro", "frac_gly"]
MODELS = {
    "M0": ["ln_n", "mean_plddt"],
    "M1": ["ln_n", "mean_plddt"] + COMP,
    "M2": ["ln_n", "mean_plddt"] + COMP + ["ln_gnm"],
    "M3": ["ln_n", "mean_plddt"] + COMP + ["ln_encom_med", "ln_encom_ent"],
}


def prep(res):
    a = res[res.analysed].copy()
    n0 = len(a)
    pos = ["gnm_compliance", "encom_median_fluct", "encom_entropy_per_mode"]
    a = a[(a[pos] > 0).all(axis=1)].copy()
    dropped_nonpos = n0 - len(a)
    a["ln_n"] = np.log(a.n)
    a["ln_gnm"] = np.log(a.gnm_compliance)
    a["ln_encom_med"] = np.log(a.encom_median_fluct)
    a["ln_encom_ent"] = np.log(a.encom_entropy_per_mode)
    return a.reset_index(drop=True), dropped_nonpos


def partial_spearman(y, x, controls, species_dummies=None):
    """Partial Spearman: rank y, x and the controls, regress each on the controls (+ species
    dummies if given), correlate the residuals. Returns (rho, p, df)."""
    ry, rx = stats.rankdata(y), stats.rankdata(x)
    Z = np.column_stack([np.ones(len(y))] + [stats.rankdata(c) for c in controls]
                        + ([species_dummies] if species_dummies is not None else []))
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    r = np.corrcoef(ex, ey)[0, 1]
    df = len(y) - Z.shape[1] - 1
    t = r * np.sqrt(df / max(1e-12, 1 - r * r))
    p = 2 * stats.t.sf(abs(t), df)
    return r, p, df


def adj_r2(y, X):
    """OLS with intercept already in X. Adjusted R2 with p = number of non-intercept columns (nominal)."""
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta
    sst = ((y - y.mean()) ** 2).sum()
    r2 = 1 - (resid @ resid) / sst
    n, p = len(y), X.shape[1] - 1
    return 1 - (1 - r2) * (n - 1) / (n - p - 1), r2


def design(a, cols, species_list):
    X = [np.ones(len(a))] + [a[c].values for c in cols]
    # species intercepts: dummies for all species except the first (intercept covers it)
    for sp in species_list[1:]:
        X.append((a.species == sp).values.astype(float))
    return np.column_stack(X)


def boot_gains(a, species_list, rng_seed=SEED):
    rng = np.random.default_rng(rng_seed)
    n = len(a)
    gains2, gains3 = [], []
    for _ in range(N_BOOT):
        idx = rng.integers(0, n, n)
        b = a.iloc[idx].reset_index(drop=True)
        sp_b = [s for s in species_list if (b.species == s).any()]
        y = b.Tm.values
        r1 = adj_r2(y, design(b, MODELS["M1"], sp_b))[0]
        r2 = adj_r2(y, design(b, MODELS["M2"], sp_b))[0]
        r3 = adj_r2(y, design(b, MODELS["M3"], sp_b))[0]
        gains2.append(r2 - r1)
        gains3.append(r3 - r1)
    return np.array(gains2), np.array(gains3)


def usable_species(res):
    """A species is usable only if at most 30% of its sample lacks an AlphaFold model."""
    out = []
    for sp in SPECIES:
        g = res[res.species == sp]
        miss = 1 - g.status.isin(["cached", "downloaded"]).mean()
        if miss <= 0.30:
            out.append(sp)
        else:
            print(f"UNUSABLE {sp}: {miss:.0%} of sample has no model")
    return out


def step_analyze():
    res = pd.read_csv(CALIB_PATH)
    a, dropped_nonpos = prep(res)
    species_list = [s for s in SPECIES if (a.species == s).any()]
    rows = []

    def add(section, scope, item, est, lo=np.nan, hi=np.nan, p=np.nan, n=np.nan, note=""):
        rows.append(dict(section=section, scope=scope, item=item, estimate=est, ci_lo=lo, ci_hi=hi,
                         p_value=p, n=n, note=note))

    print(f"analysed {len(a)} proteins; dropped for non-positive flexibility value: {dropped_nonpos}")
    usable = usable_species(res)
    # ---- counts
    for sp in SPECIES:
        g = res[res.species == sp]
        ok = sp in usable
        add("counts", sp, "sampled", len(g), n=len(g))
        add("counts", sp, "models_found", int(g.status.isin(["cached", "downloaded"]).sum()), n=len(g))
        add("counts", sp, "analysed", int((a.species == sp).sum()), n=int((a.species == sp).sum()),
            note="usable" if ok else "UNUSABLE: more than 30% of sample has no model")

    # ---- a) Spearman of Tm with each feature, per species and pooled (species-centred ranks)
    for sp in usable:
        g = a[a.species == sp]
        for f in SPEARMAN_FEATS:
            rho, p = stats.spearmanr(g.Tm, g[f])
            add("a_spearman", sp, f, rho, p=p, n=len(g))
    # pooled: rank within species, then partial out species intercept (equivalent to species-centred ranks)
    D = np.column_stack([(a.species == s).values.astype(float) for s in species_list[1:]])
    ry = a.groupby("species").Tm.rank().values
    for f in SPEARMAN_FEATS:
        rx = a.groupby("species")[f].rank().values
        Z = np.column_stack([np.ones(len(a)), D])
        ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
        ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
        rho = np.corrcoef(ex, ey)[0, 1]
        add("a_spearman", "POOLED", f, rho, n=len(a), note="within-species ranks, species intercept removed")

    # ---- b) partial Spearman, flexibility measures, controlling ln n and pLDDT
    for sp in usable:
        g = a[a.species == sp]
        for f, lab in FLEX:
            r, p, df = partial_spearman(g.Tm.values, g[f].values, [g.n.values, g.mean_plddt.values])
            add("b_partial", sp, f, r, p=p, n=len(g), note=f"controls ln n, pLDDT; df {df}")
    for f, lab in FLEX:
        r, p, df = partial_spearman(a.Tm.values, a[f].values, [a.n.values, a.mean_plddt.values],
                                    species_dummies=D)
        add("b_partial", "POOLED", f, r, p=p, n=len(a), note=f"controls ln n, pLDDT, species intercepts; df {df}")

    # ---- c) linear models, adjusted R2
    for sp in usable:
        g = a[a.species == sp].reset_index(drop=True)
        for mname, cols in MODELS.items():
            X = design(g, cols, [sp])
            ar2, r2 = adj_r2(g.Tm.values, X)
            add("c_models", sp, mname, ar2, n=len(g), note=f"R2 {r2:.4f}")
    adj = {}
    for mname, cols in MODELS.items():
        X = design(a, cols, species_list)
        ar2, r2 = adj_r2(a.Tm.values, X)
        adj[mname] = ar2
        add("c_models", "POOLED", mname, ar2, n=len(a), note=f"R2 {r2:.4f}, species intercepts")
    g2, g3 = boot_gains(a, species_list)
    for name, est, bs in [("M2 minus M1", adj["M2"] - adj["M1"], g2),
                          ("M3 minus M1", adj["M3"] - adj["M1"], g3)]:
        lo, hi = np.percentile(bs, [2.5, 97.5])
        add("c_gain", "POOLED", name, est, lo, hi, n=len(a), note=f"bootstrap {N_BOOT} resamples, seed {SEED}")

    summ = pd.DataFrame(rows)
    summ.to_csv(SUMMARY_PATH, index=False, float_format="%.4g")
    print(f"wrote {SUMMARY_PATH}")
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print(summ.round(3).to_string(index=False))

    # ---- figure: Tm vs ENCoM entropy per mode, one panel per species
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 4, figsize=(14, 7))
    for ax, sp in zip(axes.flat, usable):
        g = a[a.species == sp]
        ax.scatter(g.encom_entropy_per_mode, g.Tm, s=8, alpha=0.6)
        rho, p = stats.spearmanr(g.Tm, g.encom_entropy_per_mode)
        ax.set_title(f"{sp}\nrho {rho:+.2f} (n={len(g)})", fontsize=9)
        ax.set_xlabel("ENCoM entropy per mode", fontsize=8)
        ax.set_ylabel("Tm (C)", fontsize=8)
    for ax in list(axes.flat)[len(usable):]:
        ax.axis("off")
    fig.suptitle("Measured Tm vs ENCoM vibrational entropy per mode (Meltome/TPP, 300 sampled per species)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(FIG_PATH, dpi=150)
    plt.close(fig)
    print(f"wrote {FIG_PATH}")


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else ""
    if stage == "sample":
        step_sample()
    elif stage == "fetch":
        step_fetch()
    elif stage == "features":
        step_features()
    elif stage == "analyze":
        step_analyze()
    else:
        raise SystemExit("usage: calibrate.py {sample|fetch|features|analyze}")
