"""Feasibility pilot: amino-acid-aware ENCoM vs shape-only GNM on tpiA and cmk.

Usage:  ../.venv/bin/python encom_pilot.py

Steps
1. For each species in data/pilot_<gene>.csv, write a pLDDT-filtered copy of its AlphaFold
   model to data/af_filt/<acc>.pdb (only residues with C-alpha pLDDT >= pilot.MIN_PLDDT,
   all atoms of those residues), so the residue set matches the GNM analysis.
2. Run ENCoM (NRGTEN package, class nrgten.encom.ENCoM, default parameters) on each filtered
   model. Record the mean predicted per-residue fluctuation (ENCoM B-factors, averaged over
   masses; one mass per residue here) and the vibrational entropy divided by the number of
   non-trivial modes (eigenvalues 7..3N, i.e. len(eigvals) - 6).
3. Save data/encom_<gene>.csv. The first 5 proteins are timed; if the projected run time of a
   family exceeds 40 minutes, a fixed-seed subset of 120 species is used instead, containing
   ALL species with ogt <= 20 or ogt >= 50.
4. On the same Bacteria species set (length filter as in short.py, all three measures finite),
   fit within-phylum slopes of ln(measure) on ln(T_K) controlling ln(n), with 2000-draw bootstrap
   CIs (seed 0, via analyze.py / short.py helpers, not copied). Write
   data/encom_pilot_summary.csv and figures/encom_pilot.png.

Nothing is downloaded: AlphaFold models must already be in data/af/.
"""
import os
import sys
import time
import warnings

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
import analyze as A  # noqa: E402  (reused helpers, not edited)
import short as S  # noqa: E402  (reuses fe_fit, LEN_TOL, MIN_BACTERIA)
import pilot as P  # noqa: E402  (reuses read_ca and MIN_PLDDT)
from nrgten.encom import ENCoM  # noqa: E402

GENES = ["tpiA", "cmk"]
DATA = os.path.join(HERE, "data")
AF_DIR = os.path.join(HERE, "data", "af")
FILT_DIR = os.path.join(HERE, "data", "af_filt")
TIME_BUDGET_S = 40 * 60
N_TIMED = 5
SUBSET_K = 120
SUBSET_SEED = 0
COLD, HOT = 20, 50


def filter_pdb(acc):
    """Write data/af_filt/<acc>.pdb with residues of pLDDT >= MIN_PLDDT. Returns kept CA count."""
    src = os.path.join(AF_DIR, f"{acc}.pdb")
    dst = os.path.join(FILT_DIR, f"{acc}.pdb")
    lines = open(src).read().splitlines()
    ca_keys = [l[21] + l[22:27] for l in lines
               if l.startswith("ATOM") and l[12:16].strip() == "CA"]
    _, plddt = P.read_ca(src)          # same CA order as ca_keys
    assert len(plddt) == len(ca_keys), f"{acc}: CA parse mismatch"
    keep = {k for k, p in zip(ca_keys, plddt) if p >= P.MIN_PLDDT}
    with open(dst, "w") as f:
        for l in lines:
            if l.startswith("ATOM") and (l[21] + l[22:27]) in keep:
                f.write(l + "\n")
    return len(keep)


def run_encom(path):
    """ENCoM on one filtered model. Returns (mean fluctuation, entropy per mode, n_masses, n_modes)."""
    m = ENCoM(path)
    b = np.asarray(m.compute_bfactors(), dtype=float)
    n_modes = len(m.eigvals) - 6
    ent = float(m.compute_vib_entropy())
    if not (np.isfinite(b).all() and np.isfinite(ent) and n_modes > 0):
        raise ValueError("non-finite ENCoM output")
    return float(b.mean()), ent / n_modes, len(b), n_modes


def process(df_rows, gene, out_rows, seen):
    for r in df_rows.itertuples():
        if r.acc in seen:
            continue
        seen.add(r.acc)
        t0 = time.perf_counter()
        rec = dict(acc=r.acc, domain=r.domain, ogt=r.ogt, n=r.n, phylum=r.phylum,
                   gnm_compliance=r.compliance, encom_fluct=np.nan,
                   encom_entropy_per_mode=np.nan, n_masses=np.nan, n_ca_filtered=np.nan,
                   error="")
        try:
            rec["n_ca_filtered"] = filter_pdb(r.acc)
            fl, ent, nm, nmodes = run_encom(os.path.join(FILT_DIR, f"{r.acc}.pdb"))
            rec.update(encom_fluct=fl, encom_entropy_per_mode=ent, n_masses=nm)
        except Exception as exc:
            rec["error"] = f"{type(exc).__name__}: {exc}"[:200]
        rec["seconds"] = time.perf_counter() - t0
        out_rows.append(rec)
        print(f"  {gene} {r.acc}: {rec['seconds']:.2f} s  "
              f"{'ERROR ' + rec['error'] if rec['error'] else 'ok'}", flush=True)


def select_subset(df):
    """All species with ogt <= COLD or >= HOT, plus a fixed-seed random fill up to SUBSET_K."""
    forced = df[(df.ogt <= COLD) | (df.ogt >= HOT)]
    if len(forced) >= SUBSET_K:
        raise SystemExit(f"{len(forced)} forced species exceed the subset size {SUBSET_K}")
    rest = df.drop(forced.index)
    rng = np.random.default_rng(SUBSET_SEED)
    pick = rng.choice(rest.index.values, SUBSET_K - len(forced), replace=False)
    return df.loc[sorted(np.concatenate([forced.index.values, pick]))]


def run_gene(gene):
    os.makedirs(FILT_DIR, exist_ok=True)
    df, _ = A.load(gene, DATA)          # Bacteria + Archaea, with T_K and phylum
    df = df.reset_index(drop=True)
    print(f"{gene}: {len(df)} species in pilot csv")
    out, seen = [], set()
    t_start = time.perf_counter()
    first = df.iloc[:N_TIMED]
    process(first, gene, out, seen)
    t_per = (time.perf_counter() - t_start) / max(len(first), 1)
    projected = t_per * len(df)
    print(f"{gene}: {t_per:.2f} s per protein, projected {projected / 60:.1f} min for {len(df)}")
    subset_used = False
    if projected > TIME_BUDGET_S:
        sub = select_subset(df)
        subset_used = True
        print(f"{gene}: projected > 40 min, using fixed-seed subset of {len(sub)} species")
        process(sub, gene, out, seen)
    else:
        process(df, gene, out, seen)
    res = pd.DataFrame(out)
    res.to_csv(os.path.join(DATA, f"encom_{gene}.csv"), index=False, float_format="%.6g")
    fails = res[res.error != ""]
    print(f"{gene}: {len(res)} processed, {len(fails)} failed, subset={subset_used}, "
          f"mean {res.seconds.mean():.2f} s per protein")
    for _, f in fails.iterrows():
        print(f"  FAILED {gene} {f.acc}: {f.error}")
    return res, subset_used, t_per


def analysis_set(res, gene):
    """Bacteria, length filter as in short.py, every measure finite."""
    bac = res[res.domain == "Bacteria"].copy()
    ref = bac.n.median()
    rel = (bac.n - ref).abs() / ref
    keep = bac[(rel <= S.LEN_TOL)]
    keep = keep[np.isfinite(keep[["gnm_compliance", "encom_fluct",
                                  "encom_entropy_per_mode"]]).all(axis=1)]
    return keep.reset_index(drop=True), ref, int(len(bac) - len(keep))


def fit_measure(keep, col):
    lT = np.log(keep.ogt.values + 273.15)
    lN = np.log(keep.n.values)
    lM = np.log(keep[col].values)
    return S.fe_fit(keep, "phylum", lT, lM, lN)


def main():
    results, summaries, figdata, extra = {}, [], {}, {}
    for gene in GENES:
        res, subset_used, t_per = run_gene(gene)
        keep, ref, n_dropped_len = analysis_set(res, gene)
        n_fail = int((res.error != "").sum())
        results[gene] = (res, keep, subset_used, t_per)
        print(f"\n{gene}: analysis set N={len(keep)} Bacteria (median n {ref:.0f}, "
              f"{n_dropped_len} dropped by length or non-finite values)")
        if len(keep) < S.MIN_BACTERIA:
            print(f"{gene}: too few species for analysis")
            continue
        rho, p = stats.spearmanr(keep.gnm_compliance, keep.encom_fluct)
        rho_len, _ = stats.spearmanr(keep.n, keep.encom_fluct)
        # sanity: two proteins of similar length with clearly different ENCoM fluctuation
        d = keep[["n", "encom_fluct"]].values
        best = None
        for i in range(len(d)):
            for j in range(i + 1, len(d)):
                if abs(d[i, 0] - d[j, 0]) <= 2:
                    diff = abs(np.log(d[i, 1]) - np.log(d[j, 1]))
                    if best is None or diff > best[0]:
                        best = (diff, i, j)
        extra[gene] = dict(rho=rho, p=p, rho_len=rho_len, n_failed=n_fail,
                           n_total=len(res), subset=subset_used, t_per=t_per,
                           n_fe_pairs=best)
        if best:
            i, j = best[1], best[2]
            extra[gene]["pair"] = (keep.iloc[i][["acc", "n", "encom_fluct", "gnm_compliance"]].to_dict(),
                                   keep.iloc[j][["acc", "n", "encom_fluct", "gnm_compliance"]].to_dict())
        for measure, col in [("GNM compliance", "gnm_compliance"),
                             ("ENCoM fluctuation", "encom_fluct"),
                             ("ENCoM entropy per mode", "encom_entropy_per_mode")]:
            if (keep[col] <= 0).any():
                # log undefined: regress raw value instead (not triggered in practice)
                raise SystemExit(f"{gene} {col}: non-positive values, rule not implemented")
            fe = fit_measure(keep, col)
            summaries.append(dict(gene=gene, measure=measure, N=len(keep),
                                  n_species_fe=fe["n_species"], n_phyla=fe["n_groups"],
                                  slope=fe["slope"], ci_lo=fe["lo"], ci_hi=fe["hi"],
                                  spearman_gnm_vs_encom=rho if col == "encom_fluct" else np.nan,
                                  subset=subset_used))
        figdata[gene] = keep

    summ = pd.DataFrame(summaries)
    summ.to_csv(os.path.join(DATA, "encom_pilot_summary.csv"), index=False, float_format="%.4g")

    # figure: 2 rows (families) x 3 columns (measures), measure vs growth temperature
    fig, axes = plt.subplots(len(figdata), 3, figsize=(11, 3.2 * len(figdata)), squeeze=False)
    for row, (gene, keep) in enumerate(figdata.items()):
        for col_i, (lab, col) in enumerate([("GNM compliance", "gnm_compliance"),
                                            ("ENCoM fluctuation", "encom_fluct"),
                                            ("ENCoM entropy per mode", "encom_entropy_per_mode")]):
            ax = axes[row, col_i]
            ax.scatter(keep.ogt, keep[col], s=14, color="#2a78d6", alpha=0.7)
            ax.set_yscale("log")
            ax.set_title(f"{gene}: {lab}", fontsize=10)
            ax.set_xlabel("growth temperature (C)")
            ax.set_ylabel(lab + " (log)")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
    fig.suptitle("ENCoM pilot (Bacteria, length-filtered)", fontsize=11)
    fig.tight_layout()
    fig_path = os.path.join(HERE, "figures", "encom_pilot.png")
    os.makedirs(os.path.dirname(fig_path), exist_ok=True)
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)

    print("\nSUMMARY")
    print(summ.round(3).to_string(index=False))
    for g, e in extra.items():
        print(f"\n{g}: spearman(GNM, ENCoM fluct)={e['rho']:.3f} (p={e['p']:.2g}); "
              f"spearman(n, ENCoM fluct)={e['rho_len']:.3f}; failed {e['n_failed']}/{e['n_total']}; "
              f"subset={e['subset']}; {e['t_per']:.2f} s/protein (first 5)")
        if "pair" in e:
            a, b = e["pair"]
            print(f"  similar-length pair: {a['acc']} n={a['n']} fluct={a['encom_fluct']:.3f} "
                  f"GNM={a['gnm_compliance']:.3f} | {b['acc']} n={b['n']} "
                  f"fluct={b['encom_fluct']:.3f} GNM={b['gnm_compliance']:.3f}")
    print(f"\nfigure: {fig_path}")


if __name__ == "__main__":
    main()
