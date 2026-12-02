"""Do the weak-spot positions survive when indels and length variants are taken out? (Task B)

Usage:  ../.venv/bin/python indelcheck.py
Imports build_family / to_ref_matrix / COVER from motion.py, MIN_GROUP from short.py,
and bh / regress from weakspots.py. Re-runs the per-position fixed-effects fit of
weakspots.py for cmk and rnhA under three conditions and counts how many originally
significant positions (data/weakspots_<gene>.csv, significant == True) stay significant
with the same sign (BH FDR 0.05 recomputed within the rerun):
  R1  species whose kept length is within +-5% of the E. coli K12 reference length
  R2  per position, only species with no alignment gap within +-5 reference residues
  R3  adding identity-to-reference as a covariate (all species)
Also: whether significant positions sit next to alignment columns where >10% of
analysed species have a gap (own column, or either neighbouring column).
Outputs: data/indelcheck_summary.csv
"""
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import motion as M  # noqa: E402
import short as S  # noqa: E402
import weakspots as WS  # noqa: E402

GENES = ["cmk", "rnhA"]
R1_TOL = 0.05
WIN = 5
GAP_FRAC = 0.10
FDR = WS.FDR


def dm(v, g):
    """Subtract each phylum's mean (fixed effects)."""
    return v - pd.Series(v).groupby(g).transform("mean").values


def fit_positions(Y, W, lT, lN, codes, ident=None):
    """Per-position fixed-effects OLS (phylum FE), same df convention as weakspots.regress.
    Returns slope on lT and two-sided t-test p for every reference column."""
    P = Y.shape[1]
    slope = np.full(P, np.nan)
    pv = np.full(P, np.nan)
    for j in range(P):
        r = W[:, j] > 0
        m = int(r.sum())
        if m < 5:
            continue
        g = codes[r]
        cols = [lT[r], lN[r]] + ([ident[r]] if ident is not None else [])
        X = np.column_stack([dm(c, g) for c in cols])
        y = dm(Y[r, j], g)
        k = X.shape[1]
        df = m - len(np.unique(g)) - k
        if df < 5 or np.linalg.matrix_rank(X) < k:
            continue
        XtX = X.T @ X
        beta = np.linalg.solve(XtX, X.T @ y)
        res = y - X @ beta
        s2 = (res @ res) / df
        se = np.sqrt(s2 * np.linalg.inv(XtX)[0, 0])
        if not np.isfinite(se) or se <= 0:
            continue
        slope[j] = beta[0]
        pv[j] = 2 * stats.t.sf(abs(beta[0] / se), df)
    return slope, pv


def setup(gene):
    bac, ref_acc, ref_seq, ref_kind = M.build_family(gene)
    L = len(ref_seq)
    Cmat = M.to_ref_matrix(bac, L, "comp")
    meanc = np.array([r["comp"].mean() for r in bac.recs])
    Y = np.log(Cmat / meanc[:, None])
    cover = np.isfinite(Cmat).mean(0) >= M.COVER
    finite = np.isfinite(Cmat)
    # gap-free within +-WIN residues, per species and reference position
    gapfree = np.zeros_like(finite)
    for j in range(L):
        lo, hi = max(0, j - WIN), min(L, j + WIN + 1)
        gapfree[:, j] = finite[:, lo:hi].all(axis=1)
    return dict(gene=gene, bac=bac, ref_acc=ref_acc, ref_kind=ref_kind, L=L, Cmat=Cmat, Y=Y,
                cover=cover, finite=finite, gapfree=gapfree)


def run(D, row_mask, covid=False, gapfree_pos=False):
    """Phylum rule (>= MIN_GROUP species) applied within the rows kept by row_mask."""
    bac = D["bac"]
    rows = np.asarray(row_mask)
    cnt = bac.phylum[rows].value_counts()
    use = rows & bac.phylum.map(lambda g: pd.notna(g) and cnt.get(g, 0) >= S.MIN_GROUP).values
    idx = np.where(use)[0]
    cov = D["cover"]
    Y = D["Y"][idx][:, cov]
    C = D["Cmat"][idx][:, cov]
    W = np.isfinite(C).astype(float)
    if gapfree_pos:
        W = W * D["gapfree"][idx][:, cov]
    sub = bac.iloc[idx]
    codes = pd.factorize(sub.phylum.values)[0]
    lT, lN = np.log(sub.T_K.values), np.log(sub.n.values)
    ident = sub.identity.values if covid else None
    slope, p = fit_positions(Y, W, lT, lN, codes, ident)
    q = WS.bh(p)
    pos_idx = np.where(cov)[0]           # reference index (0-based) per column
    return dict(n=len(idx), pos=pos_idx, slope=slope, p=p, q=q)


def main():
    rows = []
    for gene in GENES:
        D = setup(gene)
        bac, L = D["bac"], D["L"]
        all_rows = np.ones(len(bac), bool)
        base = run(D, all_rows)

        # ---- validation: baseline must reproduce weakspots.py ----
        ws = pd.read_csv(os.path.join(M.DATA_DIR, f"weakspots_{gene}.csv"))
        ref_p = WS.regress  # vectorised version, cross-check on the same species set
        cov_pos = base["pos"] + 1
        assert list(ws.position) == list(cov_pos), "position grid mismatch"
        d_slope = np.nanmax(np.abs(base["slope"] - ws.slope.values))
        d_p = np.nanmax(np.abs(base["p"] - ws.p.values))
        q_match = np.sum((base["q"] < FDR) == ws.significant.values)
        print(f"{gene}: baseline check vs weakspots csv: max|dslope| {d_slope:.2g}, "
              f"max|dp| {d_p:.2g}, significance flags agree at {q_match}/{len(ws)} positions "
              f"(reference {D['ref_kind']} {D['ref_acc']}, L={L}, N={base['n']})")

        orig_sig = ws.significant.values.astype(bool)
        orig_j = base["pos"][orig_sig]           # 0-based reference indices
        orig_sign = np.sign(ws.slope.values[orig_sig])
        n_orig = int(orig_sig.sum())

        # ---- gap structure of the baseline analysed set ----
        use_rows = base  # same species set as baseline
        cnt = bac.phylum.value_counts()
        base_idx = np.where(bac.phylum.map(lambda g: pd.notna(g) and cnt.get(g, 0) >= S.MIN_GROUP).values)[0]
        gapfrac = 1 - D["finite"][base_idx].mean(axis=0)  # per reference column
        own = gapfrac[orig_j]
        adj = np.array([max(gapfrac[j - 1] if j > 0 else 0, gapfrac[j + 1] if j < L - 1 else 0)
                        for j in orig_j])
        n_own = int((own > GAP_FRAC).sum())
        n_any = int(((own > GAP_FRAC) | (adj > GAP_FRAC)).sum())
        cov_gap = int((gapfrac[base["pos"]] > GAP_FRAC).sum())
        print(f"{gene}: significant {n_orig}; gap fraction > {GAP_FRAC:.0%} in own column for "
              f"{n_own}, in own or adjacent column for {n_any}; covered columns with that gap "
              f"level: {cov_gap}/{len(base['pos'])}")

        # ---- reruns ----
        Lref = L
        r1_rows = (np.abs(bac.n.values - Lref) / Lref) <= R1_TOL
        reruns = [
            ("baseline", run(D, all_rows)),
            ("R1_len_within_5pct", run(D, r1_rows)),
            ("R2_gapfree_pm5", run(D, all_rows, gapfree_pos=True)),
            ("R3_identity_covariate", run(D, all_rows, covid=True)),
        ]
        for name, res in reruns:
            # survival: same position, significant now, same sign
            pos_now = {p_: i for i, p_ in enumerate(res["pos"])}
            surv = 0
            for j, s_ in zip(orig_j, orig_sign):
                i = pos_now.get(j)
                if i is None:
                    continue
                if res["q"][i] < FDR and np.sign(res["slope"][i]) == s_:
                    surv += 1
            n_sig_now = int(np.sum(res["q"] < FDR))
            print(f"  {name:<24} N={res['n']:>4}  tested {int(np.isfinite(res['p']).sum()):>4}  "
                  f"sig now {n_sig_now:>3}  original sig surviving (same sign) {surv}/{n_orig}")
            rows.append(dict(
                gene=gene, ref_kind=D["ref_kind"], ref_acc=D["ref_acc"], rerun=name,
                n_species=res["n"], n_positions_tested=int(np.isfinite(res["p"]).sum()),
                n_sig_original=n_orig, n_sig_rerun=n_sig_now, n_survive_same_sign=surv,
                survive_frac=surv / n_orig if n_orig else np.nan,
                n_sig_own_col_gap_gt10=n_own if name == "baseline" else np.nan,
                n_sig_own_or_adjacent_gap_gt10=n_any if name == "baseline" else np.nan,
                n_covered_cols_gap_gt10=cov_gap if name == "baseline" else np.nan,
                n_covered_cols=len(base["pos"]) if name == "baseline" else np.nan))

    out = pd.DataFrame(rows)
    path = os.path.join(M.DATA_DIR, "indelcheck_summary.csv")
    out.to_csv(path, index=False, float_format="%.4g")
    print(f"\nsummary: {path}")


if __name__ == "__main__":
    main()
