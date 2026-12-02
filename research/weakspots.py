"""Test 2: are hot species stiffer only at specific weak-spot positions?

Usage:  ../.venv/bin/python weakspots.py
Per family, per reference position covered by >=80% of species: relative flexibility
y = ln(compliance_res / protein mean compliance), regressed on ln(T_K) controlling ln(n),
within phylum (fixed effects), OLS t-test p per position. BH FDR 0.05 within family.
Null: permute OGT within phylum 200 times, count positions with p<0.01.
Outputs: data/weakspots_<gene>.csv, data/weakspots_summary.csv, figures/weakspots_<gene>.png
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
import motion as M  # noqa: E402
import short as S  # noqa: E402

N_PERM = 200
FDR = 0.05
TERM = 10
SEED = 1


def regress(Y, W, lT, lN, Gind):
    """Vectorised fixed-effects OLS per position. Y,W: species x positions (W = 1 if present).
    Returns slope on lT, p-value (t-test, df = N - groups - 2)."""
    Y = np.where(W > 0, Y, 0.0)

    def dm(X):  # mask-aware within-group demeaning
        X = X * W
        cnt = Gind.T @ W
        mean = (Gind.T @ X) / np.maximum(cnt, 1)
        return (X - Gind @ mean) * W
    y = dm(Y)
    t = dm(lT[:, None] * np.ones_like(W))
    n = dm(lN[:, None] * np.ones_like(W))
    Stt, Snn, Stn = (t * t).sum(0), (n * n).sum(0), (t * n).sum(0)
    Sty, Sny, Syy = (t * y).sum(0), (n * y).sum(0), (y * y).sum(0)
    det = Stt * Snn - Stn ** 2
    with np.errstate(all="ignore"):
        bt = (Snn * Sty - Stn * Sny) / det
        bn = (Stn * Sty * -1 + Stt * Sny) / det
        rss = Syy - bt * Sty - bn * Sny
        ngr = ((Gind.T @ W) > 0).sum(0)
        df = W.sum(0) - ngr - 2
        se = np.sqrt(np.maximum(rss, 0) / df * Snn / det)
        tval = bt / se
        p = 2 * stats.t.sf(np.abs(tval), df)
    bad = (df < 5) | ~np.isfinite(p) | (det <= 1e-12)
    bt[bad], p[bad] = np.nan, np.nan
    return bt, p


def bh(p):
    ok = np.isfinite(p)
    q = np.full_like(p, np.nan)
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    qq = np.empty_like(pv)
    qq[order] = np.minimum(ranked, 1)
    q[ok] = qq
    return q


def main():
    rng = np.random.default_rng(SEED)
    summ = []
    for gene in M.GENES:
        bac, ref_acc, ref_seq, ref_kind = M.build_family(gene)
        L = len(ref_seq)
        Cmat = M.to_ref_matrix(bac, L, "comp")
        meanc = np.array([r["comp"].mean() for r in bac.recs])
        Y = np.log(Cmat / meanc[:, None])
        Kmat = M.to_ref_matrix(bac, L, "contacts")
        cover = np.isfinite(Cmat).mean(0) >= M.COVER
        # species used: phylum with >= MIN_GROUP species (same rule as short.py)
        cnt = bac.phylum.value_counts()
        use = bac.phylum.map(lambda g: pd.notna(g) and cnt.get(g, 0) >= S.MIN_GROUP).values
        sub = bac[use].reset_index(drop=True)
        Yu, Cu = Y[use][:, cover], Cmat[use][:, cover]
        W = np.isfinite(Cu).astype(float)
        Yu = np.where(W > 0, Yu, 0.0)
        phyla = sub.phylum.values
        codes = pd.factorize(phyla)[0]
        Gind = np.eye(codes.max() + 1)[codes]
        lT, lN = np.log(sub.T_K.values), np.log(sub.n.values)
        slope, p = regress(Yu, W, lT, lN, Gind)
        q = bh(p)
        # permutation null: shuffle ln(T) within phylum
        real_cnt = int((p < 0.01).sum())
        perm_cnts = []
        for _ in range(N_PERM):
            lTp = lT.copy()
            for c in np.unique(codes):
                idx = np.where(codes == c)[0]
                lTp[idx] = lT[rng.permutation(idx)]
            _, pp = regress(Yu, W, lTp, lN, Gind)
            perm_cnts.append(int((pp < 0.01).sum()))
        perm_cnts = np.array(perm_cnts)
        emp_p = (1 + (perm_cnts >= real_cnt).sum()) / (N_PERM + 1)

        pos = np.where(cover)[0]
        tab = pd.DataFrame(dict(
            position=pos + 1, ref_residue=[ref_seq[i] for i in pos], slope=slope, p=p, q_bh=q,
            n_species=W.sum(0).astype(int),
            near_terminus=[(i < TERM) or (i >= L - TERM) for i in pos],
            mean_contacts=np.nanmean(Kmat[:, cover], axis=0)))
        tab["significant"] = tab.q_bh < FDR
        tab["stiffer_when_hot"] = tab.slope < 0
        tab.to_csv(os.path.join(M.DATA_DIR, f"weakspots_{gene}.csv"), index=False, float_format="%.5g")
        sig = tab[tab.significant]
        summ.append(dict(
            gene=gene, n_species=len(sub), n_positions_tested=int(np.isfinite(p).sum()),
            n_sig_fdr05=len(sig), n_sig_stiffer_hot=int((sig.slope < 0).sum()),
            n_sig_softer_hot=int((sig.slope > 0).sum()),
            n_sig_near_terminus=int(sig.near_terminus.sum()),
            n_p_lt_001_real=real_cnt, perm_mean_p_lt_001=perm_cnts.mean(),
            perm_max_p_lt_001=perm_cnts.max(), perm_p=emp_p,
            median_abs_slope=float(np.nanmedian(np.abs(slope)))))
        print(summ[-1], flush=True)

        fig, ax = plt.subplots(figsize=(10, 3.6))
        ax.axhline(0, color="grey", lw=0.8)
        ax.plot(tab.position, tab.slope, color="#2a78d6", lw=1)
        s = tab[tab.significant]
        ax.scatter(s.position, s.slope, color="#d62728", s=18, zorder=3,
                   label=f"FDR<0.05 ({len(s)})")
        ax.set_xlabel("Reference position (E. coli K12 numbering of kept residues)")
        ax.set_ylabel("slope of ln(rel. flexibility) vs ln(T_K)")
        ax.set_title(f"{gene}: weak spots (N={len(sub)}), permutation p={emp_p:.3f}")
        ax.legend(frameon=False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, "figures", f"weakspots_{gene}.png"), dpi=130)
        plt.close(fig)
    out = pd.DataFrame(summ)
    out.to_csv(os.path.join(M.DATA_DIR, "weakspots_summary.csv"), index=False, float_format="%.4g")
    print(out.to_string())


if __name__ == "__main__":
    main()
