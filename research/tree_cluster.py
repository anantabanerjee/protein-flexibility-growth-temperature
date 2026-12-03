"""Species-level uncertainty for the tree-based pooled estimates (version B, all 68 families).

Usage:  ../.venv/bin/python tree_cluster.py [--draws 2000]

Why: tree.py pools family estimates as if families were independent, but the same species
sit in many families, so its intervals are too narrow. Drawing species with replacement
(as in confirm.py) is not possible here: a species drawn twice makes the tree covariance
matrix singular. Instead a random half of the tree tips is kept in each draw (delete-half
jackknife). For a half sample, the spread of the pooled value across draws estimates the
standard error of the full-sample pooled value directly.

Fixed within a draw: each family's fitted lambda and each family's pooling weight, both
from the full sample (tree_families.csv). Decided after the tree results were seen:
post hoc, not preregistered. Output: data/tree_cluster.csv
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
import confirm as CF  # noqa: E402
import pooled as PL  # noqa: E402
import tree as T  # noqa: E402

DATA = T.DATA
QUANT = ["flex_slope"] + CF.T3 + CF.T4 + list(CF.T2)
SEED = 2


def problems():
    """One entry per (family, quantity): y, X (version B), correlation matrix, tip codes, lambda."""
    smap = pd.read_csv(os.path.join(DATA, "gtdb_species_map.csv"))
    tables = {k: pd.read_csv(os.path.join(DATA, f"confirm_{k}_signatures.csv")) for k in T.SETS}
    fam = pd.read_csv(os.path.join(DATA, "tree_families.csv"))
    fam = fam[fam.version == "B"].set_index(["gene", "quantity"])
    need = set()
    for t in tables.values():
        need |= set(smap[smap.taxid.isin(t[t.domain == "Bacteria"].taxid)].tip)
    labels, C = T.shared_path_matrix(need)
    pos = {lab: i for i, lab in enumerate(labels)}
    out = []
    for setname, genes in T.SETS.items():
        for g in genes:
            if not os.path.exists(os.path.join(DATA, f"pilot_{g}.csv")):
                continue
            try:
                ft = T.family_tables(g, tables[setname], smap)
            except Exception:
                continue
            for kind in ("flex", "sig"):
                df = ft[kind][0]
                df = df[df.tip.isin(pos)].reset_index(drop=True)
                if len(df) < T.MIN_TIPS:
                    continue
                ii = np.array([pos[t] for t in df.tip])
                Cf = T.to_correlation(C[np.ix_(ii, ii)])
                for q in QUANT:
                    if (q == "flex_slope") != (kind == "flex") or (g, q) not in fam.index:
                        continue
                    y = df["y"].values if kind == "flex" else df["z_" + q].values
                    ok = np.isfinite(y) & np.isfinite(df.gc.values)
                    r = fam.loc[(g, q)]
                    if ok.sum() < T.MIN_TIPS or not np.isfinite(r.est) or not r.se > 0:
                        continue
                    X = np.column_stack([np.ones(ok.sum()), df.x.values[ok], df.lnN.values[ok], df.gc.values[ok]])
                    V = r.lam * Cf[np.ix_(ok, ok)]
                    V[np.diag_indices(ok.sum())] = 1.0
                    out.append(dict(gene=g, q=q, y=y[ok], X=X, V=V, tips=ii[ok], est=r.est, se=r.se))
    return out, len(labels)


def gls_slope(y, X, V):
    L = np.linalg.cholesky(V)
    b, *_ = np.linalg.lstsq(np.linalg.solve(L, X), np.linalg.solve(L, y), rcond=None)
    return b[1]


def main():
    draws = int(sys.argv[sys.argv.index("--draws") + 1]) if "--draws" in sys.argv else 2000
    probs, n_tips = problems()
    by_q = {q: [p for p in probs if p["q"] == q] for q in QUANT}
    pool, w = {}, {}
    for q, ps in by_q.items():
        pool[q] = PL.pool(np.array([p["est"] for p in ps]), np.array([p["se"] for p in ps]))
        w[q] = 1 / (np.array([p["se"] for p in ps]) ** 2 + pool[q]["tau2"])
        # check: refitting on all tips reproduces the stored estimates
        chk = max(abs(gls_slope(p["y"], p["X"], p["V"]) - p["est"]) for p in ps)
        assert chk < 1e-4, (q, chk)
    rng = np.random.default_rng(SEED)
    D = {q: np.full(draws, np.nan) for q in QUANT}
    for b in range(draws):
        keep = np.zeros(n_tips, bool)
        keep[rng.permutation(n_tips)[: n_tips // 2]] = True
        for q, ps in by_q.items():
            num = den = 0.0
            for j, p in enumerate(ps):
                m = keep[p["tips"]]
                if m.sum() < 10:
                    continue
                try:
                    v = gls_slope(p["y"][m], p["X"][m], p["V"][np.ix_(m, m)])
                except np.linalg.LinAlgError:
                    continue
                if np.isfinite(v):
                    num += w[q][j] * v
                    den += w[q][j]
            if den > 0:
                D[q][b] = num / den
        if b % 200 == 0:
            print(f"draw {b}", flush=True)
    rows = []
    for q in QUANT:
        d = D[q][np.isfinite(D[q])]
        se, mu, p = d.std(ddof=1), pool[q]["mu"], pool[q]
        rows.append(dict(quantity=q, k=p["k"], est=mu, se_species=se, half_sample_mean=d.mean(),
                         lo95=mu - 1.96 * se, hi95=mu + 1.96 * se, lo90=mu - 1.645 * se, hi90=mu + 1.645 * se,
                         hk_lo95=p["lo_hk"], hk_hi95=p["hi_hk"], se_hk=p["se_hk"], draws=len(d)))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA, "tree_cluster.csv"), index=False, float_format="%.5g")
    pd.set_option("display.width", 220)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
