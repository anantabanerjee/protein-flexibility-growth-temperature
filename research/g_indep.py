"""Independent implementation of the Q1 (PGLS, Pagel's lambda) and E1 (relatives'
temperature) estimators of PLAN_G.md sections 4 and 6, for cross-checking.

Written without reference to g_analysis.py, g_ou.py or tree.py.

Usage:
    python g_indep.py <tree.newick> <table.csv> <trait_column>
    python g_indep.py selftest

Conventions chosen here (see report / docstrings):
  * Only the tips passed in are used. Shared paths are measured from the most
    recent common ancestor of those tips (equivalent to pruning the tree to the
    tips and dropping the now-unused root stem).
  * Tip labels are read with underscores preserved.
"""
import sys
import numpy as np
import pandas as pd
import dendropy
from scipy.linalg import cholesky, solve_triangular

GRID = np.round(np.arange(0, 101) / 100.0, 2)


# ----------------------------------------------------------------- tree utils
def _load(tree):
    if isinstance(tree, dendropy.Tree):
        return tree
    return dendropy.Tree.get(path=tree, schema="newick", preserve_underscores=True,
                             rooting="force-rooted")


def _tree_index(tree, tips):
    """Depth of every node from the root, and the set of tip indices below each node."""
    tips = list(tips)
    pos = {t: k for k, t in enumerate(tips)}
    depth = {}
    for nd in tree.preorder_node_iter():
        el = nd.edge.length if (nd.edge is not None and nd.edge.length is not None) else 0.0
        depth[nd] = (depth[nd.parent_node] + el) if nd.parent_node is not None else 0.0
    below = {}
    leaf_of = {}
    for nd in tree.postorder_node_iter():
        if nd.is_leaf():
            lab = nd.taxon.label if nd.taxon is not None else None
            below[nd] = [pos[lab]] if lab in pos else []
            if lab in pos:
                leaf_of[pos[lab]] = nd
        else:
            below[nd] = [k for c in nd.child_nodes() for k in below[c]]
    missing = [t for t in tips if t not in pos or pos[t] not in leaf_of]
    if missing:
        raise ValueError(f"{len(missing)} tips not in tree, e.g. {missing[:3]}")
    return depth, below, leaf_of


def shared_path(tree_path, tips):
    """S_ij = distance from the root (MRCA of `tips`) to MRCA(i, j); S_ii = root-to-tip."""
    tree = _load(tree_path)
    depth, below, leaf_of = _tree_index(tree, tips)
    n = len(tips)
    S = np.zeros((n, n))
    base = None
    for nd in tree.postorder_node_iter():
        if nd.is_leaf():
            continue
        groups = [np.array(below[c], dtype=int) for c in nd.child_nodes() if below[c]]
        if len(groups) >= 2:
            for a in range(len(groups)):
                for b in range(a + 1, len(groups)):
                    S[np.ix_(groups[a], groups[b])] = depth[nd]
                    S[np.ix_(groups[b], groups[a])] = depth[nd]
        if len(below[nd]) == n and base is None:
            base = depth[nd]          # first (deepest) node holding all tips = their MRCA
    for k, nd in leaf_of.items():
        S[k, k] = depth[nd]
    return S - base


def to_corr(S):
    d = np.sqrt(np.diag(S))
    return S / np.outer(d, d)


# ----------------------------------------------------------------------- PGLS
def pgls(y, X, R, grid=GRID):
    """GLS with V(lam) = lam*R off-diagonal, 1 on the diagonal, lam by ML on grid.

    Returns dict: lam, beta, se (all coefficients), ll, and the ll profile.
    SE uses RSS/(n-p) * (X'V^-1 X)^-1.
    """
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    n, p = X.shape
    off = R - np.diag(np.diag(R))
    best = None
    prof = []
    for lam in grid:
        V = lam * off + np.eye(n)
        try:
            L = cholesky(V, lower=True)
        except np.linalg.LinAlgError:
            prof.append(np.nan)
            continue
        Xw = solve_triangular(L, X, lower=True)
        yw = solve_triangular(L, y, lower=True)
        A = Xw.T @ Xw                       # X' V^-1 X
        La = cholesky(A, lower=True)
        beta = solve_triangular(La.T, solve_triangular(La, Xw.T @ yw, lower=True), lower=False)
        r = yw - Xw @ beta
        rss = float(r @ r)
        logdet = 2.0 * np.sum(np.log(np.diag(L)))
        ll = -0.5 * (n * np.log(rss / n) + logdet + n)
        prof.append(ll)
        if best is None or ll > best["ll"]:
            Ainv = solve_triangular(La.T, solve_triangular(La, np.eye(p), lower=True), lower=False)
            se = np.sqrt(rss / (n - p) * np.diag(Ainv))
            best = dict(lam=float(lam), beta=beta, se=se, ll=ll, rss=rss)
    best["profile"] = np.array(prof)
    return best


# ------------------------------------------------------------------------ E1
def ogt_rel(tree_path, tips, ogt):
    """Weighted (1/patristic) mean OGT of the other tips in the smallest clade around
    each tip holding >= 3 other tips with a finite OGT. Weights normalised to 1.
    If some relatives are at patristic distance 0, they share all the weight equally."""
    tree = _load(tree_path)
    ogt = np.asarray(ogt, float)
    S = shared_path(tree, tips)
    depth, below, leaf_of = _tree_index(tree, tips)
    dg = np.diag(S)
    D = dg[:, None] + dg[None, :] - 2 * S
    has = np.isfinite(ogt)
    out = np.full(len(tips), np.nan)
    for i, leaf in leaf_of.items():
        nd = leaf.parent_node
        members = None
        while nd is not None:
            m = [k for k in below[nd] if k != i and has[k]]
            if len(m) >= 3:
                members = np.array(m)
                break
            nd = nd.parent_node
        if members is None:
            continue
        d = D[i, members]
        if np.any(d <= 0):
            w = (d <= 0).astype(float)
        else:
            w = 1.0 / d
        w = w / w.sum()
        out[i] = float(w @ ogt[members])
    return out


# ------------------------------------------------------------------- models
def _z(v):
    v = np.asarray(v, float)
    return (v - v.mean()) / v.std(ddof=1)


def design(df):
    return np.column_stack([np.ones(len(df)), df["ogt"].values / 10.0,
                            _z(df["gc_percentage"].values),
                            _z(np.log(df["protein_count"].values))])


def run(tree_path, table_path, trait):
    df = pd.read_csv(table_path)
    df = df.dropna(subset=["tip", "ogt", "gc_percentage", "protein_count", trait]).reset_index(drop=True)
    df["tip"] = df["tip"].astype(str)
    tips = list(df["tip"])
    tree = _load(tree_path)
    R = to_corr(shared_path(tree, tips))
    y = _z(df[trait].values)
    X = design(df)
    q1 = pgls(y, X, R)
    print(f"Q1 {trait}: n={len(df)} slope(OGT/10)={q1['beta'][1]:.6f} SE={q1['se'][1]:.6f} lam={q1['lam']:.2f}")
    rel = ogt_rel(tree, tips, df["ogt"].values)
    ok = np.isfinite(rel)
    Xe = np.column_stack([X[:, :2], rel / 10.0, X[:, 2:]])[ok]
    e1 = pgls(y[ok], Xe, R[np.ix_(ok, ok)])
    print(f"E1 {trait}: n={ok.sum()} b_rel(OGTrel/10)={e1['beta'][2]:.6f} SE={e1['se'][2]:.6f} "
          f"lam={e1['lam']:.2f} (own OGT/10 slope={e1['beta'][1]:.6f})")
    return q1, e1


# ------------------------------------------------------------------ selftest
def selftest():
    rng = np.random.default_rng(12345)
    # (a) lam = 0 equals OLS
    n = 60
    X = np.column_stack([np.ones(n), rng.normal(size=(n, 3))])
    y = X @ np.array([0.2, 0.5, -0.3, 0.1]) + rng.normal(size=n)
    A = rng.uniform(0, 0.5, size=(n, n)); R = (A + A.T) / 2; np.fill_diagonal(R, 1)
    g = pgls(y, X, np.eye(n) * 0 + np.eye(n), grid=[0.0])
    g2 = pgls(y, X, R, grid=[0.0])
    ols = np.linalg.lstsq(X, y, rcond=None)[0]
    print(f"(a) OLS slope {ols[1]:.10f}  PGLS lam=0 slope {g2['beta'][1]:.10f}  "
          f"max|diff| {np.max(np.abs(ols - g2['beta'])):.2e}  -> {'PASS' if np.allclose(ols, g2['beta']) and np.allclose(ols, g['beta']) else 'FAIL'}")

    # (b) 5-tip tree, S by hand
    nwk = "(((A:1,B:2):0.5,(C:1,D:0.5):1):1,E:3);"
    tree = dendropy.Tree.get(data=nwk, schema="newick", preserve_underscores=True)
    tips = ["A", "B", "C", "D", "E"]
    S = shared_path(tree, tips)
    # by hand: ABCD node depth 1, AB node 1.5, CD node 2; A=2.5 B=3.5 C=3 D=2.5 E=3
    Sh = np.array([[2.5, 1.5, 1.0, 1.0, 0.0],
                   [1.5, 3.5, 1.0, 1.0, 0.0],
                   [1.0, 1.0, 3.0, 2.0, 0.0],
                   [1.0, 1.0, 2.0, 2.5, 0.0],
                   [0.0, 0.0, 0.0, 0.0, 3.0]])
    print("(b) S computed:\n", S)
    print(f"(b) max|S - hand| {np.max(np.abs(S - Sh)):.2e} -> {'PASS' if np.allclose(S, Sh) else 'FAIL'}")

    # (c) OGTrel by hand. A-D: clade ABCD (3 others). E: root (4 others).
    ogt = np.array([30.0, 50.0, 70.0, 40.0, 90.0])
    # patristic distances by hand: AB 3, AC 3.5, AD 3, BC 4.5, BD 4, CD 1.5, E-A 5.5, E-B 6.5, E-C 6, E-D 5.5
    def wm(vals, ds):
        w = 1 / np.array(ds); return float(w @ np.array(vals) / w.sum())
    hand = np.array([wm([50, 70, 40], [3, 3.5, 3]),          # A -> 52.5
                     wm([30, 70, 40], [3, 4.5, 4]),
                     wm([30, 50, 40], [3.5, 4.5, 1.5]),
                     wm([30, 50, 70], [3, 4, 1.5]),
                     wm([30, 50, 70, 40], [5.5, 6.5, 6, 5.5])])
    rel = ogt_rel(tree, tips, ogt)
    print("(c) OGTrel computed:", np.round(rel, 6))
    print("(c) OGTrel by hand: ", np.round(hand, 6))
    print(f"(c) max|diff| {np.max(np.abs(rel - hand)):.2e} -> {'PASS' if np.allclose(rel, hand) else 'FAIL'}")

    # (d) lambda recovery on simulated 200-tip birth-death trees
    from dendropy.model.birthdeath import birth_death_tree
    import random
    lams = []
    beta = np.array([0.1, 0.4, -0.2, 0.15])
    for rep in range(20):
        t = birth_death_tree(birth_rate=1.0, death_rate=0.3, num_extant_tips=200,
                             rng=random.Random(1000 + rep))
        for nd in t.leaf_node_iter():
            nd.edge.length = (nd.edge.length or 0.0) + 0.05
        tps = [nd.taxon.label for nd in t.leaf_node_iter()]
        R = to_corr(shared_path(t, tps))
        m = len(tps)
        V = 0.7 * (R - np.diag(np.diag(R))) + np.eye(m)
        Xs = np.column_stack([np.ones(m), rng.normal(size=(m, 3))])
        ys = Xs @ beta + 0.8 * cholesky(V, lower=True) @ rng.normal(size=m)
        lams.append(pgls(ys, Xs, R)["lam"])
    lams = np.array(lams)
    print("(d) fitted lam per replicate:", lams)
    print(f"(d) mean lam {lams.mean():.3f} median {np.median(lams):.3f} SD {lams.std(ddof=1):.3f} "
          f"(SE of mean {lams.std(ddof=1)/np.sqrt(20):.3f}) -> "
          f"{'PASS' if abs(lams.mean() - 0.7) < 0.1 else 'CHECK'} (criterion |mean-0.7|<0.1)")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "selftest":
        selftest()
    elif len(sys.argv) == 4:
        run(sys.argv[1], sys.argv[2], sys.argv[3])
    else:
        print(__doc__)
        sys.exit(1)
