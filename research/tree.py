"""Tree-based and GC-controlled robustness analysis (PREREGISTRATION.md, addendum A).

Usage:
  ../.venv/bin/python tree.py            # run both versions on both family sets
  ../.venv/bin/python tree.py --selftest # checks of the method on simulated data

Method: phylogenetic generalised least squares with Pagel's lambda, per family,
then pooled across families (pooled.pool). Tree: GTDB bac120 (data/gtdb/).
Needs data/gtdb_species_map.csv (gtdb_map.py) and the feature tables written by
confirm.py (data/confirm_{exploratory,confirmatory}_signatures.csv).

Outputs: data/gtdb_pruned.tree, data/tree_families.csv, data/tree_summary.csv
"""
import gzip
import os
import sys
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import confirm as CF  # noqa: E402
import pooled as PL  # noqa: E402
import short as S  # noqa: E402

DATA = os.path.join(HERE, "data")
MIN_TIPS = 30
LAMBDAS = np.round(np.arange(0, 1.0001, 0.05), 2)
SETS = {"exploratory": CF.EXPLORATORY,
        "confirmatory": open(os.path.join(DATA, "confirmatory_families.txt")).read().split()}


# ------------------------------------------------------------------ tree
def _check_tips(tree, need):
    """Stop if any requested tip (a text label) is absent from the tree: never drop tips silently."""
    have = {lf.taxon.label for lf in tree.leaf_nodes()}
    missing = sorted(t for t in need if isinstance(t, str) and t not in have)
    if missing:
        raise ValueError(f"{len(missing)} requested tips are not in the tree, e.g. {missing[:5]}")


def shared_path_matrix(tips_needed):
    """Return (labels, C): C[i, j] = branch length shared by tips i and j from the root."""
    import dendropy
    pruned = os.path.join(DATA, "gtdb_pruned.tree")
    asked_file = os.path.join(DATA, "gtdb_pruned_requested.txt")
    need = {t for t in tips_needed if isinstance(t, str)}
    tree = None
    # The cache is valid only if it was pruned for a set of tips that covers this request.
    # (Before 2026-12-02 (evening) any existing cache was reused, which silently dropped tips.)
    if os.path.exists(pruned) and os.path.exists(asked_file) and need <= set(open(asked_file).read().split("\n")):
        tree = dendropy.Tree.get(path=pruned, schema="newick", preserve_underscores=True)
    if tree is None:
        with gzip.open(os.path.join(DATA, "gtdb", "bac120.tree.gz"), "rt") as fh:
            tree = dendropy.Tree.get(file=fh, schema="newick", preserve_underscores=True)
        tree.retain_taxa_with_labels(need)
        _check_tips(tree, need)   # before the cache is written, so a bad request cannot poison it
        tree.write(path=pruned, schema="newick", unquoted_underscores=True)
        open(asked_file, "w").write("\n".join(sorted(need)))
    _check_tips(tree, need)
    leaves = tree.leaf_nodes()
    labels = [lf.taxon.label for lf in leaves]
    idx = {lab: i for i, lab in enumerate(labels)}
    n = len(labels)
    C = np.zeros((n, n))
    depth, below = {}, {}
    for node in tree.preorder_node_iter():
        parent = node.parent_node
        depth[node] = (depth[parent] if parent is not None else 0.0) + (node.edge_length or 0.0)
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            i = idx[node.taxon.label]
            below[node] = [i]
            C[i, i] = depth[node]
        else:
            groups = [below.pop(ch) for ch in node.child_node_iter()]
            for a in range(len(groups)):
                for b in range(a + 1, len(groups)):
                    C[np.ix_(groups[a], groups[b])] = depth[node]
                    C[np.ix_(groups[b], groups[a])] = depth[node]
            below[node] = [i for g in groups for i in g]
    return labels, C


# ------------------------------------------------------------------ model
def to_correlation(C):
    """Scale shared path lengths to correlations (unit diagonal).

    GTDB branch lengths are amounts of sequence change, not time, so tips sit at
    unequal distances from the root. Scaling gives every tip the same variance,
    and makes lambda = 0 exactly ordinary least squares.
    """
    d = np.sqrt(np.diag(C))
    return C / np.outer(d, d)


def pgls(y, X, C, lambdas=LAMBDAS):
    """GLS of y on X (first column must be the intercept) under Pagel's lambda.

    V = lambda * C off the diagonal, diag(C) on the diagonal. lambda by maximum
    likelihood on a grid. Returns slope of column 1, its standard error, lambda.
    """
    n, p = X.shape
    d = np.diag(C).copy()
    best = None
    for lam in lambdas:
        V = lam * C
        V[np.diag_indices(n)] = d
        try:
            L = np.linalg.cholesky(V)
        except np.linalg.LinAlgError:
            continue
        Xs = np.linalg.solve(L, X)
        ys = np.linalg.solve(L, y)
        beta, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
        r = ys - Xs @ beta
        rss = float(r @ r)
        ll = -0.5 * (n * np.log(rss / n) + 2 * np.log(np.diag(L)).sum() + n)
        if best is None or ll > best[0]:
            cov = rss / (n - p) * np.linalg.inv(Xs.T @ Xs)
            best = (ll, beta[1], float(np.sqrt(cov[1, 1])), lam)
    if best is None:
        return np.nan, np.nan, np.nan
    return best[1], best[2], best[3]


def family_tables(gene, table, smap):
    """One row per tree tip for this family: signatures (z-scored) and flexibility."""
    pil, _ = A.load(gene, DATA)
    ref_n = pil[pil.domain == "Bacteria"].n.median()
    fam = table[table.gene == gene].copy()
    for s in CF.SIGS:
        v = fam[s].values.astype(float)
        fin = np.isfinite(v)
        z = np.full(len(fam), np.nan)
        z[fin] = (v[fin] - v[fin].mean()) / v[fin].std(ddof=1)
        fam["z_" + s] = z
    fam = fam[(fam.domain == "Bacteria") & ((fam.n - ref_n).abs() / ref_n <= S.LEN_TOL)]
    fam = fam.assign(x=fam.ogt / 10.0, lnN=np.log(fam.n))
    flex = PL.prep(gene)
    flex = flex.assign(y=np.log(flex.compliance), x=np.log(flex.T_K), lnN=np.log(flex.n))
    out = {}
    for name, df in (("sig", fam), ("flex", flex)):
        n_before = df.taxid.nunique()
        df = df.merge(smap[["taxid", "tip", "gc"]], on="taxid", how="inner")
        num = df.select_dtypes("number").columns.difference(["taxid"])
        out[name] = (df.groupby("tip")[list(num)].mean().reset_index(), n_before, df.taxid.nunique())
    return out


def run():
    smap = pd.read_csv(os.path.join(DATA, "gtdb_species_map.csv"))
    tables = {k: pd.read_csv(os.path.join(DATA, f"confirm_{k}_signatures.csv")) for k in SETS}
    need = set()
    for k, t in tables.items():
        need |= set(smap[smap.taxid.isin(t[t.domain == "Bacteria"].taxid)].tip)
    labels, C = shared_path_matrix(need)
    pos = {lab: i for i, lab in enumerate(labels)}
    print(f"tree tips needed {len(need)}, found in tree {len(labels)}")
    rows = []
    for setname, genes in SETS.items():
        for g in genes:
            if not os.path.exists(os.path.join(DATA, f"pilot_{g}.csv")):
                continue
            try:
                ft = family_tables(g, tables[setname], smap)
            except Exception as exc:
                print(f"{g}: skipped ({type(exc).__name__}: {exc})")
                continue
            for kind, quantities in (("flex", ["flex_slope"]), ("sig", CF.SIGS)):
                df, n_before, n_mapped = ft[kind]
                df = df[df.tip.isin(pos)].reset_index(drop=True)
                if len(df) < MIN_TIPS:
                    continue
                ii = [pos[t] for t in df.tip]
                Cf = to_correlation(C[np.ix_(ii, ii)])
                for q in quantities:
                    y = df["y"].values if kind == "flex" else df["z_" + q].values
                    ok = np.isfinite(y) & np.isfinite(df.gc.values)
                    if ok.sum() < MIN_TIPS:
                        continue
                    Cq = Cf[np.ix_(ok, ok)]
                    base = [np.ones(ok.sum()), df.x.values[ok], df.lnN.values[ok]]
                    for version, X in (("A", np.column_stack(base)),
                                       ("B", np.column_stack(base + [df.gc.values[ok]]))):
                        est, se, lam = pgls(y[ok], X, Cq)
                        o_est, o_se, _ = pgls(y[ok], X, Cq, lambdas=[0.0])
                        rows.append(dict(set=setname, gene=g, quantity=q, version=version, n_tips=int(ok.sum()),
                                         species_before=n_before, species_mapped=n_mapped,
                                         est=est, se=se, lam=lam, ols_est=o_est, ols_se=o_se))
            print(f"{g}: done", flush=True)
    if not rows:   # e.g. data/temperature_data.tsv missing: do not overwrite the shipped table
        raise SystemExit("No family could be fitted (is data/temperature_data.tsv present? run fetch_data.py). Nothing written.")
    fam = pd.DataFrame(rows)
    fam.to_csv(os.path.join(DATA, "tree_families.csv"), index=False, float_format="%.6g")

    out = []
    for setname in ("exploratory", "confirmatory", "all"):
        sub = fam if setname == "all" else fam[fam.set == setname]
        for (q, v), d in sub.groupby(["quantity", "version"]):
            d = d[np.isfinite(d.est) & np.isfinite(d.se) & (d.se > 0)]
            if len(d) < 2:
                continue
            p = PL.pool(d.est.values, d.se.values)
            po = PL.pool(d.ols_est.values, d.ols_se.values)
            t90 = stats.t.ppf(0.95, p["k"] - 1)
            out.append(dict(set=setname, quantity=q, version=v, k=p["k"], est=p["mu"], lo95=p["lo_hk"],
                            hi95=p["hi_hk"], lo90=p["mu"] - t90 * p["se_hk"], hi90=p["mu"] + t90 * p["se_hk"],
                            I2=p["I2"], median_lambda=d.lam.median(), no_tree_est=po["mu"],
                            no_tree_lo95=po["lo_hk"], no_tree_hi95=po["hi_hk"],
                            median_tips=int(d.n_tips.median())))
    out = pd.DataFrame(out)
    out.to_csv(os.path.join(DATA, "tree_summary.csv"), index=False, float_format="%.5g")
    pd.set_option("display.width", 220)
    show = out[(out.set == "all")].sort_values(["version", "quantity"])
    print(show[["version", "quantity", "k", "est", "lo95", "hi95", "median_lambda", "no_tree_est"]]
          .round(3).to_string(index=False))


def selftest():
    """1) lambda = 0 equals ordinary least squares. 2) On traits simulated to drift along the
    real tree with no true temperature effect, how often does each method cry wolf?"""
    smap = pd.read_csv(os.path.join(DATA, "gtdb_species_map.csv"))
    table = pd.read_csv(os.path.join(DATA, "confirm_exploratory_signatures.csv"))
    labels, C = shared_path_matrix(set(smap[smap.taxid.isin(table.taxid)].tip))
    pos = {lab: i for i, lab in enumerate(labels)}
    df, _, _ = family_tables("tpiA", table, smap)["sig"]
    df = df[df.tip.isin(pos)].reset_index(drop=True)
    ii = [pos[t] for t in df.tip]
    Cf = to_correlation(C[np.ix_(ii, ii)])
    n = len(df)
    rng = np.random.default_rng(0)
    X = np.column_stack([np.ones(n), df.x.values, df.lnN.values])
    y = rng.normal(size=n)
    b_ols = np.linalg.lstsq(X, y, rcond=None)[0][1]
    b0, _, _ = pgls(y, X, Cf, lambdas=[0.0])
    print(f"lambda = 0 slope {b0:.10f} vs ordinary least squares {b_ols:.10f}")
    L = np.linalg.cholesky(Cf + 1e-9 * np.eye(n))
    # temperature itself follows the tree in real data; use the real temperatures
    hits_p = hits_o = 0
    lams, sims = [], 300
    for _ in range(sims):
        y = L @ rng.normal(size=n)                 # pure drift along the tree, no temperature effect
        e, se, lam = pgls(y, X, Cf)
        o, ose, _ = pgls(y, X, Cf, lambdas=[0.0])
        hits_p += abs(e / se) > stats.t.ppf(0.975, n - 3)
        hits_o += abs(o / ose) > stats.t.ppf(0.975, n - 3)
        lams.append(lam)
    print(f"tpiA tree, {n} tips, {sims} simulations with NO true effect:")
    print(f"  false alarms at the 5% level: tree-based {hits_p / sims:.3f}; ordinary regression {hits_o / sims:.3f}")
    print(f"  median fitted lambda {np.median(lams):.2f} (true value 1)")
    rows = []
    for name, h in (("tree-based", int(hits_p)), ("ordinary regression", int(hits_o))):
        lo, hi = stats.beta.ppf([0.025, 0.975], [h, h + 1], [sims - h + 1, sims - h])   # exact binomial interval
        rows.append(dict(method=name, tips=n, simulations=sims, false_alarms=h, rate=h / sims, lo95=lo, hi95=hi))
    pd.DataFrame(rows).to_csv(os.path.join(DATA, "tree_selftest.csv"), index=False, float_format="%.4g")


if __name__ == "__main__":
    selftest() if "--selftest" in sys.argv else run()
