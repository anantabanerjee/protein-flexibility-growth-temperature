"""Unit tests for the statistical helpers (confirm, pooled, tree).

Run:  ../.venv/bin/python -m pytest tests/test_stats.py     (if pytest is installed)
      ../.venv/bin/python tests/test_stats.py               (plain asserts)
No test calls confirm.main, confirm.build_table, tree.run or any long job.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RESEARCH = os.path.dirname(HERE)
sys.path.insert(0, RESEARCH)

import confirm as CF  # noqa: E402
import pooled as PL  # noqa: E402
import tree as TR  # noqa: E402


def close(a, b, tol=1e-9):
    return np.allclose(a, b, atol=tol, rtol=0, equal_nan=True)


# ------------------------------------------------------------------ holm / bh
def test_holm_hand_values():
    # sorted 0.005, 0.01, 0.03, 0.04 -> 4*.005=.02, 3*.01=.03, 2*.03=.06, 1*.04=.04 -> running max .06
    p = [0.01, 0.04, 0.03, 0.005]
    assert close(CF.holm(p), [0.03, 0.06, 0.06, 0.02])


def test_holm_monotone_and_capped():
    assert close(CF.holm([0.5, 0.4, 0.9]), [1.0, 1.0, 1.0])
    rng = np.random.default_rng(1)
    p = rng.uniform(size=40) ** 3
    adj = CF.holm(p)
    assert np.all(adj <= 1.0) and np.all(adj >= p - 1e-15)
    o = np.argsort(p)
    assert np.all(np.diff(adj[o]) >= -1e-15)          # monotone in p order
    assert close(CF.holm([0.02]), [0.02])


def test_bh_hand_values():
    # sorted .005,.01,.03,.04 -> raw .02,.02,.04,.04 ; step-up from the top keeps them
    p = [0.01, 0.04, 0.03, 0.005]
    assert close(CF.bh(p), [0.02, 0.04, 0.04, 0.02])
    # raw p*m/rank = .03, .03, .03 -> step-up gives .03 for all
    assert close(CF.bh([0.01, 0.02, 0.03]), [0.03, 0.03, 0.03])


def test_bh_nan_stays_nan():
    q = CF.bh([0.01, np.nan, 0.04])
    assert np.isnan(q[1])
    assert close(q[[0, 2]], [0.02, 0.04])             # m = 2
    assert np.all(np.isnan(CF.bh([np.nan, np.nan])))


# ------------------------------------------------------------------ two_sided_p, tost_p
def test_two_sided_p():
    d = np.arange(1.0, 11.0)
    assert close(CF.two_sided_p(d, 5.5), 1.0)
    assert close(CF.two_sided_p(d, 3.5), 0.6)         # min(.3, .7) * 2
    assert close(CF.two_sided_p(d, 0.0), 2 / 11)      # floor 2/(len+1)
    assert close(CF.two_sided_p(d, 100.0), 2 / 11)
    dn = np.concatenate([d, [np.nan, np.nan]])
    assert close(CF.two_sided_p(dn, 0.0), 2 / 11)     # NaN dropped before the floor


def test_tost_p():
    d = np.arange(1.0, 11.0)
    assert close(CF.tost_p(d, 5.5), 0.5)              # max(P(d>=5.5)=.5, P(d<=-5.5)=0)
    assert close(CF.tost_p(d, 20.0), 1 / 11)          # floor
    assert close(CF.tost_p(d, 0.5), 1.0)              # all d >= .5
    s = np.array([-3.0, -1.0, 0.0, 1.0, 3.0])
    assert close(CF.tost_p(s, 2.0), 0.2)              # one on each side: max(.2, .2)
    assert close(CF.tost_p(np.concatenate([s, [np.nan]]), 2.0), 0.2)


# ------------------------------------------------------------------ pooled.pool
def test_pool_equal_estimates():
    p = PL.pool([0.7, 0.7, 0.7, 0.7], [0.1, 0.2, 0.3, 0.4])
    assert p["tau2"] == 0.0 and close(p["mu"], 0.7)
    assert p["I2"] == 0.0 and p["k"] == 4


def test_pool_hand_dl():
    est, se = np.array([0.0, 1.0, 3.0]), np.array([1.0, 2.0, 1.0])
    p = PL.pool(est, se)
    # hand: w = 1, .25, 1 ; fe = 3.25/2.25 ; Q = 4.5556 ; C = 1.3333 ; tau2 = 1.9167 ; mu = 1.4012
    assert close(p["Q"], 41 / 9, 1e-9) and close(p["tau2"], (41 / 9 - 2) / (4 / 3), 1e-9)
    assert abs(p["tau2"] - 1.9167) < 1e-3 and abs(p["mu"] - 1.4012) < 1e-3
    # independent re-implementation
    w = 1 / se ** 2
    fe = (w * est).sum() / w.sum()
    Q = (w * (est - fe) ** 2).sum()
    tau2 = max(0, (Q - 2) / (w.sum() - (w ** 2).sum() / w.sum()))
    ws = 1 / (se ** 2 + tau2)
    assert close(p["mu"], (ws * est).sum() / ws.sum()) and close(p["se_dl"], np.sqrt(1 / ws.sum()))
    # HK interval contains mu and is wider-or-different from nothing weird
    assert p["lo_hk"] < p["mu"] < p["hi_hk"] and p["lo_dl"] < p["mu"] < p["hi_dl"]
    assert close(p["d_dl"], (p["mu"] + 1) / p["se_dl"])
    # homogeneous case: tau2 = 0 and mu = inverse-variance mean
    q = PL.pool([1.0, 1.1, 0.9], [0.5, 0.5, 0.5])
    assert q["tau2"] == 0.0 and close(q["mu"], 1.0)


# ------------------------------------------------------------------ tree.to_correlation
def test_to_correlation():
    rng = np.random.default_rng(2)
    A = rng.normal(size=(6, 6))
    C = A @ A.T + 0.5 * np.eye(6)
    R = TR.to_correlation(C)
    assert close(np.diag(R), 1.0) and close(R, R.T)
    assert np.all(np.abs(R) <= 1 + 1e-12)
    assert close(R[1, 2], C[1, 2] / np.sqrt(C[1, 1] * C[2, 2]))


# ------------------------------------------------------------------ tree.pgls
def block_corr(n_blocks, size, rho):
    n = n_blocks * size
    C = np.zeros((n, n))
    for b in range(n_blocks):
        s = slice(b * size, (b + 1) * size)
        C[s, s] = rho
    C[np.diag_indices(n)] = 1.0
    return C


def test_pgls_lambda0_equals_ols():
    rng = np.random.default_rng(3)
    n = 50
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    y = 0.5 * x + rng.normal(size=n)
    X = np.column_stack([np.ones(n), x, z])
    C = TR.to_correlation(block_corr(5, 10, 0.7))
    est, se, lam = TR.pgls(y, X, C, lambdas=[0.0])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    assert lam == 0.0 and abs(est - b[1]) < 1e-8
    r = y - X @ b
    se_ols = np.sqrt(r @ r / (n - 3) * np.linalg.inv(X.T @ X)[1, 1])
    assert abs(se - se_ols) < 1e-8


def test_pgls_recovers_slope_identity_C():
    rng = np.random.default_rng(4)
    n = 400
    x = rng.normal(size=n)
    y = 2 * x + rng.normal(scale=0.5, size=n)
    X = np.column_stack([np.ones(n), x])
    est, se, lam = TR.pgls(y, X, np.eye(n))
    assert abs(est - 2) < 0.1 and abs(est - 2) < 5 * se


def test_pgls_detects_lambda_with_block_C():
    rng = np.random.default_rng(5)
    nb, size = 8, 10
    n = nb * size
    C = block_corr(nb, size, 0.8)
    L = np.linalg.cholesky(C)
    X_ok = []
    lams = []
    for _ in range(50):
        y = L @ rng.normal(size=n)              # true lambda 1, no x effect
        x = rng.normal(size=n)
        X = np.column_stack([np.ones(n), x])
        est, se, lam = TR.pgls(y, X, C)
        lams.append(lam)
    frac = np.mean(np.array(lams) > 0.5)
    assert frac > 0.5, f"fitted lambda > 0.5 in only {frac:.2f} of sims; median {np.median(lams)}"


# ------------------------------------------------------------------ Fit + pooled + cluster_draws
def _toy_fits():
    rng = np.random.default_rng(6)
    n_species = 80
    species = np.arange(n_species)
    fits = []
    for slope, seed in ((0.5, 10), (0.6, 11), (0.4, 12)):
        r = np.random.default_rng(seed)
        ids = np.sort(r.choice(species, size=60, replace=False))
        x = r.normal(size=len(ids))
        y = slope * x + r.normal(scale=0.5, size=len(ids))

        def stat(idx, x=x, y=y):
            idx = np.asarray(idx)
            if len(idx) < 3 or np.ptp(x[idx]) == 0:
                return np.nan
            xc = x[idx] - x[idx].mean()
            return float((xc * (y[idx] - y[idx].mean())).sum() / (xc ** 2).sum())

        f = CF.Fit(stat, ids)
        f.own_bootstrap()
        fits.append(f)
    return fits, species


def test_fit_pooled_cluster_draws():
    fits, species = _toy_fits()
    for f in fits:
        assert np.isfinite(f.est) and np.isfinite(f.se) and f.se > 0 and f.n == 60
    p = CF.pooled(fits)
    assert p["k"] == 3 and np.all(p["w"] > 0) and abs(p["mu"] - 0.5) < 0.3
    D = CF.cluster_draws({"toy": fits}, {"toy": p["w"]}, list(species), 300)["toy"]
    assert np.all(np.isfinite(D))
    assert abs(D.mean() - p["mu"]) < 0.05, (D.mean(), p["mu"])
    assert D.std() > 0
    # a None family is skipped
    p2 = CF.pooled([fits[0], None, fits[1], fits[2]])
    assert p2["k"] == 3 and p2["w"][1] == 0
    D2 = CF.cluster_draws({"toy": [fits[0], None, fits[1], fits[2]]}, {"toy": p2["w"]}, list(species), 50)["toy"]
    assert np.all(np.isfinite(D2))



# ------------------------------------------------------------------ pruned-tree cache
def test_tree_cache_never_drops_tips():
    """Regression for the 2026-12-02 bug: a cache pruned for few tips was reused for more."""
    import gzip
    import tempfile
    old = TR.DATA
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, "gtdb"))
        with gzip.open(os.path.join(d, "gtdb", "bac120.tree.gz"), "wt") as fh:
            fh.write("((a_1:1,b_1:1):1,((c_1:1,d_1:1):1,e_1:2):1);")
        TR.DATA = d
        try:
            lab, C = TR.shared_path_matrix({"a_1", "b_1"})
            assert sorted(lab) == ["a_1", "b_1"]
            lab, C = TR.shared_path_matrix({"a_1", "b_1", "c_1", "d_1"})   # larger request: must rebuild
            assert sorted(lab) == ["a_1", "b_1", "c_1", "d_1"]
            i = {x: k for k, x in enumerate(lab)}
            assert close(C[i["c_1"], i["d_1"]], 2.0) and close(C[i["a_1"], i["c_1"]], 0.0)
            assert close(C[i["a_1"], i["a_1"]], 2.0) and close(C[i["c_1"], i["c_1"]], 3.0)
            lab, C = TR.shared_path_matrix({"a_1", "c_1"})                 # subset: cache reused, tips present
            assert {"a_1", "c_1"} <= set(lab)
            before = open(os.path.join(d, "gtdb_pruned.tree")).read()
            try:
                TR.shared_path_matrix({"a_1", "zz_9"})                     # unknown tip: must stop
                raise AssertionError("missing tip was not reported")
            except ValueError:
                pass
            assert open(os.path.join(d, "gtdb_pruned.tree")).read() == before   # cache not poisoned
        finally:
            TR.DATA = old


ALL = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]

if __name__ == "__main__":
    failed = 0
    for fn in ALL:
        try:
            fn()
            print("PASS", fn.__name__)
        except Exception as exc:  # noqa: BLE001
            failed += 1
            print("FAIL", fn.__name__, type(exc).__name__, exc)
    print("all passed" if not failed else f"{failed} FAILED")
    sys.exit(1 if failed else 0)
