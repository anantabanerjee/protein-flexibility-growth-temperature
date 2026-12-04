"""Project 2 (option G), estimator E2: Ornstein-Uhlenbeck adaptation to a Brownian predictor.
Plan: PLAN_G.md (version 2), section 6. Written 2026-12-04 before any signature exists.

MODEL (derived here from the stochastic differential equations, not copied from a package)
  Predictor (growth temperature/10):  dx = sigma_x dB_x                      (Brownian motion)
  Trait (a signature):                 dy = -alpha (y - a - b x) dt + sigma_y dB_y
  Root: x(0) = x0; y(0) = a + b x0 (trait starts at its optimum; stated assumption).
  Tree branch lengths are rescaled so that the median root-to-tip distance is 1 (unit u, PLAN_G 6).

  For a state z = (x, y) the drift matrix is A = [[0, 0], [alpha b, -alpha]], so over a branch of
  length d the transition is Phi(d) = [[1, 0], [b (1 - e), e]] with e = exp(-alpha d).
  The state covariance at depth s from the root is (integrating exp(Au) Q exp(Au)^T, Q = diag(sx2, sy2)):
     Sxx(s) = sx2 s
     Sxy(s) = sx2 b g1(s),           g1 = s - (1 - exp(-alpha s)) / alpha
     Syy(s) = sx2 b^2 g2(s) + sy2 h(s),
              g2 = s - 2 (1 - exp(-alpha s)) / alpha + (1 - exp(-2 alpha s)) / (2 alpha)
              h  = (1 - exp(-2 alpha s)) / (2 alpha)
  Two tips i, j whose most recent common ancestor is at depth s = s_ij, with ei = exp(-alpha (t_i - s)):
     Cov(x_i, x_j) = sx2 s                                   =: sx2 C_ij
     Cov(y_i, x_j) = sx2 b [(1 - ei) s + ei g1(s)]           =: sx2 b K_ij
     Cov(y_i, y_j) = sx2 b^2 [(1-ei)(1-ej) s + ((1-ei) ej + ei (1-ej)) g1(s) + ei ej g2(s)]
                     + sy2 ei ej h(s)                        =: sx2 b^2 Myy_ij + sy2 W_ij
  Conditional on the observed tip predictor x (likelihood of y given x):
     E[y | x]   = theta + gamma'w + b K C^-1 (x - x0 1)        (w = direct covariates, GC and log protein count)
     Cov[y | x] = sx2 b^2 (Myy - K C^-1 K') + v W2,  v = sy2 / (2 alpha) (stationary variance), W2 = 2 alpha W
  Limits (checked in selftest): alpha -> infinity gives y = theta + b x + independent noise (instantaneous
  adaptation); alpha -> 0 gives a Brownian trait unrelated to x.
  Half-life t_half = ln 2 / alpha, in units u.

FITTING
  For each alpha on the grid the data-independent work is done once: M = Myy - K C^-1 K', the Cholesky
  factor L of W2, and the eigen-decomposition of L^-1 M L^-T = U diag(lam) U'. With R = U' L^-1,
  Cov[y|x] = L U diag(sx2 b^2 lam + v) U' L', so for any data set the log-likelihood costs O(n) per
  (b, v) after one O(n^2) rotation. theta and gamma are profiled by weighted least squares; (b, log v)
  by Nelder-Mead; sx2 and x0 by Brownian-motion GLS of x on C (plug-in).
  t_half is profiled on 60 log-spaced values 0.001 to 10 (PLAN_G 6); the 95% interval is the set of
  grid values within chi2(1, 0.95) / 2 of the maximum; censoring at either grid end is reported.

Usage:
  ../.venv/bin/python g_ou.py selftest      # exact-likelihood check, limits, small recovery run
"""
import gzip
import os
import sys

import numpy as np
from scipy import linalg, optimize, stats

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
HALF_GRID = np.logspace(-3, 1, 60)
CHI = stats.chi2.ppf(0.95, 1) / 2.0


# ------------------------------------------------------------------ tree
def tree_matrices(tips, cache_tag):
    """Shared-path matrix S (MRCA depths) and root-to-tip depths t for the given GTDB tips, rescaled
    so the median root-to-tip distance is 1. Uses its own cache (never paper 1's gtdb_pruned.tree)."""
    import dendropy
    path = os.path.join(DATA, f"G_tree_{cache_tag}.tree")
    need = set(tips)
    if os.path.exists(path):
        tree = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
    else:
        with gzip.open(os.path.join(DATA, "gtdb", "bac120.tree.gz"), "rt") as fh:
            tree = dendropy.Tree.get(file=fh, schema="newick", preserve_underscores=True)
        tree.retain_taxa_with_labels(need)
        tree.write(path=path, schema="newick", unquoted_underscores=True)
    have = {lf.taxon.label for lf in tree.leaf_nodes()}
    if have != need:
        raise ValueError(f"tree/tip mismatch: missing {len(need - have)}, extra {len(have - need)}")
    labels = [lf.taxon.label for lf in tree.leaf_nodes()]
    idx = {lab: i for i, lab in enumerate(labels)}
    n = len(labels)
    S = np.zeros((n, n))
    depth, below = {}, {}
    for node in tree.preorder_node_iter():
        p = node.parent_node
        depth[node] = (depth[p] if p is not None else 0.0) + (node.edge_length or 0.0)
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            i = idx[node.taxon.label]
            below[node] = [i]
            S[i, i] = depth[node]
        else:
            groups = [below.pop(ch) for ch in node.child_node_iter()]
            for a in range(len(groups)):
                for b in range(a + 1, len(groups)):
                    S[np.ix_(groups[a], groups[b])] = depth[node]
                    S[np.ix_(groups[b], groups[a])] = depth[node]
            below[node] = [i for g in groups for i in g]
    scale = np.median(np.diag(S))
    S /= scale
    return labels, S, scale


# ------------------------------------------------------------------ covariance pieces
def pieces(S, alpha):
    """Return C, K, Myy, W2 for one alpha (all n x n)."""
    t = np.diag(S)
    s = S
    d = t[:, None] - s                     # distance from MRCA down to tip i (rows)
    ei = np.exp(-alpha * d)                # e_i for pair (i, j): uses t_i - s_ij
    ej = ei.T                              # e_j for pair (i, j): t_j - s_ij
    em = np.exp(-alpha * s)
    g1 = s - (1 - em) / alpha
    g2 = s - 2 * (1 - em) / alpha + (1 - em ** 2) / (2 * alpha)
    h = (1 - em ** 2) / (2 * alpha)
    K = (1 - ei) * s + ei * g1
    Myy = (1 - ei) * (1 - ej) * s + ((1 - ei) * ej + ei * (1 - ej)) * g1 + ei * ej * g2
    W2 = 2 * alpha * ei * ej * h
    return s, K, 0.5 * (Myy + Myy.T), 0.5 * (W2 + W2.T)


def _finite(*arrs):
    for a in arrs:
        if not np.all(np.isfinite(a)):
            raise FloatingPointError("non-finite values in OU matrices")


class Prepared:
    """Data-independent quantities for one alpha. (NumPy 2 with Apple Accelerate emits false matmul
    warnings; they are silenced here and every result is checked to be finite instead.)"""

    def __init__(self, S, half, Cchol=None):
        with np.errstate(all="ignore"):
            self._build(S, half, Cchol)
        _finite(self.KCinv, self.lam, self.R)

    def _build(self, S, half, Cchol):
        self.half = half
        self.alpha = np.log(2) / half
        C, K, Myy, W2 = pieces(S, self.alpha)
        self.Cchol = Cchol if Cchol is not None else linalg.cho_factor(C, lower=True)
        self.KCinv = linalg.cho_solve(self.Cchol, K.T).T          # K C^-1
        M = Myy - self.KCinv @ K.T
        M = 0.5 * (M + M.T)
        W2 = W2 + 1e-10 * np.eye(len(S))
        L = linalg.cholesky(W2, lower=True)
        Linv_M = linalg.solve_triangular(L, M, lower=True)
        Mt = linalg.solve_triangular(L, Linv_M.T, lower=True)
        lam, U = linalg.eigh(0.5 * (Mt + Mt.T))
        self.lam = np.clip(lam, 0, None)
        self.R = U.T @ linalg.solve_triangular(L, np.eye(len(S)), lower=True)
        self.logdetL = np.log(np.diag(L)).sum()


def bm_fit(x, Cchol):
    """GLS mean and REML-style rate of a Brownian trait on C."""
    one = np.ones_like(x)
    Ci1 = linalg.cho_solve(Cchol, one)
    x0 = (Ci1 @ x) / (Ci1 @ one)
    r = x - x0
    sx2 = (r @ linalg.cho_solve(Cchol, r)) / (len(x) - 1)
    return x0, sx2


def fit_alpha(P, y, x, Wcov, x0, sx2):
    """Maximise the conditional log-likelihood at one alpha. Returns (loglik, b, v, theta_gamma)."""
    n = len(y)
    X = np.column_stack([np.ones(n)] + ([Wcov] if Wcov is not None else []))
    with np.errstate(all="ignore"):
        z = P.KCinv @ (x - x0)                   # mean column multiplied by b
        yt, zt, Xt = P.R @ y, P.R @ z, P.R @ X
    _finite(yt, zt, Xt)

    def nll(par):
        b, logv = par
        dvar = sx2 * b * b * P.lam + np.exp(logv)
        wts = 1.0 / dvar
        r0 = yt - b * zt
        XtW = Xt.T * wts
        beta = np.linalg.solve(XtW @ Xt, XtW @ r0)
        res = r0 - Xt @ beta
        return 0.5 * (np.sum(np.log(dvar)) + np.sum(res * res * wts)) + P.logdetL

    # start: OLS slope of y on x and residual variance
    b0 = np.polyfit(x, y, 1)[0]
    v0 = np.var(y - b0 * x)
    best = None
    for bs in (b0, 0.5 * b0, 2 * b0):
        r = optimize.minimize(nll, [bs, np.log(max(v0, 1e-8))], method="Nelder-Mead",
                              options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    b, logv = best.x
    return -best.fun - 0.5 * n * np.log(2 * np.pi), b, np.exp(logv)


def profile(prepared, y, x, Wcov=None):
    """Profile log-likelihood over the half-life grid. Returns dict with estimate, interval, censoring."""
    x0, sx2 = bm_fit(x, prepared[0].Cchol)
    ll = np.array([fit_alpha(P, y, x, Wcov, x0, sx2)[0] for P in prepared])
    halves = np.array([P.half for P in prepared])
    k = int(np.argmax(ll))
    inside = ll >= ll[k] - CHI
    lo, hi = halves[inside].min(), halves[inside].max()
    b_hat = fit_alpha(prepared[k], y, x, Wcov, x0, sx2)[1]
    return dict(half=halves[k], lo=lo, hi=hi, cens_lo=bool(inside[0]), cens_hi=bool(inside[-1]),
                loglik=ll[k], b=b_hat, ll=ll)


def profile_many(S, ys, xs, Wcov=None, log_every=0):
    """Profile many data sets on one tree with alpha in the OUTER loop, so only one alpha's
    n x n matrices are held at a time (needed at n of about 2,600). ys, xs: arrays (m, n).
    Returns a list of dicts as profile()."""
    m = len(ys)
    Cchol = None
    ll = np.full((m, len(HALF_GRID)), -np.inf)
    bhat = np.zeros((m, len(HALF_GRID)))
    vhat = np.zeros((m, len(HALF_GRID)))
    fits = None
    for g, half in enumerate(HALF_GRID):
        P = Prepared(S, half, Cchol)
        Cchol = P.Cchol
        if fits is None:
            fits = [bm_fit(xs[k], Cchol) for k in range(m)]
        for k in range(m):
            ll[k, g], bhat[k, g], vhat[k, g] = fit_alpha(P, ys[k], xs[k], Wcov, *fits[k])
        del P
        if log_every and (g + 1) % log_every == 0:
            print(f"  E2 grid {g + 1}/{len(HALF_GRID)}", flush=True)
    out = []
    for k in range(m):
        j = int(np.argmax(ll[k]))
        inside = ll[k] >= ll[k, j] - CHI
        out.append(dict(half=HALF_GRID[j], lo=HALF_GRID[inside].min(), hi=HALF_GRID[inside].max(),
                        cens_lo=bool(inside[0]), cens_hi=bool(inside[-1]), loglik=ll[k, j],
                        b=bhat[k, j], v=vhat[k, j], ll=ll[k]))
    return out


def direct_profile_many(S, ys, xs, Wcov=None, grid=None):
    """NO-LAG comparison model (slouch's 'direct covariate'; PLAN_G amendment candidate, 2026-12-04):
         y = theta + b x + gamma'w + e,   e ~ N(0, v W2(alpha)),
    i.e. the trait tracks the tip predictor instantly and only the residual is an OU process (from the
    root, same W2 as the lagged model). alpha -> 0 gives a Brownian-like residual, alpha -> inf white noise.
    Same parameter count as the lagged model (theta, gamma, b, v, alpha), so the log-likelihood
    difference lagged - direct is an AIC difference; its null distribution is calibrated by simulation.
    theta, gamma, b and v are profiled exactly by GLS at each alpha. Returns arrays (loglik, half, b)."""
    grid = HALF_GRID if grid is None else grid
    ys, xs = np.atleast_2d(ys), np.atleast_2d(xs)
    m, n = ys.shape
    base = np.column_stack([np.ones(n)] + ([Wcov] if Wcov is not None else []))
    best = np.full(m, -np.inf)
    bh = np.zeros(m)
    bb = np.zeros(m)
    with np.errstate(all="ignore"):
        for half in grid:
            alpha = np.log(2) / half
            W2 = pieces(S, alpha)[3] + 1e-10 * np.eye(n)
            L = linalg.cholesky(W2, lower=True)
            logdet = 2 * np.log(np.diag(L)).sum()
            Bt = linalg.solve_triangular(L, base, lower=True)
            Yt = linalg.solve_triangular(L, ys.T, lower=True)
            Xt = linalg.solve_triangular(L, xs.T, lower=True)
            _finite(Bt, Yt, Xt)
            for k in range(m):
                A = np.column_stack([Bt, Xt[:, k]])
                coef, *_ = np.linalg.lstsq(A, Yt[:, k], rcond=None)
                r = Yt[:, k] - A @ coef
                v = (r @ r) / n
                ll = -0.5 * (n * np.log(2 * np.pi * v) + logdet + n)
                if ll > best[k]:
                    best[k], bh[k], bb[k] = ll, half, coef[-1]
    return best, bh, bb


def simulate(S, half, b, sx2, v, x0=0.0, theta=0.0, nsim=1, rng=None):
    """Draw tip (x, y) from the exact joint Gaussian of the model."""
    alpha = np.log(2) / half
    C, K, Myy, W2 = pieces(S, alpha)
    sy2 = 2 * alpha * v
    n = len(S)
    J = np.block([[sx2 * C, sx2 * b * K.T], [sx2 * b * K, sx2 * b * b * Myy + v * W2]])
    J = 0.5 * (J + J.T) + 1e-10 * np.eye(2 * n)
    Lj = np.linalg.cholesky(J)
    mu = np.concatenate([np.full(n, x0), np.full(n, theta + b * x0)])
    Z = rng.standard_normal((2 * n, nsim))
    with np.errstate(all="ignore"):
        D = mu[:, None] + Lj @ Z
    _finite(D)
    return D[:n].T, D[n:].T                       # arrays nsim x n


# ------------------------------------------------------------------ self-test
def random_tree_S(n, rng):
    """Random non-ultrametric tree (coalescent-like topology, random branch lengths) as an S matrix."""
    import dendropy
    from dendropy.simulate import treesim
    tns = dendropy.TaxonNamespace([f"T{i}" for i in range(n)])
    tr = treesim.birth_death_tree(birth_rate=1.0, death_rate=0.0, taxon_namespace=tns, num_extant_tips=n,
                                  rng=__import__("random").Random(int(rng.integers(1e9))))
    for e in tr.postorder_edge_iter():
        if e.length is not None:
            e.length *= rng.uniform(0.3, 1.7)       # break ultrametricity
            if e.head_node.is_leaf():
                e.length += 0.05                    # no near-zero terminal branches (singular C)
    labels = [lf.taxon.label for lf in tr.leaf_nodes()]
    idx = {lab: i for i, lab in enumerate(labels)}
    S = np.zeros((n, n))
    depth, below = {}, {}
    for node in tr.preorder_node_iter():
        p = node.parent_node
        depth[node] = (depth[p] if p is not None else 0.0) + (node.edge_length or 0.0)
    for node in tr.postorder_node_iter():
        if node.is_leaf():
            i = idx[node.taxon.label]
            below[node] = [i]
            S[i, i] = depth[node]
        else:
            gs = [below.pop(ch) for ch in node.child_node_iter()]
            for a in range(len(gs)):
                for b in range(a + 1, len(gs)):
                    S[np.ix_(gs[a], gs[b])] = depth[node]
                    S[np.ix_(gs[b], gs[a])] = depth[node]
            below[node] = [i for g in gs for i in g]
    return S / np.median(np.diag(S))


def selftest(n=150, reps=40):
    rng = np.random.default_rng(2)
    S = random_tree_S(n, rng)
    # 1) fast conditional likelihood equals the dense multivariate-normal conditional likelihood
    half, b, sx2, v = 0.3, 0.8, 1.0, 0.4
    X, Y = simulate(S, half, b, sx2, v, rng=rng)
    x, y = X[0], Y[0]
    P = Prepared(S, half)
    x0, s2 = bm_fit(x, P.Cchol)
    C, K, Myy, W2 = pieces(S, P.alpha)
    for (bb, vv, th) in [(0.8, 0.4, 0.1), (0.3, 1.2, -0.5)]:
        mu = th + bb * P.KCinv @ (x - x0)
        V = s2 * bb * bb * (Myy - P.KCinv @ K.T) + vv * W2
        dense = stats.multivariate_normal(mu, 0.5 * (V + V.T), allow_singular=False).logpdf(y)
        zt, yt, one = P.R @ (P.KCinv @ (x - x0)), P.R @ y, P.R @ np.ones(n)
        dvar = s2 * bb * bb * P.lam + vv
        res = yt - bb * zt - th * one
        fast = -0.5 * (np.sum(np.log(dvar)) + np.sum(res ** 2 / dvar)) - P.logdetL - 0.5 * n * np.log(2 * np.pi)
        print(f"[1] dense {dense:.6f}  fast {fast:.6f}  diff {abs(dense - fast):.2e}")
        assert abs(dense - fast) < 1e-6 * max(1, abs(dense))
    # 2) limits
    Pb = Prepared(S, 1e-4)
    C_, K_, M_, W_ = pieces(S, Pb.alpha)
    print(f"[2] alpha large: max|K - C| {np.abs(K_ - C_).max():.2e}, max|M_cond| "
          f"{np.abs(M_ - Pb.KCinv @ K_.T).max():.2e}, max offdiag W2 {np.abs(W_ - np.diag(np.diag(W_))).max():.2e}")
    Ps = Prepared(S, 1e4)
    C_, K_, M_, W_ = pieces(S, Ps.alpha)
    print(f"[2] alpha small: max|K| {np.abs(K_).max():.2e}, max|W2/(2 alpha) - S| "
          f"{np.abs(W_ / (2 * Ps.alpha) - S).max():.2e}")
    # 3) recovery on a small tree (the real self-test of PLAN_G uses the confirmatory tree)
    grid = [Prepared(S, h) for h in HALF_GRID]   # full grid: a coarse grid under-covers (checked 2026-12-04)
    for true_half in (0.1, 0.5):
        Xs, Ys = simulate(S, true_half, 0.8, 1.0, 0.3, nsim=reps, rng=rng)
        est, cover = [], 0
        for k in range(reps):
            pr = profile(grid, Ys[k], Xs[k])
            est.append(pr["half"])
            cover += pr["lo"] <= true_half <= pr["hi"]
        print(f"[3] true half {true_half}: median estimate {np.median(est):.3f}, "
              f"coverage {cover}/{reps} (grid of {len(grid)} points, n = {n})")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        selftest()
    else:
        print(__doc__)
