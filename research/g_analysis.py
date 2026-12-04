"""Project 2 (option G): analysis. Implements research/PLAN_G.md v2 (commit 66df3e9).

Stages, run in this order; each writes its own files and reads only what is stated.
  explore : Q1 and E2 on the EXPLORATORY set -> data/G_explore.csv (simulation parameters).
  calib   : on the CONFIRMATORY TREE with exploratory parameters. Reads confirmatory OGT, GC and
            protein counts (not signatures). E2 self-test, null/misspecification sets with
            representative parameters, power, placebo
            -> data/G_selftest.csv, G_nulls_rep.csv, G_power.csv, G_placebo.csv.
  primary : confirmatory Q1, E1, E2; per-signature null sets; Holm over 10 tests
            -> data/G_primary_q1.csv, G_primary_q2.csv, G_leaveout.csv, G_sigcorr.csv.
  test    : unit checks (Pagel fit against paper 1's tree.pgls; Holm). Jump variance, lineage error and E1
            weights were checked separately by the 2026-12-04 review (scratch script, not in this file).

Usage: ../.venv/bin/python -W ignore g_analysis.py <stage>

Methods in brief (full text in PLAN_G.md):
- Pagel's lambda: V(lam) = lam R + (1 - lam) I, with R the tree's shared-path matrix scaled to unit
  diagonal (paper 1's covariance form). R = U diag(e) U' is diagonalised once, so V(lam) =
  U diag(lam e + 1 - lam) U' and every lambda costs O(n p) after one rotation of y and X. Same
  maximum-likelihood criterion as tree.pgls (checked in `test`).
- E1: OGTrel_i = 1/distance-weighted mean OGT of the other tips in the smallest clade around tip i
  holding at least 3 other tips. b_rel = coefficient on OGTrel in Q1's model plus OGTrel.
- E2: g_ou.profile_many (Hansen-type OU on a Brownian predictor; equations in g_ou.py's header).
- Units: OGT enters as OGT / 10 (slopes per 10 C); signatures are z-scored within the set;
  GC and log protein count are z-scored within the set. Tree distances in u (median root-to-tip = 1).

Implementation choices not fixed by the plan (stated here, before any confirmatory signature is read):
- Null-set seeds: 3 (representative, calib) and 7 (per signature, primary). Power for Q2 uses seed 6
  stream 1, Q1 power seed 6 stream 0.
- Jump process (null set d): compound Poisson, 2 jumps per u on average, normal jump sizes with
  variance sx2 / 2 so the per-u variance equals the Brownian rate fitted to the observed OGT.
- Representative parameters for calib: element-wise medians over the five signatures of the
  exploratory fits. The placebo uses the median exploratory lambda (the confirmatory fits are not
  available before calib; the plan's "median fitted lambda" is read as the exploratory one).
- Q1 placebo false positive: bootstrap interval excludes 0 in either direction. Q2 placebo false
  positive: all four rule parts hold, with thresholds (ii) and (iv) taken from null sets simulated
  under the placebo's own generating model.
- Power criteria use the real procedures (bootstrap, 500 draws) at alpha 0.05 and at 0.005 (the
  strictest Holm step for 10 tests), so the true power lies between the two.
- Lineage-structured error uses the tree CORRELATION matrix (unit diagonal), so every tip's error SD is
  exactly the stated value; strict Brownian motion would scale it with root-to-tip distance.
- Break-even error uses the lineage-structured sets (no error, 2, 4, 6 C), percentiles made monotone by a
  running maximum; outside that range it is flagged ("not exceeded" or "> 6 C").
- Q2 power: data come from the OU model (exploratory E2 b, v) while the (ii)/(iv) thresholds come from
  Pagel-model null sets (exploratory Q1 beta, lambda, s2). A limitation of the power estimate only; in
  primary the observed data and their nulls share one model. Power E1 bootstraps use seed [5, 1].
- load() drops tips whose signature is not finite (it reads finiteness only, never values); none were
  non-finite in G_signatures.csv.
- Rule 5 details (g_data): "under 50 residues" counts standard residues; "fewer than 1,000 proteins"
  counts proteins kept after the stop and length filters.
- The "underpowered" label (Q2 power at 4 h* below 50%) is applied from G_power.csv when reporting.
- Code review 2026-12-04 (independent agent): leave-out slopes now use full-set z-scores; primary null
  b_rel uses the same 0.01 lambda grid as the observed value.
- After proteome exclusion (rule 5) the tree is re-pruned to the final tips (cache tag
  '<set>_final') and u and h* are recomputed on it.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g_ou as O  # noqa: E402

D = os.path.join(HERE, "data")
SIGS = ["ivywrel", "cvp", "log_ekqh", "logit_rratio", "charged"]
GRID01 = np.round(np.arange(0, 1.0001, 0.01), 2)
GRID05 = np.round(np.arange(0, 1.0001, 0.05), 2)
NB = 500
SDS = [2, 4, 6]
JUMP_RATE = 2.0


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ data
def load(setname):
    sp = pd.read_csv(os.path.join(D, "G_split.csv"))
    sg = pd.read_csv(os.path.join(D, "G_signatures.csv"), keep_default_na=False, na_values=[""])
    sg["excluded"] = sg["excluded"].fillna("")
    df = sp[sp.set == setname].merge(sg, on="assembly", how="left", validate="1:1")
    n0 = len(df)
    missing = df.n_kept.isna().sum()
    df = df[df.n_kept.notna() & (df.excluded == "")]
    fin = np.isfinite(df[SIGS].astype(float)).all(axis=1)
    nonfin = int((~fin).sum())
    df = df[fin]
    log(f"{setname}: {n0} tips in split; no proteome {missing}; excluded by rule 5 "
        f"{n0 - missing - len(df) - nonfin}; non-finite signature {nonfin}; analysed {len(df)}")
    labels, S, scale = O.tree_matrices(df.tip.tolist(), f"{setname}_final")
    df = df.set_index("tip").loc[labels].reset_index()
    z = lambda v: (v - v.mean()) / v.std(ddof=1)  # noqa: E731
    cov = np.column_stack([z(df.gc_percentage.values.astype(float)),
                           z(np.log(df.protein_count.values.astype(float)))])
    x = df.ogt.values.astype(float) / 10.0
    return df, S, scale, x, cov, labels


def h_star(S):
    d = np.diag(S)
    Dm = d[:, None] + d[None, :] - 2 * S
    np.fill_diagonal(Dm, np.inf)
    return float(np.median(Dm.min(1)))


def zs(v):
    v = np.asarray(v, float)
    return (v - v.mean()) / v.std(ddof=1)


# ------------------------------------------------------------------ Pagel's lambda, many y at once
class Pagel:
    def __init__(self, S):
        d = np.sqrt(np.diag(S))
        R = S / np.outer(d, d)
        with np.errstate(all="ignore"):
            ev, U = np.linalg.eigh(0.5 * (R + R.T))
        O._finite(ev, U)
        self.ev, self.U, self.n = np.clip(ev, 1e-12, None), U, len(S)

    def dvec(self, lam):
        return lam * self.ev + (1.0 - lam)

    def rot(self, A):
        with np.errstate(all="ignore"):
            r = self.U.T @ A
        O._finite(r)
        return r

    def fit_many(self, Y, X, grid=GRID01, Yt=None, Xt=None):
        """ML Pagel fit of each column of Y on X. Returns beta (p x m), se (p x m), lam, s2, ll."""
        Y = Y if Y.ndim == 2 else Y[:, None]
        Yt = self.rot(Y) if Yt is None else Yt
        Xt = self.rot(X) if Xt is None else Xt
        n, p = X.shape
        m = Y.shape[1]
        bl = np.full(m, -np.inf)
        beta = np.zeros((p, m))
        dA = np.zeros((p, m))
        lam = np.zeros(m)
        rss = np.zeros(m)
        with np.errstate(all="ignore"):
            for L in grid:
                dv = np.maximum(self.dvec(L), 1e-12)
                w = 1.0 / dv
                XtW = Xt.T * w
                Ai = np.linalg.inv(XtW @ Xt)
                B = Ai @ (XtW @ Yt)
                Rr = Yt - Xt @ B
                r = (w[:, None] * Rr * Rr).sum(0)
                ll = -0.5 * (n * np.log(r / n) + np.log(dv).sum() + n)
                bt = ll > bl
                if bt.any():
                    bl[bt], beta[:, bt], lam[bt], rss[bt] = ll[bt], B[:, bt], L, r[bt]
                    dA[:, bt] = np.diag(Ai)[:, None]
        O._finite(beta, bl)
        s2 = rss / (n - p)
        return dict(beta=beta, se=np.sqrt(s2[None, :] * dA), lam=lam, s2=s2, ll=bl)

    def draw(self, lam, s2, m, rng):
        Z = rng.standard_normal((self.n, m))
        with np.errstate(all="ignore"):
            r = self.U @ (np.sqrt(s2 * self.dvec(lam))[:, None] * Z)
        O._finite(r)
        return r


def design(x, cov, rel=None, gc=True):
    cols = [np.ones(len(x)), x] + ([rel] if rel is not None else []) + ([cov] if gc else [cov[:, 1:]])
    return np.column_stack(cols)


# ------------------------------------------------------------------ E1 neighbours
def neighbour_matrix(setname, labels, S):
    """Row-normalised 1/distance weights over the other tips of the smallest clade holding >= 3 of them."""
    import dendropy
    from scipy import sparse
    tree = dendropy.Tree.get(path=os.path.join(D, f"G_tree_{setname}_final.tree"), schema="newick",
                             preserve_underscores=True)
    idx = {lab: i for i, lab in enumerate(labels)}
    below = {}
    for node in tree.postorder_node_iter():
        below[node] = ([idx[node.taxon.label]] if node.is_leaf()
                       else [i for ch in node.child_node_iter() for i in below[ch]])
    d = np.diag(S)
    rows, cols, vals = [], [], []
    for leaf in tree.leaf_node_iter():
        i = idx[leaf.taxon.label]
        node = leaf
        while len(below[node]) < 4:
            node = node.parent_node
        oth = np.array([j for j in below[node] if j != i])
        dist = d[i] + d[oth] - 2 * S[i, oth]
        if (dist <= 1e-9).any():
            neighbour_matrix.n_zero = getattr(neighbour_matrix, "n_zero", 0) + 1
        w = 1.0 / np.maximum(dist, 1e-9)
        rows += [i] * len(oth)
        cols += oth.tolist()
        vals += (w / w.sum()).tolist()
    return sparse.csr_matrix((vals, (rows, cols)), shape=(len(labels), len(labels)))


# ------------------------------------------------------------------ simulation pieces
def jump_sim(setname, labels, scale, sx2, x0, m, rng, rate=JUMP_RATE):
    import dendropy
    tree = dendropy.Tree.get(path=os.path.join(D, f"G_tree_{setname}_final.tree"), schema="newick",
                             preserve_underscores=True)
    idx = {lab: i for i, lab in enumerate(labels)}
    sj = np.sqrt(sx2 / rate)
    val = {}
    out = np.zeros((m, len(labels)))
    for node in tree.preorder_node_iter():
        p = node.parent_node
        base = val[p] if p is not None else np.full(m, x0)
        k = rng.poisson(rate * (node.edge_length or 0.0) / scale, m)
        v = base + np.sqrt(k) * sj * rng.standard_normal(m)
        if node.is_leaf():
            out[:, idx[node.taxon.label]] = v
        else:
            val[node] = v
    return out


def ogt_error(pg, sd, kind, m, rng):
    """Error in units of 10 C. 'ind': independent; 'lin': half the variance Brownian on the tree."""
    s = sd / 10.0
    E = rng.standard_normal((m, pg.n))
    if kind == "ind":
        return s * E
    return s * np.sqrt(0.5) * E + pg.draw(1.0, 0.5 * s * s, m, rng).T


def null_sets(pg, x, cov, beta, lam, s2, setname, labels, scale, sx2, x0, m, rng, which):
    """No-lag data: y = X(x_true) beta + Pagel residual; returns dict name -> (Y m x n, Xobs m x n)."""
    out = {}
    Xd = design(x, cov)
    for name in which:
        if name == "d":
            xt = jump_sim(setname, labels, scale, sx2, x0, m, rng)
            Y = np.stack([design(xt[k], cov) @ beta for k in range(m)]) + pg.draw(lam, s2, m, rng).T
            out[name] = (Y, xt)
            continue
        Y = (Xd @ beta)[None, :] + pg.draw(lam, s2, m, rng).T
        if name == "a":
            out[name] = (Y, np.tile(x, (m, 1)))
        else:
            kind, sd = name.split("_")
            out[name] = (Y, x[None, :] + ogt_error(pg, int(sd), kind, m, rng))
    return out


NULL_ALL = ["a", "ind_2", "ind_4", "ind_6", "lin_2", "lin_4", "lin_6", "d"]


# ------------------------------------------------------------------ estimators
def q1_fit(pg, y, x, cov, gc=True, grid=GRID01):
    X = design(x, cov, gc=gc)
    f = pg.fit_many(y, X, grid)
    return X, dict(beta=f["beta"][:, 0], se=f["se"][:, 0], lam=f["lam"][0], s2=f["s2"][0])


def q1_boot(pg, X, fit, rng, nb=NB):
    Y = (X @ fit["beta"])[:, None] + pg.draw(fit["lam"], fit["s2"], nb, rng)
    b = pg.fit_many(Y, X, GRID05)["beta"][1]
    lo, hi = np.percentile(b, [2.5, 97.5])
    p = max(2 * min((b <= 0).mean(), (b >= 0).mean()), 1.0 / (nb + 1))
    return lo, hi, p


def e1_fit(pg, y, x, cov, Wn, grid=GRID01):
    X = design(x, cov, rel=Wn @ x)
    f = pg.fit_many(y, X, grid)
    return X, f["beta"][2, 0], f


def e1_point_many(pg, Y, Xobs, cov, Wn, grid=GRID05):
    Yt = pg.rot(Y.T)
    out = np.zeros(len(Y))
    for k in range(len(Y)):
        X = design(Xobs[k], cov, rel=Wn @ Xobs[k])
        out[k] = pg.fit_many(Y[k], X, grid, Yt=Yt[:, k:k + 1])["beta"][2, 0]
    return out


def e1_boot_p(pg, y, x, cov, Wn, rng, nb=NB):
    """One-sided P of b_rel > observed under the fitted no-lag (Q1) model."""
    Xq, fq = q1_fit(pg, y, x, cov)
    Xe, b_obs, _ = e1_fit(pg, y, x, cov, Wn)
    Y = (Xq @ fq["beta"])[:, None] + pg.draw(fq["lam"], fq["s2"], nb, rng)
    b = pg.fit_many(Y, Xe, GRID05)["beta"][2]
    return b_obs, (1 + (b >= b_obs).sum()) / (nb + 1)


def e1_boot_p_many(pg, Y, Xobs, cov, Wn, rng, nb=NB):
    out = np.zeros((len(Y), 2))
    for k in range(len(Y)):
        out[k] = e1_boot_p(pg, Y[k], Xobs[k], cov, Wn, rng, nb)
    return out


def e2_many(S, Y, Xobs, cov, tag):
    path = os.path.join(D, f"G_e2cache_{tag}.npz")
    if os.path.exists(path):
        z = np.load(path)
        if z["Y"].shape == Y.shape and np.allclose(z["Y"], Y) and np.allclose(z["X"], Xobs):
            return pd.DataFrame({k: z[k] for k in ["half", "lo", "hi", "b", "v", "cens_lo", "cens_hi", "loglik"]})
    log(f"E2 on {len(Y)} data sets ({tag})")
    res = O.profile_many(S, Y, Xobs, cov, log_every=10)
    df = pd.DataFrame([{k: r[k] for k in ["half", "lo", "hi", "b", "v", "cens_lo", "cens_hi", "loglik"]}
                       for r in res])
    np.savez(path, Y=Y, X=Xobs, **{k: df[k].values for k in df.columns})
    return df


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(p) - r) * p[i])
        adj[i] = min(run, 1.0)
    return adj


# ------------------------------------------------------------------ stages
def stage_explore():
    df, S, scale, x, cov, labels = load("exploratory")
    pg = Pagel(S)
    rows = []
    for s in SIGS:
        y = zs(df[s].values)
        _, f = q1_fit(pg, y, x, cov)
        rows.append(dict(sig=s, n=len(y), b0=f["beta"][0], b_ogt=f["beta"][1], b_gc=f["beta"][2],
                         b_logn=f["beta"][3], lam=f["lam"], s2=f["s2"]))
    e2 = O.profile_many(S, np.stack([zs(df[s].values) for s in SIGS]), np.tile(x, (5, 1)), cov)
    for r, e in zip(rows, e2):
        r.update(e2_b=e["b"], e2_v=e["v"], e2_half=e["half"], e2_lo=e["lo"], e2_hi=e["hi"])
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(D, "G_explore.csv"), index=False, float_format="%.6g")
    log(out.to_string(index=False))


def rep_params():
    e = pd.read_csv(os.path.join(D, "G_explore.csv"))
    return dict(beta=np.array([e.b0.median(), e.b_ogt.median(), e.b_gc.median(), e.b_logn.median()]),
                lam=float(e.lam.median()), s2=float(e.s2.median()), b=float(e.e2_b.median()),
                v=float(e.e2_v.median()))


def stage_calib(m=200, setname="confirmatory", tag="calib"):
    """Smoke test: stage_calib(5, "exploratory", "smoke") writes nothing but logs (files get a _smoke suffix)."""
    df, S, scale, x, cov, labels = load(setname)
    hs = h_star(S)
    log(f"u = {scale:.6g} substitutions/site; h* = {hs:.5g} u")
    pg = Pagel(S)
    Wn = neighbour_matrix(setname, labels, S)
    x0, sx2 = O.bm_fit(x, O.linalg.cho_factor(S, lower=True))
    rp = rep_params()
    log(f"representative: {rp}; OGT/10 Brownian x0 {x0:.4g} sx2 {sx2:.4g}")
    groups = {}

    # 1. E2 self-test (seed 2)
    rng = np.random.default_rng(2)
    for f in [0.5, 1, 4]:
        X_, Y_ = O.simulate(S, f * hs, rp["b"], sx2, rp["v"], x0=x0, nsim=m, rng=rng)
        groups[f"self_{f}"] = (Y_, X_)
    # 2. representative null and misspecification sets (seed 3)
    rng = np.random.default_rng(3)
    for k, v in null_sets(pg, x, cov, rp["beta"], rp["lam"], rp["s2"], setname, labels, scale,
                          sx2, x0, m, rng, NULL_ALL).items():
        groups[f"null_{k}"] = v
    # 3. Q2 power (seed 6, stream 1): lag at h*, 2h*, 4h*, lineage OGT error 4 C
    rng = np.random.default_rng([6, 1])
    for f in [1, 2, 4]:
        X_, Y_ = O.simulate(S, f * hs, rp["b"], sx2, rp["v"], x0=x0, nsim=m, rng=rng)
        groups[f"pow_{f}"] = (Y_, X_ + ogt_error(pg, 4, "lin", m, rng))
    # 4. placebo (seed 4): no OGT or covariate effect, lambda = median exploratory lambda
    rng = np.random.default_rng(4)
    zero = np.zeros(4)
    Yp = pg.draw(rp["lam"], 1.0, m, rng).T
    groups["plac"] = (Yp, np.tile(x, (m, 1)))
    for k, v in null_sets(pg, x, cov, zero, rp["lam"], 1.0, setname, labels, scale, sx2, x0, m,
                          rng, ["lin_4", "d"]).items():
        groups[f"placnull_{k}"] = v

    names = list(groups)
    Yall = np.concatenate([groups[g][0] for g in names])
    Xall = np.concatenate([groups[g][1] for g in names])
    e2 = e2_many(S, Yall, Xall, cov, tag)
    e2["group"] = np.repeat(names, [len(groups[g][0]) for g in names])

    # E1 point estimates everywhere; bootstrap P where a decision needs it (seed 5 stream 1)
    rng = np.random.default_rng([5, 1])
    e1 = {}
    for g in names:
        Y_, X_ = groups[g]
        if g.startswith(("null_", "pow_", "plac")):
            e1[g] = e1_boot_p_many(pg, Y_, X_, cov, Wn, rng)
        else:
            e1[g] = np.column_stack([e1_point_many(pg, Y_, X_, cov, Wn), np.full(len(Y_), np.nan)])
        log(f"E1 done: {g}")

    # self-test table
    st = []
    for f in [0.5, 1, 4]:
        r = e2[e2.group == f"self_{f}"]
        tr = f * hs
        st.append(dict(true_half_u=tr, factor_of_hstar=f, coverage=((r.lo <= tr) & (r.hi >= tr)).mean(),
                       median_est=r.half.median(), median_ratio=r.half.median() / tr,
                       cens_lo=r.cens_lo.mean(), cens_hi=r.cens_hi.mean(),
                       e1_brel_mean=e1[f"self_{f}"][:, 0].mean()))
    st = pd.DataFrame(st)
    st["pass"] = (st.coverage >= 0.88) & (st.median_ratio.between(1 / 1.5, 1.5))
    st.to_csv(os.path.join(D, f"G_selftest{'' if tag == 'calib' else '_' + tag}.csv"), index=False, float_format="%.5g")
    log(st.to_string(index=False))
    e2_ok = bool(st["pass"].all())

    # null table (representative parameters)
    nr = []
    thr = {}
    for k in NULL_ALL:
        g = f"null_{k}"
        r = e2[e2.group == g]
        b = e1[g]
        thr[k] = (np.percentile(b[:, 0], 95), np.percentile(r.half, 95))
        nr.append(dict(set=k, e1_brel_mean=b[:, 0].mean(), e1_brel_q95=thr[k][0],
                       e1_falselag_p05=(b[:, 1] <= 0.05).mean(), e2_half_median=r.half.median(),
                       e2_half_q95=thr[k][1], e2_falselag=(r.lo > hs).mean()))
    nr = pd.DataFrame(nr)
    nr.to_csv(os.path.join(D, f"G_nulls_rep{'' if tag == 'calib' else '_' + tag}.csv"), index=False, float_format="%.5g")
    log(nr.to_string(index=False))

    def q2_rule(g, alpha, b95, h95c, h95d):
        r = e2[e2.group == g].reset_index(drop=True)
        b = e1[g]
        i = (b[:, 1] <= alpha)
        ii = b[:, 0] > b95
        iii = (r.lo > hs).values if e2_ok else np.ones(len(r), bool)
        iv = ((r.half > h95c) & (r.half > h95d)).values if e2_ok else np.ones(len(r), bool)
        return i, ii, iii, iv

    pw = []
    for f in [1, 2, 4]:
        for a in [0.05, 0.005]:
            i, ii, iii, iv = q2_rule(f"pow_{f}", a, thr["lin_4"][0], thr["lin_4"][1], thr["d"][1])
            pw.append(dict(question="Q2", effect=f"half-life {f} h*", alpha=a, power=(i & ii & iii & iv).mean(),
                           e1_only=(i & ii).mean(), e2_only=(iii & iv).mean()))
    # Q1 power (seed 6 stream 0): bootstrap interval excludes 0 upward and P <= alpha
    rng = np.random.default_rng([6, 0])
    for sl in [0.05, 0.1, 0.2]:
        beta = rp["beta"].copy()
        beta[1] = sl
        Y_ = (design(x, cov) @ beta)[None, :] + pg.draw(rp["lam"], rp["s2"], m, rng).T
        res = []
        for k in range(m):
            X_, fq = q1_fit(pg, Y_[k], x, cov)
            res.append(q1_boot(pg, X_, fq, rng))
        res = np.array(res)
        for a in [0.05, 0.005]:
            pw.append(dict(question="Q1", effect=f"slope {sl} SD per 10 C", alpha=a,
                           power=((res[:, 0] > 0) & (res[:, 2] <= a)).mean(), e1_only=np.nan, e2_only=np.nan))
        log(f"Q1 power slope {sl} done")
    pw = pd.DataFrame(pw)
    pw.to_csv(os.path.join(D, f"G_power{'' if tag == 'calib' else '_' + tag}.csv"), index=False, float_format="%.4g")
    log(pw.to_string(index=False))

    # placebo
    rng = np.random.default_rng([4, 1])
    q1fp = []
    for k in range(m):
        X_, fq = q1_fit(pg, Yp[k], x, cov)
        lo, hi, _ = q1_boot(pg, X_, fq, rng)
        q1fp.append((lo > 0) or (hi < 0))
    pb95 = np.percentile(e1["placnull_lin_4"][:, 0], 95)
    ph95c = np.percentile(e2[e2.group == "placnull_lin_4"].half, 95)
    ph95d = np.percentile(e2[e2.group == "placnull_d"].half, 95)
    i, ii, iii, iv = q2_rule("plac", 0.05, pb95, ph95c, ph95d)
    pl = pd.DataFrame([dict(question="Q1", false_positive=np.mean(q1fp)),
                       dict(question="Q2", false_positive=(i & ii & iii & iv).mean()),
                       dict(question="Q2 E1 part (i)", false_positive=i.mean()),
                       dict(question="Q2 E2 part (iii)", false_positive=iii.mean())])
    pl["lambda"] = rp["lam"]
    pl.to_csv(os.path.join(D, f"G_placebo{'' if tag == 'calib' else '_' + tag}.csv"), index=False, float_format="%.4g")
    log(pl.to_string(index=False))
    log(f"E2 self-test {'PASSED' if e2_ok else 'FAILED: Q2 rests on E1 alone (single estimator)'}")


def stage_primary(m=200):
    """Confirmatory run. Refuses to start unless the calib outputs exist (they must be committed first)."""
    for f in ["G_selftest.csv", "G_power.csv", "G_placebo.csv", "G_nulls_rep.csv"]:
        if not os.path.exists(os.path.join(D, f)):
            raise SystemExit(f"missing {f}: run and commit calib first")
    st = pd.read_csv(os.path.join(D, "G_selftest.csv"))
    e2_ok = bool(st["pass"].all())
    df, S, scale, x, cov, labels = load("confirmatory")
    hs = h_star(S)
    pg = Pagel(S)
    Wn = neighbour_matrix("confirmatory", labels, S)
    x0, sx2 = O.bm_fit(x, O.linalg.cho_factor(S, lower=True))
    ys = {s: zs(df[s].values) for s in SIGS}
    pd.DataFrame(np.corrcoef(np.stack([ys[s] for s in SIGS])), index=SIGS, columns=SIGS).to_csv(
        os.path.join(D, "G_sigcorr.csv"), float_format="%.4f")

    # ---- Q1
    rng = np.random.default_rng(1)
    q1, fits = [], {}
    for s in SIGS:
        y = ys[s]
        X, f = q1_fit(pg, y, x, cov)
        lo, hi, p = q1_boot(pg, X, f, rng)
        Xn, fn = q1_fit(pg, y, x, cov, gc=False)
        lon, hin, pn = q1_boot(pg, Xn, fn, rng)
        _, fo = q1_fit(pg, y, x, cov, grid=[0.0])
        tq = stats.t.ppf(0.975, len(y) - 4)
        olo, ohi = fo["beta"][1] - tq * fo["se"][1], fo["beta"][1] + tq * fo["se"][1]
        fits[s] = f
        q1.append(dict(sig=s, n=len(y), slope=f["beta"][1], lo=lo, hi=hi, p_boot=p, lam=f["lam"],
                       slope_nogc=fn["beta"][1], lo_nogc=lon, hi_nogc=hin, lam_nogc=fn["lam"],
                       slope_ols=fo["beta"][1], lo_ols=olo, hi_ols=ohi,
                       retention=(f["beta"][1] / fo["beta"][1]) if (olo > 0 or ohi < 0) else np.nan))
        log(f"Q1 {s}: slope {f['beta'][1]:.4f} [{lo:.4f}, {hi:.4f}] lambda {f['lam']}")
    q1 = pd.DataFrame(q1)

    # ---- Q1 leave-outs (point estimates)
    lo_rows = []
    phy = df.phylum.value_counts()
    fam_hot = df[df.ogt >= 50].family.value_counts()
    units = [("phylum", k) for k in phy[phy >= 0.05 * len(df)].index] + \
            [("family", k) for k in fam_hot[fam_hot >= 10].index]
    for kind, k in units:
        keep = (df[kind] != k).values
        Ss = S[np.ix_(keep, keep)]
        pgs = Pagel(Ss)
        z = lambda v: (v - v.mean()) / v.std(ddof=1)  # noqa: E731
        covs = np.column_stack([z(cov[keep, 0]), z(cov[keep, 1])])
        for s in SIGS:
            _, f = q1_fit(pgs, ys[s][keep], x[keep], covs)   # full-set z-scale (review fix 2026-12-04)
            lo_rows.append(dict(sig=s, left_out=f"{kind}:{k}", n=int(keep.sum()), slope=f["beta"][1]))
        log(f"leave-out {kind} {k} done")
    lo_df = pd.DataFrame(lo_rows)
    lo_df.to_csv(os.path.join(D, "G_leaveout.csv"), index=False, float_format="%.5g")

    # ---- Q2: E1 observed with bootstrap P (seed 5), E2 observed, per-signature null sets (seed 7)
    rng5 = np.random.default_rng(5)
    rng7 = np.random.default_rng(7)
    groups, e1obs, e1null = {}, {}, {}
    for s in SIGS:
        f = fits[s]
        e1obs[s] = e1_boot_p(pg, ys[s], x, cov, Wn, rng5)
        ns = null_sets(pg, x, cov, f["beta"], f["lam"], f["s2"], "confirmatory", labels, scale, sx2, x0,
                       m, rng7, NULL_ALL)
        for k, (Y_, X_) in ns.items():
            e1null[(s, k)] = e1_point_many(pg, Y_, X_, cov, Wn, grid=GRID01)
            if k in ("lin_4", "d"):
                groups[f"{s}|{k}"] = (Y_, X_)
        log(f"E1 {s}: b_rel {e1obs[s][0]:.4f}, one-sided P {e1obs[s][1]:.4f}")
    names = [f"obs|{s}" for s in SIGS] + list(groups)
    Yall = np.concatenate([ys[s][None, :] for s in SIGS] + [groups[g][0] for g in groups])
    Xall = np.concatenate([x[None, :] for s in SIGS] + [groups[g][1] for g in groups])
    e2 = e2_many(S, Yall, Xall, cov, "primary")
    e2["group"] = np.repeat(names, [1] * len(SIGS) + [len(groups[g][0]) for g in groups])

    q2 = []
    for s in SIGS:
        o = e2[e2.group == f"obs|{s}"].iloc[0]
        b95 = np.percentile(e1null[(s, "lin_4")], 95)
        h95c = np.percentile(e2[e2.group == f"{s}|lin_4"].half, 95)
        h95d = np.percentile(e2[e2.group == f"{s}|d"].half, 95)
        # break-even: OGT error SD where the null 95th percentile of b_rel reaches the observed b_rel
        sd = np.array([0, 2, 4, 6])
        q95 = np.array([np.percentile(e1null[(s, k)], 95) for k in ["a", "lin_2", "lin_4", "lin_6"]])
        q95m = np.maximum.accumulate(q95)          # Monte Carlo noise can break monotonicity
        if e1obs[s][0] <= q95m[0]:
            be, be_flag = np.nan, "not exceeded even with no error"
        elif e1obs[s][0] > q95m[-1]:
            be, be_flag = np.nan, "> 6 C (censored)"
        else:
            be, be_flag = float(np.interp(e1obs[s][0], q95m, sd)), "interpolated"
        q2.append(dict(sig=s, b_rel=e1obs[s][0], p_e1=e1obs[s][1], b_rel_null95_lin4=b95,
                       half=o.half, half_lo=o.lo, half_hi=o.hi, cens_lo=o.cens_lo, cens_hi=o.cens_hi,
                       e2_b=o.b, half_null95_lin4=h95c, half_null95_d=h95d, breakeven_sd=be,
                       breakeven_flag=be_flag,
                       **{f"b_rel_null95_{k}": np.percentile(e1null[(s, k)], 95) for k in NULL_ALL}))
    q2 = pd.DataFrame(q2)

    # ---- Holm over 10 tests and the rules
    adj = holm(np.concatenate([q1.p_boot.values, q2.p_e1.values]))
    q1["p_holm"], q2["p_holm"] = adj[:5], adj[5:]
    lo_min = lo_df.merge(q1[["sig", "slope"]], on="sig", suffixes=("", "_full"))
    lo_ok = lo_min.groupby("sig").apply(
        lambda g: bool(((np.sign(g.slope) == np.sign(g.slope_full)) & (g.slope / g.slope_full >= 0.5)).all()),
        include_groups=False)
    q1["i"] = q1.lo > 0
    q1["ii"] = q1.p_holm <= 0.05
    q1["iii"] = (np.sign(q1.slope_nogc) == np.sign(q1.slope)) & ((q1.lo_nogc > 0) | (q1.hi_nogc < 0))
    q1["iv"] = q1.sig.map(lo_ok)
    q1["survives"] = q1[["i", "ii", "iii", "iv"]].all(axis=1)
    q2["i"] = (q2.b_rel > 0) & (q2.p_holm <= 0.05)
    q2["ii"] = q2.b_rel > q2.b_rel_null95_lin4
    q2["iii"] = (q2.half_lo > hs) if e2_ok else True
    q2["iv"] = ((q2.half > q2.half_null95_lin4) & (q2.half > q2.half_null95_d)) if e2_ok else True
    q2["lags"] = q2[["i", "ii", "iii", "iv"]].all(axis=1)
    q2["e2_status"] = "passed self-test" if e2_ok else "failed self-test (single estimator)"
    q1.to_csv(os.path.join(D, "G_primary_q1.csv"), index=False, float_format="%.5g")
    q2.to_csv(os.path.join(D, "G_primary_q2.csv"), index=False, float_format="%.5g")
    log(f"u = {scale:.6g}; h* = {hs:.5g} u")
    log(q1.to_string(index=False))
    log(q2.to_string(index=False))


def stage_test():
    import tree as T
    rng = np.random.default_rng(0)
    S = O.random_tree_S(200, rng)
    pg = Pagel(S)
    x = rng.normal(size=200)
    cov = rng.normal(size=(200, 2))
    y = 0.3 * x + pg.draw(0.7, 1.0, 1, rng)[:, 0]
    X, f = q1_fit(pg, y, x, cov)
    est, se, lam = T.pgls(y, X, T.to_correlation(S), lambdas=GRID01)
    log(f"Pagel vs tree.pgls: slope {f['beta'][1]:.10f} vs {est:.10f}; se {f['se'][1]:.8f} vs {se:.8f}; "
        f"lambda {f['lam']} vs {lam}")
    assert abs(f["beta"][1] - est) < 1e-8 and abs(f["se"][1] - se) < 1e-8 and f["lam"] == lam
    # holm
    assert np.allclose(holm([0.01, 0.04, 0.03, 0.2]), [0.04, 0.09, 0.09, 0.2])
    log("Holm OK")


if __name__ == "__main__":
    st = sys.argv[1]
    if st == "smoke":
        stage_calib(5, "exploratory", "smoke")
    else:
        {"explore": stage_explore, "calib": stage_calib, "primary": stage_primary, "test": stage_test}[st]()
