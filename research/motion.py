"""Test 1: are a protein's large-scale motions the same at every growth temperature?

Usage:  ../.venv/bin/python motion.py
Outputs: data/motion_summary.csv, figures/motion.png
(a) slow-mode profile similarity to family consensus vs ln(T_K)
(b) sequence chemistry vs ln(T_K)
(c) pooled random-effects (DerSimonian-Laird) across families.
Also exports build_family(), used by weakspots.py.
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
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import pilot as P  # noqa: E402
import short as S  # noqa: E402

DATA_DIR = os.path.join(HERE, "data")
GENES = ["tpiA", "adk", "gmk", "cmk", "rnhA", "efp", "frr", "pth", "pgk", "ndk", "ppa"]
HINGE = ["adk", "pgk", "frr"]
COVER = 0.8
N_SLOW = 3

_aligner = Align.PairwiseAligner()
_aligner.mode = "global"
_aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
_aligner.open_gap_score = -10
_aligner.extend_gap_score = -0.5


def read_seq_ca(path, min_plddt):
    """Kept-residue one-letter sequence, xyz and pLDDT mask from the PDB."""
    names = [seq1(l[17:20]) or "X" for l in open(path)
             if l.startswith("ATOM") and l[12:16].strip() == "CA"]
    xyz, pl = P.read_ca(path)
    keep = pl >= min_plddt
    seq = "".join(n for n, k in zip(names, keep) if k)
    return seq, xyz[keep]


def gnm_full(xyz):
    """GNM (same network as pilot.gnm): compliance, contacts, slow-mode profile."""
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    Adj = (d < P.CUTOFF) & (d > 0)
    K = np.diag(Adj.sum(1)) - Adj.astype(float)
    w, v = np.linalg.eigh(K)
    if (w < 1e-8).sum() != 1:
        return None
    comp = ((v[:, 1:] ** 2) / w[1:]).sum(1)
    slow = (v[:, 1:1 + N_SLOW] ** 2 / w[1:1 + N_SLOW]).sum(1)
    return comp, Adj.sum(1), slow / slow.sum()


def align_map(ref, seq):
    """Map each residue of seq to a reference index (-1 if unaligned); also % identity."""
    aln = _aligner.align(ref, seq)[0]
    m = np.full(len(seq), -1)
    match = pairs = 0
    for (r0, r1), (q0, q1) in zip(*aln.aligned):
        m[q0:q1] = np.arange(r0, r1)
        pairs += r1 - r0
        match += sum(a == b for a, b in zip(ref[r0:r1], seq[q0:q1]))
    return m, match / max(pairs, 1)


def build_family(gene):
    """Species table (Bacteria, length-filtered as in short.py) plus per-protein arrays."""
    df, _ = A.load(gene, DATA_DIR)
    bac = df[df.domain == "Bacteria"].copy().reset_index(drop=True)
    ref_n = bac.n.median()
    bac = bac[((bac.n - ref_n).abs() / ref_n) <= S.LEN_TOL].reset_index(drop=True)
    recs = []
    for _, r in bac.iterrows():
        path = os.path.join(P.AF_DIR, f"{r.acc}.pdb")
        seq, xyz = read_seq_ca(path, P.MIN_PLDDT)
        g = gnm_full(xyz)
        if g is None or len(seq) != r.n:
            continue
        recs.append(dict(acc=r.acc, seq=seq, comp=g[0], contacts=g[1], slow=g[2]))
    bac = bac[bac.acc.isin([x["acc"] for x in recs])].reset_index(drop=True)
    byacc = {x["acc"]: x for x in recs}
    # reference: E. coli K12 if present, else closest to median length
    k12 = bac[bac.organism.str.contains("Escherichia coli (strain K12)", regex=False)]
    if len(k12):
        ref_acc, ref_kind = k12.iloc[0].acc, "E. coli K12"
    else:
        ref_acc, ref_kind = bac.iloc[(bac.n - bac.n.median()).abs().argmin()].acc, "median-length"
    ref_seq = byacc[ref_acc]["seq"]
    idents, maps = [], []
    for a in bac.acc:
        m, idn = align_map(ref_seq, byacc[a]["seq"])
        byacc[a]["map"] = m
        idents.append(idn)
    bac["identity"] = idents
    bac["recs"] = [byacc[a] for a in bac.acc]
    return bac, ref_acc, ref_seq, ref_kind


def to_ref_matrix(bac, L, key, fn=lambda x: x):
    """Species x reference-position matrix (NaN where unaligned)."""
    M = np.full((len(bac), L), np.nan)
    for i, rec in enumerate(bac.recs):
        ok = rec["map"] >= 0
        M[i, rec["map"][ok]] = fn(rec[key])[ok]
    return M


def chemistry(seq):
    n = len(seq)
    c = lambda s: sum(seq.count(x) for x in s)
    qh = c("QH")
    return dict(charged=c("DEKR") / n, ek_qh=c("EK") / qh if qh else np.nan,
                gly=c("G") / n, pro=c("P") / n)


def fe_fit_multi(sub, y, covs, lT, groups_min=S.MIN_GROUP):
    """Within-phylum slope of y on ln(T_K) controlling covs (bootstrap CI, A conventions)."""
    G = sub.phylum.values
    counts = pd.Series(G).value_counts()
    ok = np.array([pd.notna(g) and counts.get(g, 0) >= groups_min for g in G]) & np.isfinite(y)
    if ok.sum() < 4:
        return dict(slope=np.nan, lo=np.nan, hi=np.nan, n=int(ok.sum()), n_groups=0)
    Gs, ys, ts = G[ok], y[ok], lT[ok]
    cs = [c[ok] for c in covs]

    def stat(i):
        g = Gs[i]
        dm = lambda v: A.demean_within(v[i], g)
        return A.ols(dm(ys), dm(ts), *[dm(c) for c in cs])[0]
    est, lo, hi = A.bootstrap(stat, int(ok.sum()))
    return dict(slope=est, lo=lo, hi=hi, n=int(ok.sum()), n_groups=len(set(Gs)))


def dersimonian_laird(est, lo, hi):
    est, lo, hi = map(np.asarray, (est, lo, hi))
    ok = np.isfinite(est) & np.isfinite(lo) & np.isfinite(hi) & (hi > lo)
    est, se = est[ok], (hi[ok] - lo[ok]) / (2 * 1.96)
    w = 1 / se ** 2
    fe = (w * est).sum() / w.sum()
    Q = (w * (est - fe) ** 2).sum()
    k = len(est)
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if k > 1 else 0.0
    ws = 1 / (se ** 2 + tau2)
    mu = (ws * est).sum() / ws.sum()
    sem = np.sqrt(1 / ws.sum())
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0.0
    return dict(slope=mu, lo=mu - 1.96 * sem, hi=mu + 1.96 * sem, tau2=tau2, I2=I2, k=k)


def main():
    rows, checks = [], []
    for gene in GENES:
        bac, ref_acc, ref_seq, ref_kind = build_family(gene)
        L = len(ref_seq)
        Sp = to_ref_matrix(bac, L, "slow")
        cover = np.isfinite(Sp).mean(0) >= COVER
        # leave-one-out consensus
        sims = []
        for i in range(len(bac)):
            others = np.delete(Sp, i, axis=0)
            cons = np.nanmedian(others, axis=0)
            sh = cover & np.isfinite(Sp[i]) & np.isfinite(cons)
            sims.append(np.corrcoef(Sp[i, sh], cons[sh])[0, 1] if sh.sum() >= 10 else np.nan)
        bac["sim"] = sims
        bac["z"] = np.arctanh(np.clip(bac.sim, -0.999, 0.999))
        chem = pd.DataFrame([chemistry(r["seq"]) for r in bac.recs])
        for c in chem:
            bac[c] = chem[c].values
        lT, lN, ident = np.log(bac.T_K.values), np.log(bac.n.values), bac.identity.values
        ref_row = bac[bac.acc == ref_acc].iloc[0]
        checks.append(f"{gene}: ref {ref_acc} ({ref_kind}, n={L}); species {len(bac)}; "
                      f"identity median {np.median(ident):.2f} (min {ident.min():.2f}, "
                      f"max {ident.max():.2f}); ref self-identity {ref_row.identity:.2f}; "
                      f"positions covered>=80%: {int(cover.sum())}/{L}; ref self-sim {ref_row.sim:.3f}")
        outs = {"similarity_z": bac.z.values, "charged": bac.charged.values,
                "ek_qh": bac.ek_qh.values, "gly": bac.gly.values, "pro": bac.pro.values}
        for name, y in outs.items():
            covs = [lN, ident] if name == "similarity_z" else [lN]
            f = fe_fit_multi(bac, y, covs, lT)
            rows.append(dict(gene=gene, outcome=name, N_species=len(bac), n_fit=f["n"],
                             n_phyla=f["n_groups"], slope=f["slope"], lo=f["lo"], hi=f["hi"],
                             median_similarity=float(np.nanmedian(bac.sim)) if name == "similarity_z" else np.nan,
                             median_identity=float(np.median(ident)), ref=ref_kind))
        print(checks[-1], flush=True)
    res = pd.DataFrame(rows)
    pooled = []
    for label, sel in [("all11", GENES), ("excl_hinge", [g for g in GENES if g not in HINGE])]:
        for name in res.outcome.unique():
            s = res[(res.outcome == name) & res.gene.isin(sel)]
            d = dersimonian_laird(s.slope, s.lo, s.hi)
            pooled.append(dict(gene=f"POOLED_{label}", outcome=name, slope=d["slope"], lo=d["lo"],
                               hi=d["hi"], N_species=d["k"], n_fit=np.nan, n_phyla=np.nan,
                               median_similarity=np.nan, median_identity=np.nan,
                               ref=f"tau2={d['tau2']:.3g} I2={d['I2']:.0f}%"))
    out = pd.concat([res, pd.DataFrame(pooled)], ignore_index=True)
    out.to_csv(os.path.join(DATA_DIR, "motion_summary.csv"), index=False, float_format="%.4g")

    # forest plots
    names = ["similarity_z", "charged", "ek_qh", "gly", "pro"]
    titles = ["Slow-motion similarity (Fisher z)", "Charged fraction (DEKR)", "(E+K)/(Q+H)",
              "Glycine fraction", "Proline fraction"]
    labs = GENES + ["POOLED_all11", "POOLED_excl_hinge"]
    fig, axes = plt.subplots(1, 5, figsize=(17, 5.5), sharey=True)
    for ax, nm, ti in zip(axes, names, titles):
        for j, g in enumerate(labs):
            r = out[(out.gene == g) & (out.outcome == nm)].iloc[0]
            y = len(labs) - 1 - j
            col = "black" if g.startswith("POOLED") else ("#eb6834" if g in HINGE else "#2a78d6")
            if np.isfinite(r.slope):
                ax.errorbar(r.slope, y, xerr=[[r.slope - r.lo], [r.hi - r.slope]],
                            fmt="D" if g.startswith("POOLED") else "o", color=col, capsize=3, ms=5)
        ax.axvline(0, color="grey", ls="--", lw=1)
        ax.set_title(ti, fontsize=10)
        ax.set_xlabel("slope per unit ln(T_K), within phylum")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[0].set_yticks(range(len(labs)))
    axes[0].set_yticklabels(list(reversed(labs)))
    fig.suptitle("Test 1: motion similarity and chemistry vs growth temperature (orange = hinge proteins)")
    fig.tight_layout()
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    fig.savefig(os.path.join(HERE, "figures", "motion.png"), dpi=150)
    plt.close(fig)

    pd.set_option("display.width", 250)
    for nm in names:
        s = out[out.outcome == nm]
        print(f"\n== {nm}")
        for _, r in s.iterrows():
            ms = f" medSim={r.median_similarity:.3f}" if np.isfinite(r.median_similarity) else ""
            print(f"{r.gene:<18} N={r.N_species:>4} slope {r.slope:+.4f} [{r.lo:+.4f},{r.hi:+.4f}]{ms}  {r.ref if r.gene.startswith('POOLED') else ''}")


if __name__ == "__main__":
    main()
