"""Which heat-adaptation signatures survive once shared ancestry is controlled?

Usage:  ../.venv/bin/python signatures.py

Steps
1. For every protein in data/pilot_<gene>.csv (11 families), compute 17 signatures from its
   AlphaFold model, using residues with pLDDT >= MIN_PLDDT (same QC as pilot.py).
   Sequence: 11 composition signatures. Structure: 6 structural signatures.
   Output: data/signatures.csv (one row per protein).
2. Within each family, z-score each signature. Slopes are then SD per 10 C of growth
   temperature. Four levels per signature and family, each with a 2000-draw bootstrap CI:
     L1 naive   all prokaryotes, no length filter, simple slope on T
     L2 bac     Bacteria, length filter (+-15% of family median), simple slope on T
     L3 phylum  as L2, within-phylum fixed effects, controlling ln(n)
     L4 family  as L2, within-taxonomic-family fixed effects, controlling ln(n)
3. Pool across 11 families and across the 8 non-hinge families (DerSimonian-Laird point,
   Hartung-Knapp CI, I2) and assign a verdict from the pooled 11-family numbers.
   Outputs: data/signatures_families.csv, data/signatures_summary.csv,
            figures/signatures_audit.png

Reuses analyze.load/SEED/N_BOOT, pilot.MIN_PLDDT/AF_DIR/gnm, features.read_structure/
salt_bridges/hbond_count, short.LEN_TOL/MIN_GROUP, pooled.pool. No existing script is edited.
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
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial.distance import pdist, squareform

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import features as F  # noqa: E402
import pilot as P  # noqa: E402
import pooled as PL  # noqa: E402
import short as S  # noqa: E402

DATA_DIR = os.path.join(HERE, "data")
GENES = ["tpiA", "adk", "gmk", "cmk", "rnhA", "efp", "frr", "pth", "pgk", "ndk", "ppa"]
HINGE = ["adk", "pgk", "frr"]
NON_HINGE = [g for g in GENES if g not in HINGE]
MIN_PLDDT = P.MIN_PLDDT          # 70, as in pilot.py
MIN_KEPT_FRAC = 0.8              # pilot.py QC
MIN_KEPT_N = 50
RCO_CUTOFF = 8.0                 # angstroms, C-alpha pairs for relative contact order
LEVELS = ["L1", "L2", "L3", "L4"]
LEVEL_NAMES = {"L1": "naive (all prokaryotes, no length filter, simple slope)",
               "L2": "Bacteria, length filter, simple slope",
               "L3": "Bacteria, length filter, within phylum, ln(n)",
               "L4": "Bacteria, length filter, within family, ln(n)"}
SEQ_SIGS = ["frac_charged", "ek_qh", "ivywrel", "cvp_bias", "frac_aromatic", "frac_gly",
            "frac_pro", "arg_ratio", "frac_thermolabile", "frac_ala", "frac_hydrophobic"]
STRUCT_SIGS = ["salt_bridges_per100", "hbonds_per100", "contacts_per_res", "rg_over_n13",
               "rel_contact_order", "apolar_sasa_frac"]
SIGS = SEQ_SIGS + STRUCT_SIGS
SIG_DESC = {
    "frac_charged": "charged fraction (DEKR)",
    "ek_qh": "(E+K+1)/(Q+H+1)",
    "ivywrel": "fraction IVYWREL",
    "cvp_bias": "charged minus polar fraction (NQST)",
    "frac_aromatic": "aromatic fraction (FWY)",
    "frac_gly": "glycine fraction",
    "frac_pro": "proline fraction",
    "arg_ratio": "Arg/(Arg+Lys)",
    "frac_thermolabile": "thermolabile fraction (NQCM)",
    "frac_ala": "alanine fraction",
    "frac_hydrophobic": "hydrophobic fraction (AVILMFW)",
    "salt_bridges_per100": "salt bridges per 100 residues",
    "hbonds_per100": "hydrogen bonds per 100 residues (crude)",
    "contacts_per_res": "C-alpha contacts per residue (7.3 A)",
    "rg_over_n13": "Rg / n^(1/3)",
    "rel_contact_order": "relative contact order (mean |i-j| of CA pairs < 8 A, / n)",
    "apolar_sasa_frac": "apolar fraction of SASA (carbon atoms)",
}
THREE_TO_ONE = F.THREE_TO_ONE
_PARSER = PDBParser(QUIET=True)


# ----------------------------------------------------------------------------- per protein

def sequence_features(seq):
    """Eleven composition signatures from the kept-residue one-letter sequence."""
    n = len(seq)
    c = {a: seq.count(a) for a in "ACDEFGHIKLMNPQRSTVWY"}
    frac = lambda letters: sum(c[a] for a in letters) / n
    frac_charged = frac("DEKR")
    frac_polar = frac("NQST")
    return dict(frac_charged=frac_charged,
                ek_qh=(c["E"] + c["K"] + 1) / (c["Q"] + c["H"] + 1),
                ivywrel=frac("IVYWREL"),
                cvp_bias=frac_charged - frac_polar,
                frac_aromatic=frac("FWY"),
                frac_gly=frac("G"),
                frac_pro=frac("P"),
                arg_ratio=c["R"] / (c["R"] + c["K"]) if (c["R"] + c["K"]) else np.nan,
                frac_thermolabile=frac("NQCM"),
                frac_ala=frac("A"),
                frac_hydrophobic=frac("AVILMFW"))


def structure_features(path):
    """Six structural signatures on the kept (pLDDT >= MIN_PLDDT) residues.

    Returns (dict, None) on success or (None, reason) when the protein fails QC.
    """
    atoms = F.read_structure(path)
    is_ca = atoms["name"] == "CA"
    pl = atoms["plddt"][is_ca]
    keep_res = pl >= MIN_PLDDT
    if keep_res.mean() < MIN_KEPT_FRAC or keep_res.sum() < MIN_KEPT_N:
        return None, "qc"
    kept = atoms["resnum"][is_ca][keep_res]
    mask = np.isin(atoms["resnum"], kept)
    a = {k: v[mask] for k, v in atoms.items()}
    ca_mask = a["name"] == "CA"
    ca, ca_res, ca_name = a["xyz"][ca_mask], a["resnum"][ca_mask], a["resname"][ca_mask]
    n = len(ca)
    msf, deg = P.gnm(ca)                             # pilot.py Gaussian network, cutoff 7.3 A
    if msf is None:
        return None, "gnm"
    n_sb, _ = F.salt_bridges(a)
    hb = F.hbond_count(a)
    c = ca - ca.mean(0)
    rg = np.sqrt((c ** 2).sum(1).mean())
    D = squareform(pdist(ca))
    i, j = np.where(np.triu(D < RCO_CUTOFF, k=1))
    rco = np.abs(ca_res[i] - ca_res[j]).mean() / n if len(i) else np.nan
    seq = "".join(THREE_TO_ONE.get(r, "X") for r in ca_name)
    out = dict(salt_bridges_per100=100.0 * n_sb / n,
               hbonds_per100=100.0 * hb / n,
               contacts_per_res=float(deg.mean()),
               rg_over_n13=rg / n ** (1 / 3),
               rel_contact_order=rco)
    return dict(n_kept=n, seq=seq, **out), None


def apolar_sasa_fraction(path):
    """Fraction of solvent-accessible surface on carbon atoms (Shrake-Rupley, atom level).

    Residues that fail the pLDDT threshold are removed first, so the surface is that of
    the kept model only.
    """
    model = _PARSER.get_structure("m", path)[0]
    for chain in model:
        for res in list(chain):
            if "CA" not in res or res["CA"].bfactor < MIN_PLDDT:
                chain.detach_child(res.id)
    ShrakeRupley().compute(model, level="A")
    total = apolar = 0.0
    for atom in model.get_atoms():
        total += atom.sasa
        if atom.element == "C":
            apolar += atom.sasa
    return apolar / total


def build_signature_table():
    """One row per protein across the 11 families, with failures tallied."""
    rows, log = [], {g: dict(missing=0, qc=0, gnm=0, error=0, n_mismatch=0) for g in GENES}
    errors = {}
    for gene in GENES:
        df, _ = A.load(gene, DATA_DIR)
        for _, r in df.iterrows():
            path = os.path.join(P.AF_DIR, f"{r.acc}.pdb")
            if not os.path.exists(path):
                log[gene]["missing"] += 1
                continue
            try:
                feats, why = structure_features(path)
                if feats is None:
                    log[gene][why] += 1
                    continue
                seqf = sequence_features(feats.pop("seq"))
                sasa = apolar_sasa_fraction(path)
            except Exception as exc:   # record, never silently drop
                log[gene]["error"] += 1
                errors.setdefault(type(exc).__name__, 0)
                errors[type(exc).__name__] += 1
                continue
            n_kept = feats.pop("n_kept")
            if n_kept != int(r.n):
                log[gene]["n_mismatch"] += 1
            row = dict(gene=gene, acc=r.acc, ogt=r.ogt, domain=r.domain, phylum=r.phylum,
                       family=r.family, n=n_kept)
            row.update(seqf)
            row.update(feats)
            row["apolar_sasa_frac"] = sasa
            rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(DATA_DIR, "signatures.csv"), index=False, float_format="%.6g")
    return out, log, errors


# ------------------------------------------------------------------------- statistics

def _demean(v, g, G):
    """Subtract each group's mean (group codes g in 0..G-1). Groups absent from g are ignored."""
    cnt = np.bincount(g, minlength=G)
    s = np.bincount(g, weights=v, minlength=G)
    mean = np.where(cnt > 0, s / np.maximum(cnt, 1), 0.0)
    return v - mean[g]


def slope_stat(y, x, lN, codes, G):
    """Returns stat(idx): slope of y on x for the rows idx.

    codes is None: simple OLS slope with an intercept, no covariate.
    codes given:   within-group fixed effects, ln(n) as covariate (no intercept after demeaning).
    """
    def stat(idx):
        yi, xi = y[idx], x[idx]
        if codes is None:
            xc = xi - xi.mean()
            sxx = xc @ xc
            return (xc @ (yi - yi.mean())) / sxx if sxx > 1e-12 else np.nan
        gi = codes[idx]
        X = np.column_stack([_demean(xi, gi, G), _demean(lN[idx], gi, G)])
        if np.linalg.matrix_rank(X) < 2:
            return np.nan
        return np.linalg.lstsq(X, _demean(yi, gi, G), rcond=None)[0][0]
    return stat


def bootstrap_draws(stat, n):
    """Estimate on the full sample and the bootstrap draws (same generator as analyze.bootstrap)."""
    est = stat(np.arange(n))
    rng = np.random.default_rng(A.SEED)
    raw = np.array([stat(rng.integers(0, n, n)) for _ in range(A.N_BOOT)])
    draws = raw[np.isfinite(raw)]
    if not np.isfinite(est) or len(draws) < 0.9 * A.N_BOOT:
        return est, np.nan, np.nan, np.nan, draws
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return est, lo, hi, np.std(draws, ddof=1), draws


def family_fit(sig_df, sig, level, ref_n):
    """Fit one level. sig_df holds all proteins of one family (already z-scored by caller)."""
    rel = (sig_df.n - ref_n).abs() / ref_n
    if level == "L1":
        sub = sig_df
        codes, G, groups = None, 0, None
    else:
        sub = sig_df[sig_df.domain == "Bacteria"]
        sub = sub[rel.loc[sub.index] <= S.LEN_TOL]
        if level == "L2":
            codes, G, groups = None, 0, None
        else:
            col = "phylum" if level == "L3" else "family"
            sub = sub[sub[col].notna()]
            counts = sub[col].value_counts()
            sub = sub[sub[col].map(counts) >= S.MIN_GROUP]
            groups = sub[col].values
            uniq, codes = np.unique(groups, return_inverse=True)
            G = len(uniq)
    y = sub["z_" + sig].values.astype(float)
    x = sub.T10.values.astype(float)
    lN = np.log(sub.n.values.astype(float))
    n = len(sub)
    ok = {"n": n, "n_groups": (len(np.unique(groups)) if groups is not None else np.nan)}
    if n < 4:
        return dict(ok, est=np.nan, lo=np.nan, hi=np.nan, se=np.nan)
    stat = slope_stat(y, x, lN, codes, G)
    est, lo, hi, se, _ = bootstrap_draws(stat, n)
    return dict(ok, est=est, lo=lo, hi=hi, se=se)


def pool_row(est_list, se_list):
    """DerSimonian-Laird point, Hartung-Knapp CI and I2 (pooled.pool)."""
    est, se = np.asarray(est_list, float), np.asarray(se_list, float)
    keep = np.isfinite(est) & np.isfinite(se) & (se > 0)
    if keep.sum() < 2:
        return dict(k=int(keep.sum()), mu=np.nan, lo=np.nan, hi=np.nan, I2=np.nan)
    p = PL.pool(est[keep], se[keep])
    return dict(k=p["k"], mu=p["mu"], lo=p["lo_hk"], hi=p["hi_hk"], I2=p["I2"])


def verdict(l1, l3):
    """Verdict from pooled 11-family L1 and L3 numbers (HK CI)."""
    def excl(r):
        return np.isfinite(r["lo"]) and np.isfinite(r["hi"]) and (r["lo"] > 0 or r["hi"] < 0)
    if not excl(l1):
        note = "; L3 CI excludes 0 anyway" if excl(l3) else ""
        return "NO NAIVE SIGNAL" + note
    if not excl(l3):
        return "VANISHES"
    if np.sign(l3["mu"]) != np.sign(l1["mu"]):
        return "REVERSES"
    return "SURVIVES" if abs(l3["mu"]) >= 0.5 * abs(l1["mu"]) else "SHRINKS"


# ------------------------------------------------------------------------------ main

def run_analysis(sigtab):
    """Fit every signature x family x level; returns long table of family fits."""
    rows = []
    ref_n_by_gene = {}
    for gene in GENES:
        pilot_df, _ = A.load(gene, DATA_DIR)
        pilot_bac = pilot_df[pilot_df.domain == "Bacteria"]
        ref_n_by_gene[gene] = pilot_bac.n.median()       # same reference as short.py
    for gene in GENES:
        fam = sigtab[sigtab.gene == gene].reset_index(drop=True)
        fam["T10"] = fam.ogt / 10.0
        for sig in SIGS:
            # z-score within family over all proteins with a value for this signature
            finite = np.isfinite(fam[sig].values)
            z = np.full(len(fam), np.nan)
            z[finite] = (fam.loc[finite, sig] - fam.loc[finite, sig].mean()) / fam.loc[finite, sig].std(ddof=1)
            fam["z_" + sig] = z
            for level in LEVELS:
                sub = fam[np.isfinite(fam["z_" + sig].values)].reset_index(drop=True)
                ref = ref_n_by_gene[gene]
                res = family_fit(sub, sig, level, ref)
                rows.append(dict(gene=gene, signature=sig, level=level, **res))
    return pd.DataFrame(rows)


def main():
    sigtab, log, errors = build_signature_table()
    print(f"signature table: {len(sigtab)} proteins -> data/signatures.csv")
    for g in GENES:
        print(f"  {g}: {log[g]}")
    if errors:
        print("  feature errors by type:", errors)

    fits = run_analysis(sigtab)
    fits.to_csv(os.path.join(DATA_DIR, "signatures_families.csv"), index=False,
                float_format="%.5g")

    # pooled summary
    summ = []
    verdicts = {}
    pooled_store = {}
    for sig in SIGS:
        for level in LEVELS:
            s = fits[(fits.signature == sig) & (fits.level == level)]
            r11 = pool_row(s[s.gene.isin(GENES)].est, s[s.gene.isin(GENES)].se)
            s8 = s[s.gene.isin(NON_HINGE)]
            r8 = pool_row(s8.est, s8.se)
            same11 = int(((np.sign(s.est) == np.sign(r11["mu"])) & s.est.notna()).sum()) \
                if np.isfinite(r11["mu"]) else 0
            same8 = int(((np.sign(s8.est) == np.sign(r8["mu"])) & s8.est.notna()).sum()) \
                if np.isfinite(r8["mu"]) else 0
            n11 = int(s.est.notna().sum())
            n8 = int(s8.est.notna().sum())
            pooled_store[(sig, level)] = r11
            summ.append(dict(signature=sig, description=SIG_DESC[sig], level=level,
                             level_def=LEVEL_NAMES[level],
                             pooled11_est=r11["mu"], pooled11_lo=r11["lo"], pooled11_hi=r11["hi"],
                             pooled11_I2=r11["I2"], k11=n11, same_sign11=same11,
                             pooled8_est=r8["mu"], pooled8_lo=r8["lo"], pooled8_hi=r8["hi"],
                             pooled8_I2=r8["I2"], k8=n8, same_sign8=same8,
                             n_proteins_min=int(s.n.min()) if len(s) else np.nan,
                             n_proteins_max=int(s.n.max()) if len(s) else np.nan))
    summary = pd.DataFrame(summ)
    for sig in SIGS:
        verdicts[sig] = verdict(pooled_store[(sig, "L1")], pooled_store[(sig, "L3")])
    summary["verdict"] = summary.signature.map(verdicts)
    summary.to_csv(os.path.join(DATA_DIR, "signatures_summary.csv"), index=False,
                   float_format="%.4g")
    return sigtab, fits, summary, verdicts, pooled_store


def plot(summary, verdicts, path):
    """One row per signature, four points (L1 to L4) with HK 95% CI, sorted by L1 effect."""
    l1 = summary[summary.level == "L1"].set_index("signature").pooled11_est
    order = list(l1.sort_values(ascending=False).index)       # largest L1 at the top
    colours = {"L1": "#555555", "L2": "#2a78d6", "L3": "#eb6834", "L4": "#1a9850"}
    offsets = {"L1": 0.24, "L2": 0.08, "L3": -0.08, "L4": -0.24}
    fig, ax = plt.subplots(figsize=(11, 0.55 * len(order) + 2.2))
    for i, sig in enumerate(order):
        y0 = len(order) - 1 - i
        for lv in LEVELS:
            r = summary[(summary.signature == sig) & (summary.level == lv)].iloc[0]
            est, lo, hi = r.pooled11_est, r.pooled11_lo, r.pooled11_hi
            if np.isfinite(est) and np.isfinite(lo) and np.isfinite(hi):
                ax.errorbar(est, y0 + offsets[lv], xerr=[[est - lo], [hi - est]], fmt="o",
                            color=colours[lv], ecolor=colours[lv], capsize=2.5, ms=4.5,
                            lw=1.2, label=f"{lv}: {LEVEL_NAMES[lv].split(' (')[0]}" if i == 0 else None)
    ax.axvline(0, color="black", lw=1.0, ls="--")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{s}  [{verdicts[s]}]" for s in reversed(order)], fontsize=8)
    ax.set_ylim(-0.8, len(order) - 0.2)
    ax.set_xlabel("Pooled slope: SD of signature per 10 C growth temperature (11 families, HK 95% CI)")
    ax.set_title("Heat-adaptation signatures: naive vs ancestry-controlled slopes", fontsize=11)
    ax.legend(frameon=False, fontsize=8, loc="lower right", title="level")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    sigtab, fits, summary, verdicts, _ = main()
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    plot(summary, verdicts, os.path.join(HERE, "figures", "signatures_audit.png"))
    print("figure: figures/signatures_audit.png")
    pd.set_option("display.width", 250)
    print(summary[["signature", "level", "pooled11_est", "pooled11_lo", "pooled11_hi", "pooled11_I2",
                   "same_sign11", "k11", "pooled8_est", "pooled8_lo", "pooled8_hi",
                   "verdict"]].round(3).to_string(index=False))
