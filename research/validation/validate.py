"""Validation: does GNM flexibility computed on AlphaFold models match GNM on crystal structures?

Usage (from research/validation/):   ../../.venv/bin/python validate.py

Pipeline
  1. Candidates: proteins of five families (tpiA, adk, rnhA, pgk, ndk) from data/pilot_<gene>.csv whose
     AlphaFold model is already cached in data/af/. Families are interleaved round-robin.
  2. UniProt REST (one request at a time, 0.3 s pause): PDB cross-references with method X-ray.
     Entries are ranked by resolution, then by coverage of the UniProt sequence.
  3. Crystal chain = first chain letter listed in UniProt's mapping for that entry.
     Crystal and AlphaFold C-alpha residues are paired by local sequence alignment (BLOSUM62).
  4. On the common residues only (AlphaFold pLDDT >= 70, the same cut as pilot.py):
     mean GNM compliance (crystal and AlphaFold), per-residue profile correlation, C-alpha RMSD.
Outputs: validation_results.csv, validation.png, selection_log.csv (all in this folder).
"""
import json
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import requests
from scipy import stats
from Bio.Align import PairwiseAligner, substitution_matrices

HERE = os.path.dirname(os.path.abspath(__file__))
RESEARCH = os.path.dirname(HERE)
AF_DIR = os.path.join(RESEARCH, "data", "af")          # read only: AlphaFold models already cached
CACHE = os.path.join(HERE, "cache")
UNI_DIR = os.path.join(CACHE, "uniprot")
PDB_DIR = os.path.join(CACHE, "pdb")
for d in (UNI_DIR, PDB_DIR):
    os.makedirs(d, exist_ok=True)

# gnm() and the constants below are copied unchanged from ../pilot.py so both use the same model.
CUTOFF = 7.3       # angstroms
MIN_PLDDT = 70     # ignore residues AlphaFold is unsure about

FAMILIES = ["tpiA", "adk", "rnhA", "pgk", "ndk"]
TARGET = 40        # stop once this many pairs pass
MAX_QUERIES = 300  # hard cap on UniProt lookups
MAX_RES = 3.0      # angstrom, X-ray resolution cap
MIN_COV = 0.7      # crystal must cover at least this fraction of the UniProt sequence
MIN_COMMON = 50    # same minimum as pilot.py (residues kept after the pLDDT filter)
MIN_IDENT = 0.9    # identity over aligned residues (allows point mutants)
PAUSE = 0.3        # politeness pause after every request

S = requests.Session()
S.headers["User-Agent"] = "gnm-af-validation (python-requests)"

AA3 = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G", HIS="H", ILE="I",
           LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S", THR="T", TRP="W", TYR="Y", VAL="V",
           MSE="M")


def gnm(xyz):
    """Gaussian network model. Returns per-residue compliance and contacts per residue."""
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    A = (d < CUTOFF) & (d > 0)
    K = np.diag(A.sum(1)) - A.astype(float)          # Kirchhoff (spring) matrix
    w, v = np.linalg.eigh(K)
    if (w < 1e-8).sum() != 1:                        # network fell into pieces
        return None, None
    inv = (v[:, 1:] / w[1:]) @ v[:, 1:].T            # pseudo-inverse, skipping the zero mode
    return np.diag(inv), A.sum(1)


# ----------------------------------------------------------------------------- downloads
def get_json(acc):
    """UniProt entry (cached on disk). None if UniProt does not answer."""
    path = os.path.join(UNI_DIR, f"{acc}.json")
    if os.path.exists(path):
        return json.load(open(path))
    for attempt in range(3):
        r = S.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=60)
        time.sleep(PAUSE)
        if r.status_code == 200:
            d = r.json()
            json.dump(d, open(path, "w"))
            return d
        if r.status_code == 404:
            return None
        time.sleep(2 * (attempt + 1))
    return None


def get_pdb(pid):
    """Crystal structure file from RCSB (cached). None if unavailable."""
    path = os.path.join(PDB_DIR, f"{pid}.pdb")
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    for attempt in range(3):
        r = S.get(f"https://files.rcsb.org/download/{pid}.pdb", timeout=120)
        time.sleep(PAUSE)
        if r.status_code == 200 and "ATOM" in r.text:
            open(path, "w").write(r.text)
            return path
        if r.status_code == 404:
            return None
        time.sleep(2 * (attempt + 1))
    return None


# ----------------------------------------------------------------------------- structures
def read_ca(path, chain=None):
    """C-alpha trace: sequence, coordinates, B-factor column (pLDDT for AlphaFold), ligand names.
    First model only; first alternate location only; selenomethionine counted as methionine."""
    seq, xyz, b, ligands, seen = [], [], [], set(), set()
    for line in open(path):
        rec = line[:6]
        if rec.startswith("ENDMDL"):
            break
        if rec == "HETATM" and line[17:20] not in ("HOH", "WAT", "MSE"):
            ligands.add(line[17:20].strip())
        if rec not in ("ATOM  ", "HETATM") or line[12:16].strip() != "CA":
            continue
        if line[16] not in (" ", "A"):
            continue
        res = line[17:20]
        if res not in AA3:
            continue
        if chain is not None and line[21] != chain:
            continue
        key = (line[21], line[22:27])                # chain, residue number, insertion code
        if key in seen:
            continue
        seen.add(key)
        seq.append(AA3[res])
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        b.append(float(line[60:66]))
    return "".join(seq), np.array(xyz), np.array(b), sorted(ligands)


ALN = PairwiseAligner()
ALN.mode = "local"
ALN.substitution_matrix = substitution_matrices.load("BLOSUM62")
ALN.open_gap_score = -10
ALN.extend_gap_score = -0.5


def pair_residues(seq_x, seq_a):
    """Index pairs of residues aligned between crystal and model, and identity over those pairs."""
    aln = ALN.align(seq_x, seq_a)[0]
    ix, ia = [], []
    for (x0, x1), (a0, a1) in zip(*aln.aligned):
        ix += range(x0, x1)
        ia += range(a0, a1)
    ix, ia = np.array(ix, dtype=int), np.array(ia, dtype=int)
    ident = np.mean([seq_x[i] == seq_a[j] for i, j in zip(ix, ia)]) if len(ix) else 0.0
    return ix, ia, float(ident)


def kabsch_rmsd(P, Q):
    """C-alpha RMSD after optimal rigid superposition (Kabsch). Rows are atoms."""
    P = P - P.mean(0)
    Q = Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(P.T @ Q)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])   # forbid reflections
    R = U @ D @ Vt                                                 # row-vector form: P @ R ~ Q
    return float(np.sqrt(((P @ R - Q) ** 2).sum(1).mean()))


def xray_entries(uni, length):
    """X-ray PDB entries listed for this UniProt accession, with resolution, chain and coverage."""
    out = []
    for x in uni.get("uniProtKBCrossReferences", []):
        if x.get("database") != "PDB":
            continue
        p = {q["key"]: q["value"] for q in x.get("properties", [])}
        if p.get("Method") != "X-ray":
            continue
        try:
            res = float(p["Resolution"].split()[0])
        except (KeyError, ValueError, IndexError):
            continue
        segs = [s.split("=") for s in p.get("Chains", "").split(",") if "=" in s]
        if not segs:
            continue
        letters = [c.strip() for c in segs[0][0].split("/")]
        chain = letters[0]
        cov = 0
        for grp, rng in segs:
            if chain not in [c.strip() for c in grp.split("/")]:
                continue
            try:
                a, b = rng.strip().split("-")
                cov += int(b) - int(a) + 1
            except ValueError:
                pass
        out.append(dict(pdb=x["id"], resolution=res, chain=chain,
                        chains_in_mapping=len(letters), coverage=cov / length))
    out.sort(key=lambda e: (e["resolution"], -e["coverage"]))
    return out


def analyse(pid, chain, acc, pdb_path, seq_a, xyz_a, plddt, af_ligands):
    seq_x, xyz_x, _, lig_x = read_ca(pdb_path, chain)
    if len(seq_x) < MIN_COMMON:
        return None, "crystal chain too short"
    ix, ia, ident = pair_residues(seq_x, seq_a)
    if len(ix) < MIN_COMMON or ident < MIN_IDENT:
        return None, f"alignment rejected (aligned {len(ix)}, identity {ident:.2f})"
    ok = plddt[ia] >= MIN_PLDDT                       # AlphaFold confidence filter, as in pilot.py
    ix, ia = ix[ok], ia[ok]
    if len(ix) < MIN_COMMON:
        return None, f"only {len(ix)} common residues with pLDDT >= {MIN_PLDDT}"
    X, A = xyz_x[ix], xyz_a[ia]
    msf_x, _ = gnm(X)
    msf_a, _ = gnm(A)
    if msf_x is None or msf_a is None:
        return None, "GNM network disconnected"
    cx, ca = float(msf_x.mean()), float(msf_a.mean())
    prof = stats.pearsonr(msf_x, msf_a)[0] if msf_x.std() > 0 and msf_a.std() > 0 else np.nan
    return dict(pdb=pid, chain=chain, uniprot=acc, n_crystal_ca=len(seq_x), n_af=len(seq_a),
                n_common=len(ix), seq_identity=ident, rmsd=kabsch_rmsd(X, A),
                plddt_common=float(plddt[ia].mean()),
                compliance_crystal=cx, compliance_af=ca, ratio_af_over_crystal=ca / cx,
                profile_pearson=float(prof),
                ligands_crystal=";".join(lig_x), ligands_af=";".join(af_ligands)), None


# ----------------------------------------------------------------------------- selection
def candidates():
    """Round-robin over families; inside a family a fixed random order (seed 0)."""
    pools = {}
    for g in FAMILIES:
        d = pd.read_csv(os.path.join(RESEARCH, "data", f"pilot_{g}.csv"))
        d = d[d.acc.apply(lambda a: os.path.exists(os.path.join(AF_DIR, f"{a}.pdb")))]
        d = d.sample(frac=1, random_state=0)
        pools[g] = d.drop_duplicates("acc").to_dict("records")
    order = []
    while any(pools.values()):
        for g in FAMILIES:
            if pools[g]:
                order.append((g, pools[g].pop(0)))
    return order


def pdb_filter(accs):
    """Which accessions have at least one PDB cross-reference: one UniProt search per 50 accessions."""
    path = os.path.join(UNI_DIR, "pdb_hits.json")
    if os.path.exists(path):
        return set(json.load(open(path)))
    hits = set()
    for i in range(0, len(accs), 50):
        q = "(" + " OR ".join(f"accession:{a}" for a in accs[i:i + 50]) + ") AND (xref:pdb-*)"
        for attempt in range(5):
            r = S.get("https://rest.uniprot.org/uniprotkb/search",
                      params={"query": q, "fields": "accession", "format": "tsv", "size": 500}, timeout=60)
            time.sleep(PAUSE)
            if r.status_code == 200:
                hits |= {l.strip() for l in r.text.split("\n")[1:] if l.strip()}
                break
            time.sleep(float(r.headers.get("Retry-After", 60)) if r.status_code == 429 else 5)
        else:
            raise RuntimeError("UniProt search kept failing")
    json.dump(sorted(hits), open(path, "w"))
    return hits


def main():
    rows, log, used = [], [], set()
    n_query = 0
    cands = candidates()
    hits = pdb_filter([rec["acc"] for _, rec in cands])
    print(f"{len(hits)} of {len(cands)} candidates have a PDB cross-reference in UniProt")
    for fam, rec in cands:
        if len(rows) >= TARGET or n_query >= MAX_QUERIES:
            break
        acc = rec["acc"]
        if acc in used:
            continue
        if acc not in hits:
            log.append((acc, fam, "-", "no PDB cross-reference in UniProt"))
            continue
        n_query += 1
        uni = get_json(acc)
        if uni is None:
            log.append((acc, fam, "-", "UniProt lookup failed"))
            continue
        L = uni["sequence"]["length"]
        entries = [e for e in xray_entries(uni, L) if e["resolution"] <= MAX_RES and e["coverage"] >= MIN_COV]
        if not entries:
            log.append((acc, fam, "-", "no X-ray entry at <= 3.0 A covering >= 70%"))
            continue
        seq_a, xyz_a, plddt, lig_a = read_ca(os.path.join(AF_DIR, f"{acc}.pdb"))
        got, why_all = None, []
        for e in entries[:3]:                         # best three entries by resolution, then coverage
            path = get_pdb(e["pdb"])
            if path is None:
                why_all.append(f"{e['pdb']}: download failed")
                continue
            row, why = analyse(e["pdb"], e["chain"], acc, path, seq_a, xyz_a, plddt, lig_a)
            if row is not None:
                got = row
                break
            why_all.append(f"{e['pdb']}: {why}")
        if got is None:
            log.append((acc, fam, "-", "; ".join(why_all)))
            continue
        meta = next(x for x in entries if x["pdb"] == got["pdb"])
        got.update(family=fam, organism=rec["organism"], taxid=int(rec["taxid"]), ogt=float(rec["ogt"]),
                   resolution=meta["resolution"], coverage=meta["coverage"],
                   chains_in_mapping=meta["chains_in_mapping"], uniprot_length=L)
        rows.append(got)
        used.add(acc)
        log.append((acc, fam, got["pdb"], "accepted"))
        print(f"  [{len(rows):2d}] {fam:5s} {acc} {got['pdb']}_{got['chain']} OGT {got['ogt']:5.1f} "
              f"rmsd {got['rmsd']:.2f} ratio {got['ratio_af_over_crystal']:.3f}", flush=True)

    pd.DataFrame(log, columns=["uniprot", "family", "pdb", "outcome"]).to_csv(
        os.path.join(HERE, "selection_log.csv"), index=False)
    print(f"UniProt lookups: {n_query}; accepted pairs: {len(rows)}")
    return pd.DataFrame(rows)


def report(df):
    """Statistics printed to stdout, plus validation_results.csv and validation.png."""
    cols = ["family", "uniprot", "pdb", "chain", "organism", "taxid", "ogt", "resolution", "coverage",
            "chains_in_mapping", "uniprot_length", "n_crystal_ca", "n_af", "n_common", "seq_identity",
            "rmsd", "plddt_common", "compliance_crystal", "compliance_af", "ratio_af_over_crystal",
            "profile_pearson", "ligands_crystal", "ligands_af"]
    df = df[cols].sort_values(["ogt", "uniprot"]).reset_index(drop=True)
    df.to_csv(os.path.join(HERE, "validation_results.csv"), index=False)
    n = len(df)
    x, y = df.compliance_crystal, df.compliance_af
    r, p = stats.pearsonr(x, y)
    rho, prho = stats.spearmanr(x, y)
    ratio = df.ratio_af_over_crystal
    rho_t, p_t = stats.spearmanr(df.ogt, ratio)
    lr = stats.linregress(df.ogt, np.log(ratio))
    print(f"n = {n} pairs")
    print(f"Pearson r (mean compliance, crystal vs AF) = {r:.3f} (p = {p:.2g})")
    print(f"Spearman rho = {rho:.3f} (p = {prho:.2g})")
    print(f"ratio AF/crystal: mean {ratio.mean():.3f}, SD {ratio.std():.3f}, median {ratio.median():.3f}, "
          f"range {ratio.min():.3f}-{ratio.max():.3f}")
    print(f"per-residue profile Pearson: median {df.profile_pearson.median():.3f}, "
          f"min {df.profile_pearson.min():.3f}")
    print(f"RMSD: median {df.rmsd.median():.2f} A, max {df.rmsd.max():.2f} A")
    print(f"ratio vs OGT: Spearman rho = {rho_t:.3f} (p = {p_t:.2g}); "
          f"log-ratio slope = {lr.slope:+.4f} per C (p = {lr.pvalue:.2g})")
    for lab, mask in (("cold (<25 C)", df.ogt < 25), ("mesophile (25-45 C)", (df.ogt >= 25) & (df.ogt <= 45)),
                      ("thermophile (>45 C)", df.ogt > 45)):
        g = df[mask]
        if len(g):
            print(f"  {lab}: n={len(g)}, mean ratio {g.ratio_af_over_crystal.mean():.3f}")
    print(df.family.value_counts().to_string())

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors = {"tpiA": "#3b6fb6", "adk": "#d1495b", "rnhA": "#2e9e6a", "pgk": "#e0a100", "ndk": "#7a4fb0"}
    fig, ax = plt.subplots(figsize=(5.8, 5.4))
    for fam, g in df.groupby("family"):
        ax.scatter(g.compliance_crystal, g.compliance_af, s=36, color=colors.get(fam, "k"),
                   edgecolor="k", linewidth=0.4, label=fam, zorder=3)
    lo = min(x.min(), y.min()) * 0.9
    hi = max(x.max(), y.max()) * 1.1
    ax.plot([lo, hi], [lo, hi], color="0.4", ls="--", lw=1, label="y = x")
    ax.set(xlim=(lo, hi), ylim=(lo, hi), xlabel="mean GNM compliance, crystal structure",
           ylabel="mean GNM compliance, AlphaFold model",
           title=f"Crystal vs AlphaFold flexibility (n = {n})")
    ax.text(0.04, 0.96, f"Pearson r = {r:.2f}\nSpearman rho = {rho:.2f}\n"
            f"mean AF/crystal = {ratio.mean():.2f}", transform=ax.transAxes, va="top", fontsize=9)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "validation.png"), dpi=200)


if __name__ == "__main__":
    report(main())
