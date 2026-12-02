"""Extra structural features for each protein in a pilot family.

Usage:  ../.venv/bin/python features.py tpiA [gene2 ...]
        (an argument ending in .csv is read as a pilot-style table directly; handy for tests)

pilot.py measures flexibility with ONE model (a Gaussian network with identical springs),
which only sees which C-alpha atoms touch. This script adds, for the same proteins:

  A. three other elastic network models, to check the pilot result is not an artefact
     of that one model (anm_compliance, pfgnm_compliance, hca_gnm_compliance);
  B. chemistry-aware features: salt bridges, hydrogen bonds, amino-acid composition,
     and how tightly the atoms are packed.

Same conventions as pilot.py: AlphaFold stores its confidence (pLDDT) in the B-factor
column, and residues with pLDDT < 70 are dropped before anything is computed.

Output: data/features_<gene>.csv, one row per accession.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

MIN_PLDDT = 70        # same confidence threshold as pilot.py
ANM_CUTOFF = 15.0     # angstroms, usual choice for the anisotropic network model
GNM_CUTOFF = 7.3      # angstroms, same as pilot.py
BACKBONE_STIFFNESS = 10.0   # chain neighbours get springs this many times stiffer
SALT_BRIDGE_DIST = 4.0      # angstroms between charged atoms
HBOND_DIST = 3.5            # angstroms between N/O atoms
CONTACT_DIST = 4.5          # angstroms between any two heavy atoms
ZERO = 1e-8                 # eigenvalues below this count as zero

HERE = os.path.dirname(os.path.abspath(__file__))
AF_DIR = os.path.join(HERE, "data", "af")

THREE_TO_ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
                "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
                "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
                "TYR": "Y", "VAL": "V"}

# Atoms that carry the charge in a salt bridge: (residue name, atom name)
ACID_ATOMS = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2")}
BASE_ATOMS = {("LYS", "NZ"), ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
              ("HIS", "ND1"), ("HIS", "NE2")}


# ----------------------------------------------------------------------------- reading

def read_structure(path):
    """Read every heavy (non-hydrogen) atom of the first chain/model of a PDB file.

    Returns a dict of arrays, one entry per atom:
      xyz (coordinates), name (atom name), resname, resnum (residue number),
      element, plddt (B-factor column).
    """
    xyz, name, resname, resnum, element, plddt = [], [], [], [], [], []
    for line in open(path):
        if line.startswith("ENDMDL"):
            break                                   # only the first model
        if not line.startswith("ATOM"):
            continue
        if line[16] not in (" ", "A"):
            continue                                # skip alternate positions
        el = line[76:78].strip() or line[12:16].strip()[0]
        if el == "H":
            continue
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        name.append(line[12:16].strip())
        resname.append(line[17:20].strip())
        resnum.append(int(line[22:26]))
        element.append(el)
        plddt.append(float(line[60:66]))
    return dict(xyz=np.array(xyz), name=np.array(name), resname=np.array(resname),
                resnum=np.array(resnum), element=np.array(element),
                plddt=np.array(plddt))


# ---------------------------------------------------------------- elastic network models

def mean_compliance_from_kirchhoff(K):
    """Mean diagonal of the pseudo-inverse of a spring (Kirchhoff) matrix.

    A connected network has exactly one zero eigenvalue (moving every bead together
    costs nothing). We skip it and invert the rest. More than one zero eigenvalue
    means the network is in separate pieces, so we return NaN.
    """
    w, v = np.linalg.eigh(K)
    if (w < ZERO).sum() != 1:
        return np.nan
    # diagonal of sum_k v_k v_k^T / w_k, without building the whole matrix
    return float(((v[:, 1:] ** 2) / w[1:]).sum(1).mean())


def anm_compliance(ca):
    """Anisotropic network model: beads move in 3D, identical springs under 15 angstroms.

    The Hessian is a 3N x 3N matrix made of 3x3 blocks. For a spring between i and j
    pointing along the unit vector u, the off-diagonal block is -u u^T, and each
    diagonal block is minus the sum of the off-diagonal blocks in its row.
    A free rigid body has 6 zero modes (3 shifts + 3 rotations); they are skipped.
    Returns the mean over residues of the trace of the 3x3 diagonal blocks of the
    pseudo-inverse, i.e. each residue's total (x+y+z) jiggle per unit thermal energy.
    """
    n = len(ca)
    pairs = cKDTree(ca).query_pairs(ANM_CUTOFF, output_type="ndarray")
    i, j = pairs[:, 0], pairs[:, 1]
    d = ca[j] - ca[i]
    u = d / np.linalg.norm(d, axis=1)[:, None]
    blocks = u[:, :, None] * u[:, None, :]          # one 3x3 block (u u^T) per spring
    H = np.zeros((n, n, 3, 3))
    H[i, j] = -blocks
    H[j, i] = -blocks
    np.add.at(H, (i, i), blocks)
    np.add.at(H, (j, j), blocks)
    H = H.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)
    w, v = np.linalg.eigh(H)
    if (w < ZERO).sum() != 6:                       # floppy or broken network
        return np.nan
    diag = ((v[:, 6:] ** 2) / w[6:]).sum(1)         # diagonal of the pseudo-inverse
    return float(diag.reshape(n, 3).sum(1).mean())  # trace per residue, then average


def pfgnm_compliance(ca):
    """Parameter-free GNM: no cutoff; every pair is joined by a spring of strength 1/r^2."""
    d2 = ((ca[:, None] - ca[None]) ** 2).sum(-1)
    np.fill_diagonal(d2, np.inf)                    # no spring from a bead to itself
    W = 1.0 / d2
    K = np.diag(W.sum(1)) - W
    return mean_compliance_from_kirchhoff(K)


def hca_gnm_compliance(ca, resnum):
    """GNM (7.3 angstrom cutoff) where chain neighbours get 10x stiffer springs.

    Chain neighbours are residues whose numbers differ by exactly 1, so a gap left
    by dropped low-confidence residues is not treated as a covalent link.
    """
    n = len(ca)
    pairs = cKDTree(ca).query_pairs(GNM_CUTOFF, output_type="ndarray")
    i, j = pairs[:, 0], pairs[:, 1]
    k = np.where(np.abs(resnum[i] - resnum[j]) == 1, BACKBONE_STIFFNESS, 1.0)
    W = np.zeros((n, n))
    W[i, j] = k
    W[j, i] = k
    K = np.diag(W.sum(1)) - W
    return mean_compliance_from_kirchhoff(K)


# ------------------------------------------------------------------ chemistry features

def salt_bridges(atoms):
    """Count acid-base residue pairs with charged atoms within 4.0 angstroms.

    Returns (number of bridges, number of residues that take part in 2 or more).
    A residue pair is counted once even if several of its atoms are close.
    """
    keys = list(zip(atoms["resname"], atoms["name"]))
    acid = np.array([k in ACID_ATOMS for k in keys])
    base = np.array([k in BASE_ATOMS for k in keys])
    if not acid.any() or not base.any():
        return 0, 0
    acid_res, base_res = atoms["resnum"][acid], atoms["resnum"][base]
    # for every acid atom, list the base atoms within range
    hits = cKDTree(atoms["xyz"][base]).query_ball_point(atoms["xyz"][acid], SALT_BRIDGE_DIST)
    bridges = {(acid_res[a], base_res[b]) for a, found in enumerate(hits) for b in found}
    partners = {}
    for a, b in bridges:
        partners[a] = partners.get(a, 0) + 1
        partners[b] = partners.get(b, 0) + 1
    return len(bridges), sum(1 for c in partners.values() if c >= 2)


def hbond_count(atoms):
    """Crude hydrogen-bond count: N/O atom pairs within 3.5 angstroms.

    Pairs inside one residue or between chain neighbours are skipped, because those
    atoms are close simply through covalent geometry. No angles are checked and
    hydrogens are not placed, so this over-counts a little; it is a relative measure.
    """
    polar = np.isin(atoms["element"], ["N", "O"])
    xyz, res = atoms["xyz"][polar], atoms["resnum"][polar]
    pairs = cKDTree(xyz).query_pairs(HBOND_DIST, output_type="ndarray")
    far = np.abs(res[pairs[:, 0]] - res[pairs[:, 1]]) > 1
    return int(far.sum())


def contact_density(atoms):
    """Mean number of heavy atoms packed against each residue.

    For each residue: how many distinct heavy atoms, belonging to residues at least
    two positions away in the chain, lie within 4.5 angstroms of any of its own
    heavy atoms. Averaged over residues. Higher = more tightly packed.
    """
    res = atoms["resnum"]
    pairs = cKDTree(atoms["xyz"]).query_pairs(CONTACT_DIST, output_type="ndarray")
    pairs = pairs[np.abs(res[pairs[:, 0]] - res[pairs[:, 1]]) > 1]
    # each close pair (a, b) means: atom b touches a's residue, and atom a touches b's
    touching = np.concatenate([np.column_stack([res[pairs[:, 0]], pairs[:, 1]]),
                               np.column_stack([res[pairs[:, 1]], pairs[:, 0]])])
    touching = np.unique(touching, axis=0)          # count each neighbour atom once
    n_res = len(np.unique(res))
    return len(touching) / n_res                    # residues with no contacts count as 0


def composition(seq):
    """Amino-acid composition fractions and two classic thermophile indices."""
    n = len(seq)
    count = {aa: seq.count(aa) for aa in "ACDEFGHIKLMNPQRSTVWY"}
    frac = lambda letters: sum(count[a] for a in letters) / n
    qh = count["Q"] + count["H"]
    return dict(frac_charged=frac("DEKR"),
                frac_polar_uncharged=frac("STNQ"),
                frac_hydrophobic=frac("AVLIMFW"),
                frac_gly=frac("G"),
                frac_pro=frac("P"),
                # (E+K)/(Q+H): high in thermophiles. Undefined if there is no Q or H.
                ek_qh_ratio=(count["E"] + count["K"]) / qh if qh else np.nan,
                # fraction of I, V, Y, W, R, E, L: tracks growth temperature
                ivywrel=frac("IVYWREL"))


# --------------------------------------------------------------------------- per protein

def features_for(path):
    """All features for one AlphaFold model. Returns a dict (one table row)."""
    atoms = read_structure(path)
    is_ca = atoms["name"] == "CA"
    plddt_all = atoms["plddt"][is_ca]               # one value per residue

    # keep only atoms of confident residues (pLDDT is the same for all atoms in a residue)
    good_res = atoms["resnum"][is_ca][plddt_all >= MIN_PLDDT]
    keep = np.isin(atoms["resnum"], good_res)
    atoms = {k: v[keep] for k, v in atoms.items()}

    is_ca = atoms["name"] == "CA"
    ca, ca_resnum = atoms["xyz"][is_ca], atoms["resnum"][is_ca]
    n = len(ca)
    seq = "".join(THREE_TO_ONE.get(r, "X") for r in atoms["resname"][is_ca])

    n_sb, n_networked = salt_bridges(atoms)
    row = dict(n_features=n,
               anm_compliance=anm_compliance(ca),
               pfgnm_compliance=pfgnm_compliance(ca),
               hca_gnm_compliance=hca_gnm_compliance(ca, ca_resnum),
               salt_bridges=n_sb,
               salt_bridges_per100=100.0 * n_sb / n,
               salt_bridge_networks=n_networked,
               hbonds_per100=100.0 * hbond_count(atoms) / n)
    row.update(composition(seq))
    row["contact_density"] = contact_density(atoms)
    row["mean_plddt"] = float(plddt_all.mean())
    row["frac_plddt_ge70"] = float((plddt_all >= MIN_PLDDT).mean())
    return row


def main(gene):
    """Compute features for every protein in data/pilot_<gene>.csv (or a given .csv path)."""
    if gene.endswith(".csv"):
        src = gene
        out = os.path.splitext(gene)[0] + "_features.csv"
    else:
        src = os.path.join(HERE, "data", f"pilot_{gene}.csv")
        out = os.path.join(HERE, "data", f"features_{gene}.csv")
    pilot = pd.read_csv(src)
    rows, missing = [], 0
    for _, r in pilot.iterrows():
        path = os.path.join(AF_DIR, f"{r.acc}.pdb")
        if not os.path.exists(path):
            missing += 1
            continue
        row = dict(acc=r.acc, ogt=r.ogt, domain=r.domain, taxid=r.taxid, n=r.n)
        row.update(features_for(path))
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    print(f"{gene}: {len(df)} proteins written to {out} ({missing} without a PDB file)")
    return df


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for g in sys.argv[1:]:
        main(g)
