"""Pilot: does a protein family's flexibility change with its organism's growth temperature?

Usage:  ../.venv/bin/python pilot.py tpiA

Steps
1. Ask UniProt (Swiss-Prot, the hand-checked part) for every protein with this gene name.
2. Match each protein's species to a measured growth temperature (Zenodo 1175609).
3. Download its AlphaFold model.
4. Build an elastic network (Gaussian network model): every pair of C-alpha atoms closer
   than CUTOFF angstroms is joined by an identical spring.
5. From the springs, compute how much each residue would jiggle per unit of thermal energy
   ("compliance"). Real jiggling at temperature T is proportional to T * compliance.

Corresponding-states prediction: jiggling at the organism's own temperature is the same for
everyone, so compliance should fall as 1/T (slope of -1 on a log-log plot).
"""
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import requests

CUTOFF = 7.3       # angstroms, standard for the Gaussian network model
MIN_PLDDT = 70     # ignore residues AlphaFold is unsure about (often floppy tails)
HERE = os.path.dirname(os.path.abspath(__file__))
AF_DIR = os.path.join(HERE, "data", "af")
S = requests.Session()


def uniprot_family(gene):
    """All Swiss-Prot entries with this gene name: accession, length, lineage taxids."""
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {"query": f"gene_exact:{gene} AND reviewed:true AND fragment:false",
              "fields": "accession,organism_id,organism_name,length,lineage_ids",
              "format": "tsv", "size": 500}
    rows, header = [], None
    while url:
        r = S.get(url, params=params, timeout=60)
        r.raise_for_status()
        lines = r.text.strip().split("\n")
        header = lines[0].split("\t")
        rows += [l.split("\t") for l in lines[1:]]
        nxt = r.links.get("next", {}).get("url")
        url, params = nxt, None
    return pd.DataFrame(rows, columns=header)


def fetch_model(acc):
    """Download the AlphaFold model for a UniProt accession (cached). Returns path or None."""
    path = os.path.join(AF_DIR, f"{acc}.pdb")
    if os.path.exists(path):
        return path
    try:
        r = get_retry(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
        if r is None or r.status_code != 200 or not r.json():
            return None                      # no AlphaFold model for this protein
        pdb = get_retry(r.json()[0]["pdbUrl"])
        if pdb is None or pdb.status_code != 200:
            FAILED.append(acc)               # model exists but download failed
            return None
        with open(path, "w") as f:
            f.write(pdb.text)
        time.sleep(0.3)
        return path
    except Exception:
        FAILED.append(acc)
        return None


FAILED = []   # accessions whose download failed, so missing data is never silent


def get_retry(url, tries=6):
    """GET with patience: if the server says 'too many requests' (429), wait and retry."""
    wait = 5
    for _ in range(tries):
        r = S.get(url, timeout=60)
        if r.status_code not in (429, 500, 502, 503):
            return r
        time.sleep(float(r.headers.get("Retry-After", wait)))
        wait = min(wait * 2, 120)
    return None


def read_ca(path):
    """C-alpha coordinates and per-residue pLDDT (stored in the B-factor column)."""
    xyz, plddt = [], []
    for line in open(path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            plddt.append(float(line[60:66]))
    return np.array(xyz), np.array(plddt)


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


def main(gene):
    os.makedirs(AF_DIR, exist_ok=True)
    temps = pd.read_csv(os.path.join(HERE, "data", "temperature_data.tsv"), sep="\t")
    t_by_taxid = temps.groupby("taxid").temperature.mean().to_dict()
    domain = temps.drop_duplicates("taxid").set_index("taxid").domain.to_dict()

    fam = uniprot_family(gene)
    print(f"{gene}: {len(fam)} Swiss-Prot entries")
    out, seen = [], set()
    for _, r in fam.iterrows():
        ids = [int(x.split("(")[0].strip()) for x in r.iloc[4].split(",") if x.strip()]
        ids.append(int(r.iloc[1]))
        hit = next((i for i in reversed(ids) if i in t_by_taxid), None)
        if hit is None or hit in seen:               # one protein per species
            continue
        path = fetch_model(r.iloc[0])
        if not path:
            continue
        xyz, pl = read_ca(path)
        keep = pl >= MIN_PLDDT
        if keep.mean() < 0.8 or keep.sum() < 50:
            continue
        msf, deg = gnm(xyz[keep])
        if msf is None:
            continue
        seen.add(hit)
        c = xyz[keep] - xyz[keep].mean(0)
        out.append(dict(acc=r.iloc[0], organism=r.iloc[2], taxid=hit, domain=domain[hit],
                        ogt=t_by_taxid[hit], n=int(keep.sum()), plddt=pl.mean(),
                        compliance=msf.mean(), compliance_median=np.median(msf),
                        contacts=deg.mean(), rg=np.sqrt((c ** 2).sum(1).mean())))
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(HERE, "data", f"pilot_{gene}.csv"), index=False)
    print(f"usable proteins with growth temperature: {len(df)}")
    print(f"DOWNLOAD FAILURES: {len(FAILED)} (rerun to fill these in)" if FAILED else "no download failures")
    print(df.ogt.describe().round(1).to_string())
    return df


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "tpiA")
