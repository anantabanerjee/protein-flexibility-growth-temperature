"""Choose the protein families for the scaled-up study.

Usage:  ../.venv/bin/python scale_select.py [--refetch]

Steps
1. Download every reviewed (Swiss-Prot) bacterial entry from UniProt in one stream request
   (cached as data/uniprot_cache_scale/bacteria_reviewed.tsv; --refetch redownloads).
   If the stream fails, fall back to paging the search endpoint (size=500, 0.5 s pause).
2. Match each entry to a growth temperature exactly as pilot.py does: walk the lineage
   from the deepest taxon up, then the organism itself, and take the first taxid found in
   data/temperature_data.tsv.
3. For each primary gene name compute the statistics below. Species are distinct matched
   taxids. Median length and the transmembrane fraction use the matched entries.
4. Keep genes that pass every threshold, drop the 13 families already done, rank by the
   number of species with growth temperature, and write data/scale_families.csv.
"""
import os
import sys
import time
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE_DIR = os.path.join(HERE, "data", "uniprot_cache_scale")
RAW = os.path.join(CACHE_DIR, "bacteria_reviewed.tsv")
OUT = os.path.join(HERE, "data", "scale_families.csv")
QUERY = "reviewed:true AND taxonomy_id:2 AND fragment:false"
FIELDS = "accession,gene_primary,organism_id,length,lineage_ids,ft_transmem"
PAUSE = 0.5
DONE = ["tpiA", "adk", "gmk", "cmk", "rnhA", "efp", "frr", "pth", "pgk", "ndk", "ppa",
        "folA", "trxA"]
MIN_SPECIES, MIN_HOT, MIN_COLD = 150, 8, 5
LEN_RANGE, MAX_TM = (90, 500), 0.05
COLD, HOT = 20, 50
S = requests.Session()


def fetch_stream():
    """One request for the whole bacterial Swiss-Prot set. Writes the raw TSV."""
    url = "https://rest.uniprot.org/uniprotkb/stream"
    params = {"query": QUERY, "fields": FIELDS, "format": "tsv"}
    tmp = RAW + ".part"
    with S.get(url, params=params, stream=True, timeout=(30, 1800)) as r:
        r.raise_for_status()
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    os.replace(tmp, RAW)


def fetch_paged():
    """Fallback: page through the search endpoint, 500 entries per request, 0.5 s apart."""
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {"query": QUERY, "fields": FIELDS, "format": "tsv", "size": 500}
    tmp = RAW + ".part"
    n_pages, first = 0, True
    with open(tmp, "w") as f:
        while url:
            r = S.get(url, params=params, timeout=120)
            r.raise_for_status()
            lines = r.text.rstrip("\n").split("\n")
            if first:
                f.write(lines[0] + "\n")
                first = False
            f.write("\n".join(lines[1:]) + "\n" if len(lines) > 1 else "")
            n_pages += 1
            url, params = r.links.get("next", {}).get("url"), None
            time.sleep(PAUSE)
    os.replace(tmp, RAW)
    print(f"paged fallback: {n_pages} requests")


def load_entries():
    if not os.path.exists(RAW) or "--refetch" in sys.argv:
        t0 = time.time()
        try:
            fetch_stream()
            print(f"stream download: {time.time() - t0:.0f} s")
        except Exception as exc:
            print(f"stream failed ({type(exc).__name__}: {exc}); paging instead")
            t0 = time.time()
            fetch_paged()
            print(f"paged download: {time.time() - t0:.0f} s")
    df = pd.read_csv(RAW, sep="\t", dtype=str, keep_default_na=False)
    df.columns = ["acc", "gene", "organism_id", "length", "lineage", "transmem"]
    return df


def match_taxids(df):
    """Growth temperature per entry, matched as pilot.py does (deepest lineage taxon first)."""
    temps = pd.read_csv(os.path.join(HERE, "data", "temperature_data.tsv"), sep="\t")
    t_by_taxid = temps.groupby("taxid").temperature.mean().to_dict()
    hits, ogts = [], []
    for org, lin in zip(df.organism_id, df.lineage):
        ids = [int(x.split("(")[0].strip()) for x in lin.split(",") if x.strip()]
        ids.append(int(org))
        hit = next((i for i in reversed(ids) if i in t_by_taxid), None)
        hits.append(hit)
        ogts.append(t_by_taxid[hit] if hit is not None else np.nan)
    df = df.assign(taxid=hits, ogt=ogts)
    return df


def main():
    os.makedirs(CACHE_DIR, exist_ok=True)
    t0 = time.time()
    df = load_entries()
    print(f"entries: {len(df)}")
    df = df[df.gene.str.len() > 0].copy()
    df["length"] = df.length.astype(int)
    df["tm"] = df.transmem.str.len() > 0
    df = match_taxids(df)
    m = df[df.taxid.notna()]

    rows = []
    for gene, g in df.groupby("gene"):
        gm = m[m.gene == gene]
        sp = gm.drop_duplicates("taxid")
        n_sp = len(sp)
        if n_sp < MIN_SPECIES:
            continue                       # cheap pre-filter before the rest
        n_hot = int((sp.ogt >= HOT).sum())
        n_cold = int((sp.ogt <= COLD).sum())
        med = float(gm.length.median())
        tm = float(gm.tm.mean())
        rows.append(dict(gene=gene, n_entries=len(g), n_species=n_sp, n_cold=n_cold,
                         n_hot=n_hot, median_length=med, tm_fraction=round(tm, 4)))
    stats = pd.DataFrame(rows)
    ok = stats[(stats.n_hot >= MIN_HOT) & (stats.n_cold >= MIN_COLD)
               & stats.median_length.between(*LEN_RANGE) & (stats.tm_fraction < MAX_TM)
               & ~stats.gene.isin(DONE)]
    ok = ok.sort_values(["n_species", "gene"], ascending=[False, True]).reset_index(drop=True)
    ok.insert(0, "rank", np.arange(1, len(ok) + 1))
    ok.to_csv(OUT, index=False, float_format="%.4g")
    print(f"genes with >= {MIN_SPECIES} species: {len(stats)}")
    print(f"qualifying families: {len(ok)}  -> {OUT}")
    print(f"selection took {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
