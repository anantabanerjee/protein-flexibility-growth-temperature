"""Map our species (NCBI taxids in the growth-temperature table) to GTDB.

For every bacterial species in data/temperature_data.tsv:
  - genomes in GTDB whose ncbi_species_taxid (or ncbi_taxid) equals our taxid
  - gc = median GC% of those genomes; n_genomes
  - tip = the GTDB species representative most of those genomes belong to
    (the tip label in bac120.tree); gtdb_species = its GTDB species name
Input : data/gtdb/bac120_slim.tsv (columns cut from bac120_metadata.tsv.gz, release in VERSION.txt)
Output: data/gtdb_species_map.csv
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")

temp = pd.read_csv(os.path.join(D, "temperature_data.tsv"), sep="\t")
temp = temp[temp.domain == "Bacteria"]
ours = set(temp.taxid)
m = pd.read_csv(os.path.join(D, "gtdb", "bac120_slim.tsv"), sep="\t", low_memory=False)
m["gc_percentage"] = pd.to_numeric(m.gc_percentage, errors="coerce")
a = m[m.ncbi_species_taxid.isin(ours)].assign(taxid=lambda x: x.ncbi_species_taxid)
b = m[m.ncbi_taxid.isin(ours) & ~m.ncbi_species_taxid.isin(ours)].assign(taxid=lambda x: x.ncbi_taxid)
g = pd.concat([a, b])
rows = []
for taxid, x in g.groupby("taxid"):
    reps = x.gtdb_genome_representative.value_counts()
    tip = reps.index[0]
    sp = x[x.gtdb_genome_representative == tip].gtdb_taxonomy.iloc[0].split(";")[-1]
    rows.append(dict(taxid=int(taxid), n_genomes=len(x), gc=x.gc_percentage.median(),
                     gc_sd=x.gc_percentage.std(), tip=tip, tip_share=reps.iloc[0] / len(x),
                     n_gtdb_species=len(reps), gtdb_species=sp,
                     gtdb_phylum=x.gtdb_taxonomy.iloc[0].split(";")[1],
                     gtdb_family=x.gtdb_taxonomy.iloc[0].split(";")[4]))
out = pd.DataFrame(rows)
out.to_csv(os.path.join(D, "gtdb_species_map.csv"), index=False, float_format="%.6g")
print(f"bacterial species in temperature table: {len(ours)}; mapped to GTDB: {len(out)} "
      f"({100 * len(out) / len(ours):.0f}%)")
print(f"distinct tree tips: {out.tip.nunique()}; species sharing a tip with another: "
      f"{int(out.tip.duplicated(keep=False).sum())}")
print(f"species whose genomes fall in more than one GTDB species: {(out.n_gtdb_species > 1).sum()}")
