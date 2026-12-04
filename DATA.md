# Data sources and how to re-create excluded data

The repository does not include the datasets below. They are either third-party data we do not redistribute, too large for Git, or cached downloads that the scripts re-create. Paths are relative to the project root.

## Paper 1: what is in the repository and what is not

Committed: every result table behind the paper (`research/data/confirm_*`, `tree_*`, `secondary_*`, `referee_*`, `salt_bridge_his.csv`, `tree_selftest.csv`), the per-protein feature tables they are computed from (`confirm_*_signatures.csv`, `pilot_<gene>.csv`), the species-to-tip map (`gtdb_species_map.csv`), the pruned tree (`gtdb_pruned.tree`) and the supplementary tables (`research/supplement/`). With the growth-temperature table added, `confirm.py confirmatory` and `tree.py` reproduce their tables exactly from a fresh clone (checked 3 December 2026).

Not committed: AlphaFold models, the full GTDB files, and third-party melting-temperature tables (see below). Download dates: UniProt entries, AlphaFold models and growth temperatures by 2 December 2026; GTDB on 2 December 2026. UniProt and AlphaFold database release numbers were not recorded.

Third-party tables copied from other sources (measured melting temperatures; KEGG-derived orthologue groupings) are deliberately left out. What is published instead is the recipe: the download script (`research/fetch_data.py --meltome`), the list of protein IDs sampled for the calibration (`research/data/calibrate_ids.csv`, accession and species only), and our own summary tables.

## GTDB tree and metadata: `research/data/gtdb/`

- **What:** Genome Taxonomy Database release 232 (released 15 April 2026): `bac120.tree.gz` (bacterial reference tree, 2.5 MB) and `bac120_metadata.tsv.gz` (289 MB; genome GC percentage, NCBI species IDs, GTDB lineage).
- **Source:** the GTDB release 232 download area at `https://data.gtdb.ecogenomic.org/releases/`. Licence CC BY-SA 4.0.
- **Re-creation:** place the two files in `research/data/gtdb/`, then run `research/gtdb_map.py`. `tree.py` only needs the full tree when the committed pruned tree does not cover the requested species.

## Held-out families: `research/data/scale_*`

- **What:** the 60 held-out protein families, downloaded by `research/scale.py` in the order given in `research/data/scale_order.txt` (at most 200 species per family; seed 0). `scale_order.txt` and `scale_families.csv` were first committed after the confirmatory results, so their timing cannot be verified from the repository history; the family list itself (`confirmatory_families.txt`) and table checksums (`confirmatory_sha256.txt`) are in the plan commit 7ad7aee.

## AlphaFold models: `research/data/af/`, `research/data/af_filt/`

- **What:** AlphaFold Protein Structure Database predicted models (one PDB file per UniProt accession), and pLDDT-filtered copies of them.
- **Source:** `https://alphafold.ebi.ac.uk/api/prediction/{acc}` (in `research/pilot.py`, function `fetch_model`).
- **Re-creation:** `research/pilot.py` downloads each model into `data/af/` and caches it. `research/encom_pilot.py` writes the pLDDT-filtered copies into `data/af_filt/`.

## Protein lists from UniProt

- **What:** the Swiss-Prot entries for each gene family (accession, organism, length, lineage). The tables `research/data/pilot_<gene>.csv` are derived from these.
- **Source:** `https://rest.uniprot.org/uniprotkb/search` (in `research/pilot.py`, function `uniprot_family`).
- **Re-creation:** `research/pilot.py <gene>` queries UniProt again.

## Growth temperatures: `research/data/temperature_data.tsv`

- **What:** optimal growth temperature (OGT) for each prokaryote, with NCBI taxonomy columns (taxid, phylum, class, order, family, genus).
- **Source:** Zenodo record 1175609, "Growth temperatures for 21,498 microorganisms" (licence CC-BY-SA 4.0, published 2018-02-26). The file is `temperature_data.tsv` (4,659,306 bytes, MD5 `631fef3c2598ada3a87acf6a6871081a` as published by Zenodo). Zenodo 10.5281/zenodo.1175608 is the all-versions concept DOI; it resolves to this record, so cite 10.5281/zenodo.1175609 for this version.
- **Re-creation:** `research/fetch_data.py` reads the download URL and MD5 from the Zenodo API record (`https://zenodo.org/api/records/1175609`), downloads the file into `research/data/`, and checks the MD5 before writing. It does not overwrite an existing file unless run with `--force`, and it prints the size and SHA-256 of the file.

## ProMelt melting temperatures: `research/data/meltome/`

- **What:** the ProMelt training, validation and test CSV files (ProteinID, Organism, Tm, Method, cluster, Length, sequence).
- **Source:** Zenodo record 20067528, "Training and evaluation datasets for the TmProt tool" (Pailozian K, Kohout P, Damborsky J, Mazurenko S; published 2026-05-07; licence CC-BY-4.0). This is a **third-party derived dataset**: the ProMelt training data are compiled from the Meltome Atlas (Jarzab et al., 2020) and ProThermDB (Nikam et al., 2021), and the record also contains five biophysical validation sets that this project does not use. Cite the original sources as well as the Zenodo record.
- **Re-creation:** run `research/fetch_data.py --meltome` from `research/`. It reads the URLs and MD5 values from the Zenodo API record (`https://zenodo.org/api/records/20067528`), downloads the three files into `research/data/meltome/`, checks each MD5 before writing, and does not overwrite existing files unless `--force` is given. Add `--out-dir DIR` to write them somewhere else. The script prints the size and SHA-256 of each file. `research/meltome.py`, `research/calibrate.py` and `research/orthologs.py` read them.
- **Checksums (SHA-256, as recorded in `research/PHASE2_NOTES.md`):**

  | file | bytes | SHA-256 |
  |---|---|---|
  | `train_promelt_seq.csv` | 18,790,084 | `801c6dcc39bf99ed4aa9951c0259afdcc9e9d2167e5c50e5c088d101a206949f` |
  | `val_promelt_seq.csv` | 2,114,357 | `d3f6a3c0f9f604b79200f81fdc191cbf2cef58131ca75d3e3be6a14321d9393e` |
  | `test_promelt_seq.csv` | 3,560,559 | `ef6ab8bf24305f12480a827079fc7b209edba0fcf8e56f079ad4103ded8a5da4` |

  A fresh `--out-dir` download of all three reproduced these values exactly.
- **Licence:** CC-BY-4.0 (Zenodo record licence `cc-by-4.0`). Attribution: Pailozian K, Kohout P, Damborsky J, Mazurenko S, "Training and evaluation datasets for the TmProt tool", Zenodo, doi 10.5281/zenodo.20067528.

## Derived tables committed with their inputs excluded

Two result tables are committed, but the files they were computed from are not. Those inputs contain third-party measured melting temperatures (ProMelt/Meltome) and the UniProt/KEGG lookups, whose licence has not been checked, so they stay out of Git (see `.gitignore`).

- **`research/data/calibrate_summary.csv`**: the within-species calibration summary, written by the `analyze` step of `research/calibrate.py`. Its inputs are `research/data/calibrate.csv`, `calibrate_sample.csv` and `calibrate_fetch.csv`, which are built from `research/data/meltome/` and the AlphaFold models in `research/data/af/`. To regenerate: place the ProMelt CSVs (above), then run from `research/`: `../.venv/bin/python -I calibrate.py sample`, then `calibrate.py fetch` (downloads AlphaFold models), `calibrate.py features`, and `calibrate.py analyze`.
- **`research/data/ortholog_slopes.csv`**: the per-group ortholog slopes, written by `research/orthologs.py`. Its inputs are `research/data/ortholog_tm.csv` and `ortholog_tm_eggnog.csv` (built from `research/data/meltome/` and the UniProt/KEGG annotations cached in `research/data/uniprot_cache/`). To regenerate: place the ProMelt CSVs, make sure the network is available to UniProt and KEGG, then run `../.venv/bin/python -I orthologs.py` from `research/`. The UniProt cache is re-created if it is missing. Results can differ slightly if UniProt or KEGG has changed since the table was made.

## Ortholog annotations: `research/data/uniprot_cache/`

- **What:** cached UniProt and KEGG responses used to group orthologs.
- **Source:** `https://rest.uniprot.org/` and `https://rest.kegg.jp/` (in `research/orthologs.py`).
- **Re-creation:** `research/orthologs.py` fetches and caches these again.

## Crystal structures and UniProt entries for validation: `research/validation/cache/`

- **What:** cached RCSB coordinate files (`cache/pdb/*.pdb`) and UniProt REST entry JSON files (`cache/uniprot/*.json`) used by the validation step.
- **Source:** `https://files.rcsb.org/download/{pid}.pdb` and `https://rest.uniprot.org/uniprotkb/{acc}.json` (in `research/validation/validate.py`).
- **Re-creation:** `research/validation/validate.py` fetches and caches these files again.

## Run logs: `research/logs/`

- **What:** console output from earlier runs. Not data. Re-created by re-running the scripts.

## Order of setup

1. Install the environment: `python3 -m venv .venv` and `.venv/bin/pip install -r requirements.txt`.
2. Run `research/fetch_data.py` to place `research/data/temperature_data.tsv`.
3. Run `research/fetch_data.py --meltome` to place the three ProMelt CSVs in `research/data/meltome/` (only needed for `meltome.py`, `calibrate.py` and `orthologs.py`).
4. Run the per-family structure step (`research/pilot.py <gene>` for each of the 11 families) to fill `data/af/`.
5. Run the remaining scripts in the order given in `README.md`.
