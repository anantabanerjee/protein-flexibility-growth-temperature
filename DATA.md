# Data sources and how to re-create excluded data

The repository does not include the datasets below. They are either third-party data we do not redistribute, too large for Git, or cached downloads that the scripts re-create. Paths are relative to the project root.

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
- **Source:** the scripts cite Zenodo record 1175609 (`research/pilot.py`, docstring). The project brief cites DOI 10.5281/zenodo.1175608. These two identifiers differ and must be checked against the Zenodo record before publishing. Download URL: see script.
- **Re-creation:** no script in this repository downloads or builds this file. The scripts only read it. It must be obtained from the source above and placed at `research/data/temperature_data.tsv`.

## ProMelt melting temperatures: `research/data/meltome/`

- **What:** the ProMelt training, validation and test CSV files (ProteinID, Organism, Tm, Method, cluster, Length, sequence) derived from the Meltome data.
- **Source:** Zenodo record 20067528, as described in `research/meltome.py` (docstring). Download URL: see script.
- **Re-creation:** no script downloads these files. Place `train_promelt_seq.csv`, `val_promelt_seq.csv` and `test_promelt_seq.csv` in `research/data/meltome/`. `research/meltome.py` and `research/calibrate.py` read them.

## Crystal structures and UniProt entries for validation: `research/validation/cache/`

- **What:** cached RCSB coordinate files (`cache/pdb/*.pdb`) and UniProt REST entry JSON files (`cache/uniprot/*.json`) used by the validation step.
- **Source:** `https://files.rcsb.org/download/{pid}.pdb` and `https://rest.uniprot.org/uniprotkb/{acc}.json` (in `research/validation/validate.py`).
- **Re-creation:** `research/validation/validate.py` fetches and caches these files again.

## Run logs: `research/logs/`

- **What:** console output from earlier runs. Not data. Re-created by re-running the scripts.

## Order of setup

1. Place `temperature_data.tsv` and the three ProMelt CSVs as described above.
2. Run `research/pilot.py` for each gene (this fills `data/af/`).
3. Run the remaining scripts as listed in `README_PUBLIC.md`.
