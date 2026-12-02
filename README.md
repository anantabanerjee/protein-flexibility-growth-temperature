# Protein flexibility and growth temperature across bacteria

**Question.** Does the backbone flexibility of a protein family track the growth temperature of the organism it comes from, across bacteria? The corresponding-states hypothesis predicts that thermal motion at each organism's own growth temperature is roughly constant, so a flexibility measure should fall as 1/T on a log-log plot (slope -1). If the protein's stiffness does not adapt at all, the slope is 0. The analysis fits that slope, using structure-based elastic network models on AlphaFold models, and checks it against phylogeny-controlled comparisons.

**Status: work in progress, not peer reviewed.**

Analysis code was written with the assistance of Claude (Anthropic) under the author's direction.

## Before you start

1. **Growth-temperature table (required for almost every script).** Run `research/fetch_data.py` once. It downloads `temperature_data.tsv` from Zenodo record 1175609 into `research/data/`. Without it, `analyze.py` and most scripts that import it stop with `FileNotFoundError`.
2. **Melting-temperature CSVs (only for `meltome.py`, `calibrate.py`, `orthologs.py`).** These are not downloaded by any script. Place `train_promelt_seq.csv`, `val_promelt_seq.csv` and `test_promelt_seq.csv` from Zenodo record 20067528 in `research/data/meltome/`. See `DATA.md`.
3. **Network access.** Some scripts download data from the internet:
   - AlphaFold Database: `pilot.py` (all families), `calibrate.py` (its `fetch` step).
   - UniProt: `pilot.py`, `orthologs.py`, `validation/validate.py`.
   - KEGG: `orthologs.py`.
   - RCSB PDB: `validation/validate.py`.
   - Zenodo: `fetch_data.py` only.
   Downloads are cached in `research/data/af/`, `research/data/uniprot_cache/` and `research/validation/cache/`, so a re-run does not fetch them again.
4. **Disk space.** The AlphaFold models take about 650 MB for 3,500 models (rough estimate). The pLDDT-filtered copies in `research/data/af_filt/` add to that.
5. **Committed result tables.** The `research/data/*_<gene>.csv` and `*_summary.csv` tables are committed, so you can read and re-plot results without re-running the pipeline. Re-running a script overwrites its table.

Install first (see below), then run the commands from `research/`.

## Scripts

Run from `research/`. Each script's docstring gives its full usage and outputs.

| Script | What it does |
|--------|--------------|
| `fetch_data.py` | Downloads `data/temperature_data.tsv` (growth temperatures) from Zenodo record 1175609. Does not overwrite an existing file unless `--force` is given. |
| `pilot.py` | Per gene family: gets UniProt entries, matches growth temperatures, downloads AlphaFold models and computes elastic-network compliance per residue. Writes `data/pilot_<gene>.csv`. |
| `analyze.py` | Fits ln(compliance) against ln(growth temperature) for the pilot families, with bootstrap intervals, and draws the figures. |
| `features.py` | Adds other elastic network models and chemistry-aware features (salt bridges, hydrogen bonds, packing) to the pilot proteins. |
| `encom_pilot.py` | Feasibility check: amino-acid-aware ENCoM versus shape-only GNM on two families. Writes pLDDT-filtered models and `data/encom_<gene>.csv`. |
| `encom_all.py` | Runs ENCoM across all families, within-phylum slopes, sensitivity fits, and pooling. |
| `short.py` | Short version of the test, one row per gene, with a length filter. |
| `pooled.py` | Pools the within-phylum slopes across families (DerSimonian-Laird and Hartung-Knapp). |
| `motion.py` | Tests whether slow-mode motion profiles and sequence chemistry change with growth temperature. Exports `build_family()`. |
| `weakspots.py` | Per-position test: which reference positions are more or less flexible in hotter species, within phylum, with FDR control and a permutation null. |
| `indelcheck.py` | Checks whether the weak-spot positions survive when indels and length variants are removed. |
| `pairs.py` | Phylogeny-controlled test on sister pairs of close relatives at different growth temperatures (NCBI taxonomy only). |
| `power.py` | Simulation: how many species and families are needed to tell slope 0 from slope -1. |
| `meltome.py` | Describes the ProMelt melting-temperature data and checks the growth-temperature safety margin. |
| `calibrate.py` | Within-species check: do structure-based flexibility measures predict measured melting temperatures? Four steps: sample, fetch, features, analyze. |
| `orthologs.py` | Ortholog test: does the melting temperature of the same protein (same KEGG orthology group) track growth temperature across species? Uses UniProt and KEGG (network) and the ProMelt CSVs. |
| `validation/validate.py` | Compares GNM flexibility on AlphaFold models with crystal structures of the same proteins. |
| `paper1/make_figures.py` | Draws the figures for the first paper draft from the result tables. Figure 1 reads `data/pilot_tpiA.csv`; figures 2 to 4 read `data/pooled_summary.csv`, `data/motion_summary.csv` and `validation/validation_results.csv`. Needs no download. |

The 11 gene families used throughout are: tpiA, adk, gmk, cmk, rnhA, efp, frr, pth, pgk, ndk, ppa. Three of them (adk, pgk, frr) are the "hinge" families, reported separately. `data/pilot_folA.csv` and `data/pilot_trxA.csv` are committed but not used by any analysis.

## Install

Developed with Python 3.9.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Run order

Run from `research/` with `../.venv/bin/python`. Steps within a group can be run in the order listed. Groups run in order, except that the figures need the main analysis, validation and motion steps to have finished.

**Get data**

1. `fetch_data.py`
2. Place the three ProMelt CSVs in `data/meltome/` (manual step, see "Before you start").

**Per-family structures** (downloads AlphaFold models; needs network; cached)

3. `pilot.py tpiA`
4. `pilot.py adk`
5. `pilot.py gmk`
6. `pilot.py cmk`
7. `pilot.py rnhA`
8. `pilot.py efp`
9. `pilot.py frr`
10. `pilot.py pth`
11. `pilot.py pgk`
12. `pilot.py ndk`
13. `pilot.py ppa`

**Main analysis**

14. `analyze.py tpiA adk gmk cmk rnhA efp frr pth pgk ndk ppa`
15. `short.py tpiA adk gmk cmk rnhA efp frr pth pgk ndk ppa`
16. `features.py tpiA adk gmk cmk rnhA efp frr pth pgk ndk ppa`
17. `encom_pilot.py`
18. `encom_all.py`
19. `pooled.py`
20. `pairs.py`
21. `motion.py`
22. `weakspots.py`

**Checks**

23. `indelcheck.py`
24. `power.py`
25. `validation/validate.py` (run from `research/validation/`; needs network)

**Melting-temperature analyses**

26. `meltome.py`
27. `calibrate.py sample`, then `calibrate.py fetch` (network), `calibrate.py features`, `calibrate.py analyze`
28. `orthologs.py` (network; run as `../.venv/bin/python -I orthologs.py`)

**Figures**

29. `paper1/make_figures.py`

Results are written to `research/data/` and figures to `research/figures/` (and `research/paper1/figures/` for the paper figures).

## What runs without downloading structures

With only `fetch_data.py` done (and no AlphaFold models), these run:

- `analyze.py`, `short.py`, `pooled.py`, `pairs.py`, `power.py`: they read the committed pilot tables and the growth-temperature table.
- `paper1/make_figures.py`: reads only committed tables.

Everything else needs AlphaFold models in `data/af/`, which `pilot.py` downloads: `features.py`, `encom_pilot.py`, `encom_all.py`, `motion.py`, `weakspots.py`, `indelcheck.py`, `validation/validate.py` and `calibrate.py`. `meltome.py` and `orthologs.py` also need the ProMelt CSVs; `orthologs.py` also needs network access to UniProt and KEGG.

## Licence

MIT. See `LICENSE`.
