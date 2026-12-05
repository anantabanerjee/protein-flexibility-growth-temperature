# Which protein signatures of thermal adaptation survive control for shared ancestry?

Code and result tables for a three-stage study of bacterial proteins (AlphaFold models, growth temperatures from Engqvist 2018):

1. **Exploratory:** 11 protein families, 17 signatures, four levels of ancestry control.
2. **Pre-specified confirmatory:** 12 tests on 57 held-out families. Plan (committed before any confirmatory fit; an author-held repository, not an external registry): `research/PREREGISTRATION.md` (commit 7ad7aee; amendment 717be73; results 877bc23).
3. **Tree-based sensitivity analysis:** generalised least squares with Pagel's lambda on the GTDB tree, with and without genome GC content, 68 families (plan: Addendum A, commit 74f1a11).

The project began as a test of protein flexibility against growth temperature. That measure failed its positive control (`research/POSITIVE_CONTROL.md`), so no conclusion about flexibility is drawn; the older flexibility scripts are kept and described below.

**Status: work in progress, not peer reviewed.**

Analysis code was written with the assistance of Claude (Anthropic) under the author's direction.

## Paper 1 pipeline (run from `research/`, in this order)

Python 3.9.6; install with `pip install -r requirements.txt`. The result tables in `research/data/` and `research/supplement/` are committed, so steps 1 to 3 (downloads, several GB) are only needed to rebuild from nothing.

| Step | Command | Output |
|---|---|---|
| 1 | `python fetch_data.py` | growth-temperature table |
| 2 | `python pilot.py GENE` (once per family) then `python signatures.py` | exploratory families and signatures |
| 3 | `python scale.py GENE ...` | held-out families (order in `data/scale_order.txt`) |
| 4 | `python confirm.py exploratory` (code test), `python confirm.py confirmatory` | `data/confirm_*` tables: the 12 primary tests |
| 5 | `python fix_p_floor.py` | applies the corrected P floor to tables written before the fix (not needed after a fresh step 4) |
| 6 | `python secondary.py lopo`, `python secondary.py sasa` | leave-one-phylum-out, apolar surface |
| 7 | `python gtdb_map.py`, `python tree.py --selftest`, `python tree.py` | species-to-tip map, self-test, tree results (needs GTDB release 232 files in `data/gtdb/`) |
| 8 | `python tree_cluster.py` | species-level intervals |
| 9 | `python referee_checks.py`, `python salt_bridge_his.py` | post hoc checks |
| 10 | `python paper1_supplement.py`, `python paper1_figures.py` | supplementary tables S1 to S9, figures |
| Tests | `python tests/test_stats.py` | 14 unit tests of the statistics and the tree cache |

**Checked from a clean clone (3 December 2026):** with only the growth-temperature table added (step 1), steps 4 and 7 (`confirm.py confirmatory`, about 5 minutes, and `tree.py`, under a minute) rewrote their tables byte-for-byte identical to the committed ones. They start from the committed feature tables and the committed pruned tree; steps 2 and 3 (downloads and feature extraction) were not rerun.

Two errors were found after the confirmatory run and fixed in commit e795070 (a P-value floor, and a tree cache that dropped 56 of 480 tips). No conclusion changed; details are in the paper.

The rest of this page describes the earlier flexibility pilot.

## Before you start

1. **Growth-temperature table (required for almost every script).** Run `research/fetch_data.py` once. It downloads `temperature_data.tsv` from Zenodo record 1175609 into `research/data/`. Without it, `analyze.py` and most scripts that import it stop with `FileNotFoundError`.
2. **Melting-temperature CSVs (only for `meltome.py`, `calibrate.py`, `orthologs.py`).** Run `research/fetch_data.py --meltome` once. It downloads `train_promelt_seq.csv`, `val_promelt_seq.csv` and `test_promelt_seq.csv` from Zenodo record 20067528 (ProMelt training and evaluation sets, "Training and evaluation datasets for the TmProt tool", CC-BY-4.0) into `research/data/meltome/`, checks each against the MD5 that Zenodo publishes, and does not overwrite existing files unless `--force` is given. See `DATA.md`.
3. **Network access.** Some scripts download data from the internet:
   - AlphaFold Database: `pilot.py` (all families), `calibrate.py` (its `fetch` step).
   - UniProt: `pilot.py`, `orthologs.py`, `validation/validate.py`.
   - KEGG: `orthologs.py`.
   - RCSB PDB: `validation/validate.py`.
   - Zenodo: `fetch_data.py` only.
   Downloads are cached in `research/data/af/`, `research/data/uniprot_cache/` and `research/validation/cache/`, so a re-run does not fetch them again.
4. **Disk space.** The AlphaFold models take about 650 MB for 3,500 models (rough estimate). The pLDDT-filtered copies in `research/data/af_filt/` add to that.
5. **Committed result tables.** `research/data/` holds the tables the scripts write, so you can read and re-plot results without re-running the pipeline. What is actually committed:
   - `pilot_<gene>.csv`: 13 gene names (the 11 analysis families, plus `folA` and `trxA`, which no analysis uses).
   - `pilot_summary.csv`: only `tpiA` and `rnhA`.
   - `short_summary.csv`: all 11 analysis families.
   - `pairs_summary.csv`: `adk`, `tpiA` and `POOLED`. The `adk` row does not match what the current `pairs.py` gives from `pilot_adk.csv` (169 species in the committed row, 383 from the current code), so regenerate it before quoting it.
   - `pooled_summary.csv`: the 11 families and the pooled rows.

   Re-running a script replaces the rows for the genes it was given (see below). `pairs_all.csv` is overwritten by every run and holds only the genes in that run.

Install first (see below), then run the commands from `research/`.

## Scripts

Run from `research/`. Each script's docstring gives its full usage and outputs.

| Script | What it does |
|--------|--------------|
| `fetch_data.py` | Downloads `data/temperature_data.tsv` (growth temperatures) from Zenodo record 1175609. With `--meltome`, downloads the three ProMelt CSVs into `data/meltome/` from Zenodo record 20067528. Checks MD5 against the Zenodo API. Does not overwrite existing files unless `--force` is given. |
| `pilot.py` | Per gene family: gets UniProt entries, matches growth temperatures, downloads AlphaFold models and computes elastic-network compliance per residue. Writes `data/pilot_<gene>.csv`. |
| `analyze.py` | Fits ln(compliance) against ln(growth temperature) for the pilot families, with bootstrap intervals, and draws the figures. |
| `features.py` | Adds other elastic network models and chemistry-aware features (salt bridges, hydrogen bonds, packing) to the pilot proteins. |
| `encom_pilot.py` | Feasibility check: amino-acid-aware ENCoM versus shape-only GNM on two families. Writes pLDDT-filtered models and `data/encom_<gene>.csv`. |
| `encom_all.py` | Runs ENCoM across all families, within-phylum slopes, sensitivity fits, and pooling. |
| `short.py` | Short version of the test, one row per gene, with a length filter. Updates `data/short_summary.csv` by gene: rows for the genes given are replaced, other genes' rows are kept. |
| `pooled.py` | Pools the within-phylum slopes across families (DerSimonian-Laird and Hartung-Knapp). |
| `motion.py` | Tests whether slow-mode motion profiles and sequence chemistry change with growth temperature. Exports `build_family()`. |
| `weakspots.py` | Per-position test: which reference positions are more or less flexible in hotter species, within phylum, with FDR control and a permutation null. |
| `indelcheck.py` | Checks whether the weak-spot positions survive when indels and length variants are removed. |
| `pairs.py` | Phylogeny-controlled test on sister pairs of close relatives at different growth temperatures (NCBI taxonomy only). Updates `data/pairs_summary.csv` by gene, as `short.py` does. Its `POOLED` row is computed only from the genes in that run, so run it with no arguments (all families) to get the pooled row over every family. |
| `power.py` | Simulation: how many species and families are needed to tell slope 0 from slope -1. |
| `meltome.py` | Describes the ProMelt melting-temperature data and checks the growth-temperature safety margin. |
| `calibrate.py` | Within-species check: do structure-based flexibility measures predict measured melting temperatures? Four steps: sample, fetch, features, analyze. |
| `orthologs.py` | Ortholog test: does the melting temperature of the same protein (same KEGG orthology group) track growth temperature across species? Uses UniProt and KEGG (network) and the ProMelt CSVs. |
| `validation/validate.py` | Compares GNM flexibility on AlphaFold models with crystal structures of the same proteins. |
| `paper1/make_figures.py` | Draws the figures for the first paper draft from the result tables. Figure 1 reads `data/pilot_tpiA.csv`; figures 2 to 4 read `data/pooled_summary.csv`, `data/motion_summary.csv` and `validation/validation_results.csv`. Needs no download. |

The 11 gene families used throughout are: tpiA, adk, gmk, cmk, rnhA, efp, frr, pth, pgk, ndk, ppa. Three of them (adk, pgk, frr) are the "hinge" families, reported separately. `data/pilot_folA.csv` and `data/pilot_trxA.csv` are committed but not used by any analysis.

### Which scripts take a list of families

Only the scripts below accept gene names on the command line. Any other script runs a fixed set of families or none.

- **Accept a list:** `analyze.py`, `short.py`, `features.py`, `pairs.py` (optional; with no names it uses every `data/pilot_<gene>.csv`).
- **One gene per call:** `pilot.py` (default `tpiA`; it reads only `argv[1]`).
- **Hard-coded to all 11 families:** `pooled.py` (its `GENES` list), `motion.py` (`GENES`), and therefore `weakspots.py` and `encom_all.py`, which import it. Passing family names to them does nothing.
- **Hard-coded to fewer families:** `encom_pilot.py` (tpiA and cmk), `indelcheck.py` (cmk and rnhA), `validation/validate.py` (tpiA, adk, rnhA, pgk, ndk).
- **Not family-based:** `power.py` (reads `data/pilot_tpiA.csv` only), `meltome.py`, `orthologs.py` (no arguments), `calibrate.py` (takes a stage name: `sample`, `fetch`, `features` or `analyze`).

`pooled.py` reads `data/short_summary.csv` for its 11 families, so run `short.py` for all 11 before it.

### Expected counts

Use this table to check a rerun. Swiss-Prot entries are the UniProt hits for the family, taken from the `<gene>: N Swiss-Prot entries` line of `research/logs/rerun_<gene>.log`. Usable species are the proteins with a growth temperature, one per species, which is the row count of the committed `data/pilot_<gene>.csv`; the logs report the same number. `analyze.py` then applies its own filters and analyses fewer species (for `ppa`, 65 of the 66 in a test rerun).

| Family | Swiss-Prot entries | Usable species |
|--------|-------------------:|---------------:|
| tpiA | 572 | 319 |
| adk | 713 | 385 |
| gmk | 329 | 194 |
| cmk | 533 | 303 |
| rnhA | 338 | 179 |
| efp | 712 | 373 |
| frr | 747 | 396 |
| pth | 761 | 391 |
| pgk | 656 | 371 |
| ndk | 654 | 357 |
| ppa | 101 | 66 |

UniProt changes over time, so a rerun may give slightly different counts. A large change should be checked before the result tables are overwritten.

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
2. `fetch_data.py --meltome` (places the three ProMelt CSVs in `data/meltome/`; see "Before you start").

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

## Licence

Code: MIT (`LICENSE`). Derived data tables: CC BY-SA 4.0 with attribution to their sources; see `research/data/LICENSE-DATA.md`, which also lists third-party data that appear only in early commit history.
