# Protein flexibility and growth temperature across bacteria

**Question.** Does the backbone flexibility of a protein family track the growth temperature of the organism it comes from, across bacteria? The corresponding-states hypothesis predicts that thermal motion at each organism's own growth temperature is roughly constant, so a flexibility measure should fall as 1/T on a log-log plot (slope -1). If the protein's stiffness does not adapt at all, the slope is 0. The analysis fits that slope, using structure-based elastic network models on AlphaFold models, and checks it against phylogeny-controlled comparisons.

**Status: work in progress, not peer reviewed.**

Analysis code was written with the assistance of Claude (Anthropic) under the author's direction.

## Scripts

Run from `research/`, in this order. Each script's docstring gives its full usage and outputs.

| Script | What it does |
|--------|--------------|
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
| `validation/validate.py` | Compares GNM flexibility on AlphaFold models with crystal structures of the same proteins. |
| `paper1/make_figures.py` | Draws the figures for the first paper draft from the result tables. |

## Install

Developed with Python 3.9.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Reproduce

Some inputs are not in this repository (third-party data and cached downloads). See `DATA.md` for where each comes from and how to place it.

```bash
cd research
../.venv/bin/python pilot.py tpiA          # repeat for each gene; downloads AlphaFold models
../.venv/bin/python analyze.py tpiA
# then the remaining scripts in the table order
```

Results are written to `research/data/` and figures to `research/figures/`.

## Licence

MIT. See `LICENSE`.
