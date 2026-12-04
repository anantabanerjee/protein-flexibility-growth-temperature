# Positive control for the stability predictor, version 2 (redesign)

Written 2026-12-04, before SaProt-dG has been run on any protein named here. Replaces the truth set of `POSITIVE_CONTROL_STABILITY.md` (version 1, commit fb288d3), whose outcome was UNINFORMATIVE (6 scorable pairs where 8 were required). Decision to redesign: PI, 2026-12-04 (program/DECISIONS.md). This plan was attacked by three reviewer agents before it was committed (worker-reported; every point was checked by the lead, and the accepted ones are folded in below).

## What is already known, and so cannot be confirmatory
- Version 1: 6 of 6 scorable pairs in the measured direction; predicted gaps 0.27 of measured gaps (about fourfold compression); Spearman of predicted against measured gaps about 0.37 (n = 6). Those pairs are now seen and appear here only as descriptive context.
- The lead has seen the melting temperatures (Tm) used below: paper 1 used the same files to show that network flexibility measures do not predict Tm within a species (pooled partial Spearman about −0.02, on a different sample of 80 to 600 residue proteins with different controls, so not directly comparable). No stability prediction has been run on any protein below. The test is blind on the predictor side, not on the truth side.
- Design history: a first draft compared homologs across species inside sequence clusters. Two reviewer agents showed that every member of a cluster comes from a different species, so that contrast is still hot species against cold species, and a predictor that only detects thermophile composition would pass it. It is kept as secondary analysis 9.

## Question
Does SaProt-dG carry protein-specific stability information, beyond length, model confidence and amino-acid composition? Project 2 would relate predicted stability to growth temperature across species. If the predictor cannot rank one species' proteins by their measured stability beyond composition, a between-species trend from it could be composition alone, which paper 1 already measures, and project 2 would be circular.

## Truth set
- Source: Zenodo record 20067528 (ProMelt CSVs derived from the Meltome Atlas, Jarząb et al. 2020, abstract only; and ProThermDB), already in `research/data/meltome/`. Truth = lysate melting temperature (Tm) by thermal proteome profiling (Method = `Meltome/TPP` only; LiP-MS rows excluded). Each species is its own experiment, so the primary test never compares Tm across species.
- Species: the six prokaryotes in the file: Oleispira antarctica, Bacillus subtilis, Escherichia coli, Geobacillus stearothermophilus, Picrophilus torridus (an archaeon), Thermus thermophilus. Geobacillus had no AlphaFold models in paper 1's calibration (0 of 300) and none of its 62 eligible proteins is cached, so it will probably drop out. The analysis proceeds with whatever species have models; the rules below count species after that.
- Length 60 to 150 residues (Meltome `Length`). Counts before any structure filter (lead, 2026-12-04): Oleispira 69, B. subtilis 199, E. coli 302, Geobacillus 62, Picrophilus 138, Thermus 153; total 923; within-species Tm SD 4.3 to 6.9 °C.

## Structures and eligibility
- AlphaFold DB models, the same source as paper 1, fetched with the tracked wrapper of `calibrate.py` (status per accession: cached, downloaded, no_model, download_fail, retry_exhausted). Accessions that end in retry_exhausted or download_fail are retried in a later pass and never counted as "no model". Counts per status and species are reported. 201 of the 923 are cached. About 720 downloads (small files, roughly 50 to 100 MB in all) need the PI's permission first.
- Gate (as in paper 1's `pilot.py`): at least 80% of residues with pLDDT ≥ 70 and at least 50 such residues. The predictor is run on the whole model, chain A, uncut.
- Controls computed per protein: Meltome length; mean pLDDT over all residues; fraction of residues with pLDDT < 50.

## Measurement
- Predicted stability = mean over the three augmented SaProt-dG checkpoints of the unscaled output (`dg_raw`), as in version 1. Nothing is tuned. The checkpoint SHA-256 values are logged.
- Sign convention: higher output is taken to mean more stable (free energy of unfolding). Basis: the mega-scale training data use that convention (from memory of Tsuboyama et al. 2023, not re-read here), and version 1 predicted the thermophile member higher in 6 of 6 pairs. The predictor's paper could not be read (bioRxiv rate-limited, 2026-12-04). If the paper later shows the opposite convention, that is reported as a deviation, and the outcome is re-read with the sign reversed.
- Values at the output limits: the number of predictions within 0.01 of the minimum or maximum seen is reported per species.
- New script `stability_control_v2.py`; outputs `data/stability_control_v2_*.csv`. Version 1 files are not touched.

## Primary test (fixed now)
**Statistic.** Within-species partial Spearman. In each species separately, Tm, predicted stability and each control are converted to ranks (average ranks for ties). The ranks of Tm and of predicted stability are each regressed on the control ranks plus a species intercept, over all species together, and the two sets of residuals are correlated.
- **Statistic A:** controls = length, mean pLDDT, fraction pLDDT < 50.
- **Statistic B:** the controls of A plus the out-of-sample composition prediction of Tm (below).

**Composition prediction.** Ridge regression of Tm on the 20 amino-acid fractions of the full Meltome sequence (fractions standardised within species; penalty fixed at 1.0, not tuned), fitted inside each species with 5-fold cross-validation (folds drawn with seed 3). Each protein gets the prediction from the model that did not see it.

**Interval.** 95% percentile bootstrap: proteins resampled with replacement within each species, with ranks, residuals and the composition prediction recomputed in every draw (2,000 draws, seed 3, set in the new script).

**Outcomes** (species counted after the structure gate; "eligible species" = at least 50 scored proteins):
- **Uninformative:** fewer than 300 scored proteins, or fewer than three eligible species.
- **Pass:** all three of: the lower 95% bound of A is above +0.10; the lower 95% bound of B is above 0; and the point estimate is positive in at least three eligible species, with each species' A computed with ranks within that species.
- **Fail:** the upper 95% bound of A is below +0.10.
- **Inconclusive:** anything else, including A passing while B does not ("tracks Tm, but not beyond composition").

**Why +0.10 and what the rule can detect.** Below about 0.1 the predictor would explain under 1% of the rank variance in Tm within a species. That is a judgement, not from a paper, and it is measured against a noisy truth (lysate Tm is not free energy at 25 °C), so it understates the true signal. The largest correlation that free energy at 25 °C can show with lysate Tm is not known to me; no source for it is in hand. Expected sample after the gate: about 550 to 700 proteins. Operating characteristics for A at n = 600 (normal approximation on Fisher's z; lead's calculation):

| True correlation | Pass | Fail | Inconclusive |
|---|---|---|---|
| 0 | 0% | 68% | 32% |
| 0.05 | 0% | 23% | 77% |
| 0.10 | 2% | 2% | 95% |
| 0.15 | 23% | 0% | 77% |
| 0.20 | 70% | 0% | 30% |
| 0.25 | 96% | 0% | 4% |

Inconclusive is the most likely outcome for a weak but real predictor. That is intended: a weak predictor should not carry project 2.

## Secondary analyses (reported whatever the primary outcome; none can change it)
1. Per-species statistic A, with intervals.
2. Statistic A with ranks taken over all species pooled (the form used in paper 1's calibration).
3. Composition alone: within-species partial Spearman of IVYWREL fraction, charged fraction and the composition prediction with Tm; out-of-sample Spearman of the composition prediction.
4. Complexes and membranes. UniProt annotations for every eligible accession (one batched REST query: protein name, subunit comment, GO cellular component, transmembrane and signal-peptide features). Statistic A again (i) without ribosomal proteins, (ii) without any protein whose subunit comment or GO cellular-component term names a complex, (iii) without proteins with a transmembrane helix or signal peptide. Also reported: mean predicted stability of flagged against unflagged proteins.
5. Tm at the edges of the measured range. The gradient bounds of the experiments are not known to me (Jarząb 2020 read as abstract only). Reported per species: the number of tied Tm values and of values in the top and bottom 2% of that species. Statistic A again without the top and bottom 5% of Tm in each species.
6. Disorder: statistic A restricted to models with at least 90% of residues at pLDDT ≥ 70.
7. Leave one species out.
8. Compression: within-species slope of predicted stability on Tm (kcal/mol per °C), species intercepts.
9. Between-species check (version 1's design on new data). Sequence clusters (`cluster#` in the ProMelt files; clustering method not documented there) holding scored proteins from species whose growth temperatures differ by at least 10 °C (growth temperatures from `data/meltome_species.csv`). Share of such cross-species pairs in which the predictor ranks the hotter-species member higher, with an interval resampled over clusters; the same for IVYWREL fraction. Before any structure filter there are 56 multi-species clusters (142 proteins) in the eligible set. Fewer than 20 qualifying clusters after the gate: labelled uninformative. This test can be passed by composition alone and carries no weight unless the primary test passes.
10. Version 1 pairs, descriptively.

## Pre-exposure (leakage)
- The predictor's repository has a test block that loads a structure from a local `FLIP/meltome/af2_structures` folder (`utils/foldseek_util.py`, lines 101 to 102; lead checked). FLIP's Meltome benchmark is built from the same Meltome Atlas, so the authors had these data on disk. The README names its fine-tuning data as K50dG and DMSv4/v5/v7 (mega-scale stability sets), not Meltome. Whether Meltome was used for model selection or evaluation is unknown until the paper's methods are read.
- The base model (SaProt 650M) was pretrained on structure-aware sequences, probably from AlphaFold DB (not verified here). That pretraining carries no stability labels, so it is not label leakage, but the structures are not new to the model.
- If the PI permits downloading the predictor's published training sequences, every eligible protein is compared with them by shared 30-residue stretches (exact 5-mer seeds, pure Python), and statistic A is repeated without matches.
- Reading of a pass: until the paper's methods have been read and show no use of Meltome Tm in training or model selection, a pass is labelled "pre-exposure not excluded", and project 2 does not proceed on it without the PI's decision.

## What each outcome means for project 2 (fixed now)
- **Pass:** the predictor ranks one species' proteins by measured lysate stability, beyond length, model confidence and composition. It licenses looking for a growth-temperature trend with it, reported next to composition. It does not license reading slopes in kcal/mol per degree as true free-energy changes (compression), or applying it to domains cut from larger proteins (not tested here; that needs its own check).
- **Fail:** on this Tm proxy the predictor shows no protein-specific signal. The decision goes back to the PI: another predictor, a control on measured free energies, or stopping stage one. Because Tm is a proxy, a fail alone does not prove the predictor useless for free energy at 25 °C.
- **Inconclusive:** the predictor is not usable for project 2 as it stands. The PI decides whether to widen eligibility (for example 60 to 200 residues); that would be a new, separately committed plan.
- **Uninformative:** nothing about the predictor; the PI decides.

## Known weaknesses (stated now)
- Lysate Tm is not free energy at 25 °C; complexes, ligands and the lysate all affect it.
- 60 to 150 residues is above the 60 to 80 training range for most eligible proteins.
- Whole proteins only; the downstream domain-level use is untested.
- Proteins in one species are not independent (operons, paralogs, complexes), so the bootstrap interval is somewhat too narrow.
- Six species from one measurement study; Geobacillus probably absent.
- Pre-exposure not excluded unless the paper and the audit clear it.
