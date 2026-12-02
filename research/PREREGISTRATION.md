# Preregistered confirmatory analysis: thermal-adaptation signals under ancestry control

Written 2026-12-02, before any regression, plot or summary statistic was computed on the confirmatory families. The git commit that adds this file is the timestamp. Approved by the principal investigator on 2026-12-02.

## 1. In plain words

We looked at 11 protein families and found patterns. Because we chose how to analyse them while looking at them, those patterns could partly be luck or wishful choices. This document fixes, in advance, exactly which patterns we expect to see again in 60 families we have downloaded but not analysed, and exactly how we will test each one. If a pattern shows up again under rules written before we looked, it is much harder to explain away. If it does not, we say so.

How this can still fail: the method itself has known gaps (section 9). Preregistration protects against fooling ourselves with flexible choices. It does not make a weak measurement strong.

## 2. Status of the data at the time of writing

- **Exploratory set (already analysed):** tpiA, adk, gmk, cmk, rnhA, efp, frr, pth, pgk, ndk, ppa. Also touched during development and therefore excluded from the confirmatory set: folA, trxA, pcm, argR.
- **Confirmatory set:** the 60 families listed in `data/confirmatory_families.txt`. They are every family that the download script finished (status=ok in `logs/scale.log`) before it stopped at its size limit, in an order fixed beforehand (`data/scale_order.txt`), minus pcm and argR. No family was chosen or dropped on the basis of its results.
- **Fingerprints:** SHA-256 of each family's table is in `data/confirmatory_sha256.txt` (the SHA-256 of that file begins d8db063c82bb). The growth-temperature table's SHA-256 begins af44bf0d92f9.
- **What has been seen of the confirmatory data:** the download log (per family: number of entries, species, structures kept, megabytes), and the header plus one data row of one table (eno), shown while checking the file format. Nothing else. No fit, plot, mean or correlation has been computed on these 60 families.
- The download script computes each protein's network flexibility as it stores the table. It runs no comparison with temperature.

## 3. Fixed processing (identical to the exploratory analysis)

Unchanged code at this commit: `pilot.py`, `analyze.py`, `short.py`, `pooled.py`, `signatures.py`.

- Structures: AlphaFold models; residues with pLDDT below 70 removed; a protein is kept if at least 80% of residues and at least 50 residues remain.
- Flexibility: Gaussian network model on C-alpha atoms, 7.3 Å cutoff; compliance = mean diagonal of the pseudo-inverse of the contact matrix.
- Growth temperature: Engqvist 2018 table, as merged by `analyze.load`.
- Bacteria only (except level L1 below); proteins more than 15% from the family's median length are dropped.
- A family enters a test only if it passes the existing rules (at least 30 Bacteria after the length filter; a group needs at least 3 species to count). Families that fail are listed, not replaced.
- **Flexibility fit:** ln(compliance) on ln(growth temperature in kelvin) with ln(length) as covariate and phylum fixed effects (`short.py` fit c).
- **Signature fits:** each signature is z-scored within its family; slope per 10 °C. L1 = all prokaryotes, simple slope. L4 = Bacteria, length filter, ln(length) covariate, fixed effects for taxonomic family (`signatures.family_fit`).
- **Pooled estimate:** DerSimonian-Laird random-effects mean across families, with each family's standard error from the existing 2,000-draw bootstrap (seed 0) (`pooled.pool`).

## 4. Primary inference: species-cluster bootstrap

The same species appear in many families, so family estimates are not independent and the usual pooled interval is too narrow. The primary interval therefore resamples species, not proteins:

1. Draw species (the `taxid` column) with replacement from all species present in the confirmatory set; 5,000 draws; seed 1.
2. In each draw, every family is rebuilt from the drawn species (a species drawn twice counts twice), every family estimate is recomputed, and the pooled value is the weighted mean using the weights from the full sample. A family whose fit is undefined in a draw is left out of that draw.
3. 95% interval = 2.5th to 97.5th percentile of the pooled values. Two-sided p-value = 2 × the smaller tail fraction beyond the null value, never reported below 1/5,001.
4. Equivalence tests use the 90% interval (two one-sided tests at 5%).

New code for this (`confirm.py`) will be written and tested on the exploratory families only, and committed, before it is run on the confirmatory set.

## 5. Primary hypotheses and tests (12 tests)

Directions are fixed from the exploratory results. "Pooled" always means across the confirmatory families only.

**T1. Fold flexibility does not follow the corresponding-states prediction (H1).**
- T1a: pooled within-phylum slope differs from −1. Confirmed if the 95% interval excludes −1.
- T1b: pooled slope is equivalent to 0 within ±0.25. Confirmed if the 90% interval lies inside [−0.25, +0.25].

**T2. Ancestry control removes most of the naive signal for three classic signatures (H3).** For charged fraction (`frac_charged`), the (E+K)/(Q+H) ratio (`ek_qh`) and alanine fraction (`frac_ala`): attenuation A = s × (pooled L1 − pooled L4), with s = +1, +1, −1 respectively (the sign of the exploratory naive effect). L1 and L4 are recomputed in the same bootstrap draw. Confirmed, per signature, if the 95% interval of A lies above 0. Three tests.

**T3. Four signatures persist under the strictest control (H4).** Pooled L4 slope is positive for IVYWREL fraction (`ivywrel`), charged-minus-polar bias (`cvp_bias`), proline fraction (`frac_pro`) and salt bridges per 100 residues (`salt_bridges_per100`). Confirmed, per signature, if the 95% interval lies above 0. Four tests.

**T4. Compactness does not change with growth temperature (H5).** Pooled L4 slope is equivalent to 0 within ±0.05 family standard deviations per 10 °C for contacts per residue (`contacts_per_res`), normalised radius of gyration (`rg_over_n13`) and relative contact order (`rel_contact_order`). Confirmed, per signature, if the 90% interval lies inside [−0.05, +0.05]. Three tests. (±0.05 per 10 °C means a 40 °C difference in growth temperature shifts the measure by less than a fifth of its spread within a family.)

**Multiplicity.** Holm correction across all 12 p-values at 0.05. A test is "confirmed" only if it passes after correction. Uncorrected intervals are reported alongside.

## 6. What each outcome will be called

- Confirmed after correction: "confirmed in an independent, preregistered set of N families".
- Right direction, not significant after correction: "not confirmed; direction consistent".
- Wrong direction, or an equivalence interval that leaves its bounds: "not confirmed", and the exploratory claim is withdrawn or weakened in the paper.
- T1 wording is limited in every case to "no detectable trend with this measure". Whether the measure can detect real flexibility differences is a separate question (section 9) and T1 does not answer it.

All 12 results are reported whatever they are.

## 7. Secondary analyses (reported, labelled secondary, no confirmatory claim)

- All 17 signatures at all four levels, with the false-discovery rate controlled (Benjamini-Hochberg) across the non-primary ones.
- The within-phylum level (L3) for every primary signature.
- Excluding species at the default laboratory temperatures 28, 30 and 37 °C.
- Leaving out one phylum at a time.
- The conventional Hartung-Knapp intervals, for comparison with the exploratory paper draft.
- Exploratory and confirmatory sets combined: descriptive only.

## 8. Deviations

Any departure from this document (a bug fix, a family that cannot be processed, a changed threshold) is recorded in `RESEARCH_LOG.md` with the reason and the date, and listed in the paper. If a bug is found in the fixed code after results are seen, results are reported both with and without the fix.

## 9. Known limitations this plan does not fix

- **Relatedness inside groups.** Species within a phylum or a taxonomic family are still related to different degrees. Fixed effects and a species bootstrap do not model that. A tree-based model is planned once a species tree is approved as a data source; it will be reported as a separate, later analysis.
- **Genome composition.** GC content shifts amino-acid usage and may travel with growth temperature. Not controlled here; planned with the tree.
- **Instrument sensitivity.** The spread of ln(compliance) inside a family is small (0.02 to 0.09 in the exploratory set). A flat slope may partly reflect a measure that cannot move. A positive control is planned separately.
- **Noisy temperatures.** About 40% of species sit at default laboratory values, which biases slopes toward zero. The secondary analysis in section 7 probes this but does not remove it.
- **Predicted, single-chain structures.** Salt bridges and contacts come from AlphaFold models without partners or ligands.
- **Family selection.** Families are single-gene, well-annotated, mostly housekeeping proteins from reviewed UniProt entries. Results may not transfer to other protein classes.

## Amendment 1 (2026-12-02, before any confirmatory analysis was run)

While testing `confirm.py` on the 11 exploratory families, the species-cluster interval for the flexibility slope came out narrower than the conventional across-family interval ([+0.01, +0.11] against [−0.04, +0.15]). The reason: resampling species treats the set of families as fixed, so it does not carry the uncertainty that comes from families differing from one another. Each interval misses something the other covers.

Stricter rule, replacing the last sentence of "Multiplicity" in section 5: a test is **confirmed** only if (i) the species-cluster interval meets its criterion, (ii) its Holm-corrected p-value is at most 0.05, and (iii) the across-family interval meets the same criterion. The across-family interval is the Hartung-Knapp interval of the pooled estimate (95% for T1a and T3, 90% for T1b and T4); for T2 it is the 95% t-interval of the per-family attenuation s × (L1 − L4), with families as the units.

Also recorded: the feature table built by `confirm.py` leaves out the apolar-surface signature (slow to compute, secondary only). It will be added later as a secondary result. No confirmatory data had been analysed when this amendment was written.

**Code check before the run (2026-12-02).** `confirm.py` was tested on the 11 exploratory families only. A bug was found and fixed in that test: saving the feature table rounded taxonomy ID numbers above one million, which merged a few unrelated taxonomic families. After the fix, two runs give identical output, and the 704 per-family estimates match the earlier audit to five decimal places. Per-family standard errors differ slightly from the earlier audit because the bootstrap depends on row order. Known quirk kept as is: a family with very few species at the within-family level can get an enormous standard error and so almost no weight.

## Addendum A: tree-based and GC-controlled robustness analysis

Written 2026-12-02 **after** the 12 primary results were seen and **before** any tree-based fit was run. It is therefore not confirmatory. Its purpose is to test whether the primary conclusions survive the two limitations named first in section 9. The species tree and genome GC content come from GTDB release 232 (bac120 tree and metadata; CC BY-SA 4.0).

**In plain words.** Species are not independent data points: close relatives resemble each other because they share ancestors. The primary analysis handled this crudely, by comparing only within a phylum or taxonomic family. Here the actual tree is used. Two species that split recently are treated as nearly one observation; two that split long ago count as nearly two. How it can fail: the tree can be wrong, some of our species are missing from it, and the model assumes traits drift along branches in a simple way.

**Data.** Both sets (11 exploratory and 57 confirmatory families), reported separately and together. Bacteria only, same length filter. A species is mapped to a tree tip through its NCBI species ID (`gtdb_map.py`); unmapped species are dropped and counted. Proteins that share a tip are averaged, so each tip appears once per family.

**Model, per family and per quantity.** Generalised least squares of the quantity on growth temperature with ln(length) as covariate. The covariance between two tips is λ × (branch length they share from the root) plus (1 − λ) on the diagonal, scaled to unit mean diagonal. λ (Pagel's lambda, between 0 and 1) is chosen by maximum likelihood on a grid of 0.05. λ = 0 reproduces ordinary regression; λ = 1 is pure drift along the tree. No taxonomic fixed effects. Flexibility: ln(compliance) on ln(temperature in kelvin). Signatures: z-score within family, per 10 °C.

**Two versions.** (A) as above. (B) with genome GC% added as a covariate.

**Pooling.** DerSimonian-Laird mean with Hartung-Knapp interval across families, as in the secondary table.

**What will be called "survives".** Using the pooled interval from version B on all families together: flexibility, 95% interval excludes −1 and 90% interval inside ±0.25; the four persisting signatures, 95% interval above 0; the three compactness measures, 90% interval inside ±0.05. For the three attenuated signatures (charged fraction, EK/QH, alanine) the tree-based slope is reported next to the naive one without a pass/fail rule. All 17 quantities are reported in both versions.
