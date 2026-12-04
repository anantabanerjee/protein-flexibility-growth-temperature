# Project 2 (option G): analysis plan, version 2

Status: written 2026-12-04, before any proteome has been downloaded and before any signature has been computed on any genome in this study. It becomes binding once committed. Changes after that are dated addenda, labelled as such. Decision to pursue G: PI, 2026-12-04 (program/DECISIONS.md). Background and novelty: `PROJECT2_OPTIONS.md`.

Version 1 of this plan was attacked by three reviewer agents (statistics, data, referee). Their points are worker-reported; the lead checked them, accepted most, and folded them in. The main changes:
- The lag question needs **two estimators that must agree**, each tested against null simulations that include temperature error and temperature jumps.
- The IVYWREL-against-GC contrast is demoted to descriptive.
- Units, data rules, covariates, a placebo trait and a balanced split are added.

**Novelty caveat:** the searches showing no published lag estimate were abstract-level and capped (`PROJECT2_OPTIONS.md`). Nothing will be called novel without a full-text check.

## 1. Questions
- **Q1, decomposition (primary).** For five classic genome-wide thermophily signatures, does the association with optimal growth temperature (OGT) survive a tree-based model, and how much of the plain association is retained?
- **Q2, lag (primary, guarded).** Do the signatures of a species reflect the OGT of its recent ancestors beyond its own OGT? That is the signature of incomplete adaptation that Toki et al. 2026 propose and that Lee et al. 2024 describe qualitatively (both read in full). Neither estimates it.

## 2. What the lead has already seen (so cannot be confirmatory)
- **Paper 1:** the same signatures computed on 71 protein families (not whole proteomes) for overlapping species. IVYWREL and CvP keep positive slopes under the tree model; the charged fraction and (E+K)/(Q+H) shrink toward 0 within family.
- **Literature:** strong plain correlations between composition and OGT (Zeldovich, Toki, van den Elzen).
- **Files:** the OGT table, the GTDB tree and the species-to-tip map. Existing `data/` files hold per-protein features of paper 1's 71 families only. `gtdb_pruned.tree` was pruned to paper 1's species; it is not used here. No proteome-wide composition exists for any genome.
- **Counts:**
  - Before signatures: 3,252 tips after exclusions 1 to 4.
  - The split under seed 20261204 (section 5) gives 2,186 confirmatory tips (248 at 50 C or above, 69 below 20 C) and 1,066 exploratory tips.
  - Duplicate taxids in the OGT table are mostly synonyms of one record, so they cannot measure OGT error.

## 3. Data
- **OGT:** Engqvist 2018 (Zenodo 1175609), `data/temperature_data.tsv`, Bacteria.
- **Tree and metadata:** GTDB release 232: bac120 tree, and `bac120_metadata.tsv.gz` for CheckM completeness, contamination, `gc_percentage` and `protein_count`.
- **Species to tip:** `data/gtdb_species_map.csv`.
- **Proteomes:** NCBI Datasets REST API v2, protein FASTA of the GTDB representative assembly.
  - Accession = the GTDB accession without its RS_/GB_ prefix, exact version only.
  - If the request fails or the assembly has no protein annotation, the status is recorded (`not_found`, `no_annotation`, `download_fail` after 3 tries) and the tip is dropped. No gene calling is done.
  - Every archive is checked against its `md5sum.txt`.
  - One request at a time.
  - The number of tips lost per status is reported for all tips and for tips at 50 C or above.
- **Genome GC:** `gc_percentage` of the same representative genome. `gtdb_map.py`'s species-median GC is not used.

**Exclusions, in this order; counts reported at each step:**
1. OGT entries of exactly 25, 28, 30 or 37 C are removed at entry level, before any averaging.
2. Taxid with `tip_share` < 0.5.
3. Remaining entries on one tip are averaged. If they span more than 10 C, the tip is dropped; the count is reported, and it is small in Stage 0.
4. Representative with CheckM completeness < 90% or contamination > 5%.
5. Proteome rules:
   - fewer than 1,000 proteins;
   - more than 1% of residues ambiguous (X, B, Z, J);
   - more than 1% of proteins with an internal stop codon.

**Proteome content.** All records in `protein.faa`. That includes plasmid-encoded proteins: they cannot be separated from that file alone, which is a stated weakness. A terminal `*` is stripped. Proteins with an internal `*`, or shorter than 50 residues, are dropped. Only the 20 standard residues count, in both numerator and denominator; U, O and ambiguity codes are ignored.

Archaea are **exploratory only**: 219 species after exclusion 1, which needs the GTDB ar53 files. They are reported separately and are covered by no rule below.

## 4. Signatures and covariates (fixed now)
Residues of all kept proteins of a genome are pooled. Expected direction at higher OGT, with its basis:

| Signature | Definition (pooled) | Transform | Expected | Basis |
|---|---|---|---|---|
| IVYWREL | (I+V+Y+W+R+E+L)/all | none | + | Zeldovich 2007; paper 1 |
| CvP | (D+E+K+R)/all − (N+Q+S+T)/all | none | + | Suhre & Claverie 2003 (not read); paper 1 |
| EKQH | (E+K)/(Q+H) | natural log | + | Farias & Bonato 2003 (not read); paper 1 exploratory |
| Rratio | R/(R+K) | logit | + | thermophile Arg enrichment (literature; not read in full) |
| Charged | (D+E+K+R)/all | none | + | paper 1 exploratory (naive level) |

- **Covariates:** genome GC (z-scored) and log protein count (z-scored).
- **Within-set correlation:** the correlation matrix of the five signatures is reported. They overlap by construction (Charged sits inside CvP), so they are not five independent findings.
- **Placebo trait:** simulated on the confirmatory tree by Brownian motion with Pagel's λ equal to the median fitted λ of the five signatures, and no OGT effect. It runs through the whole pipeline 200 times (seed 4); its false-positive rate is reported for Q1 and Q2.
- **Secondary only:** the 20 single amino-acid fractions; a per-protein median version of each signature; and proteins of at least 100 residues only (spurious open reading frames).

## 5. Split into exploratory and confirmatory sets
- GTDB orders are assigned at random **within phylum** with NumPy `default_rng(seed)`: 25% exploratory, 75% confirmatory, rounded; phyla with one order go to the confirmatory set.
- Seed 20261204.
- **Balance rule**, checked before any signature: the confirmatory set needs at least 150 tips at 50 C or above, at least 40 below 20 C, and at least 60% of all tips. If any check fails, the seed increases by 1 until all pass. The seed used and every failed seed are reported.
- The assignment is written to `data/G_split.csv` and committed before the download.
- **Paper 1 overlap:** species that appear in paper 1's analyses are listed. Secondary: Q1 and Q2 on confirmatory tips without them.
- The exploratory set is for debugging and self-tests only. Primary tests use the confirmatory set.

## 6. Models
**Unit for tree distances.** u = the median root-to-tip distance of the bac120 tree pruned to the confirmatory tips, in substitutions per site. All half-lives and thresholds are given in u.

**Q1 (PGLS).**
- Model: signature (z-scored) ~ OGT/10 + GC + log protein count, under Pagel's λ. λ is fitted by maximum likelihood on a grid from 0 to 1 in steps of 0.01, with the covariance form of paper 1's `tree.py`.
- Reported alongside, with no change to the rule: the same model **without GC** (total effect, because GC partly responds to OGT; Hu 2022), and ordinary least squares (λ = 0).
- **Slope interval:** parametric bootstrap with λ re-estimated in every draw (grid steps of 0.05; 500 draws, seed 1). The 95% percentile interval is used. The P value comes from the same bootstrap (twice the smaller tail share, with a floor of 1/501).
- **Retention:** tree slope / OLS slope. Descriptive only, reported only when the OLS slope interval excludes 0.

**Q2: two estimators. Both are needed (section 7).**
- **(E1) Relatives' temperature.** Q1's model plus an extra predictor, OGTrel: the mean OGT of the focal tip's nearest relatives. That is the tips in the smallest clade around it holding at least 3 other tips with an OGT, focal tip excluded, weighted by 1 / patristic distance. The coefficient on OGTrel, b_rel, is the lag statistic. Under complete adaptation, relatives' OGT adds nothing once the tip's own OGT and the tree are in the model.
- **(E2) OU half-life.** Hansen, Pienaar & Orzack (2008): the signature follows an Ornstein-Uhlenbeck process towards an optimum linear in OGT; OGT is Brownian motion. The likelihood is conditional on the observed tip OGT, with the design factor ρ_i = 1 − (1 − e^(−α t_i)) / (α t_i), where t_i is the root-to-tip distance. GC and log protein count are direct covariates.
  - The half-life t½ = ln 2 / α is profiled on 60 log-spaced values from 0.001u to 10u. A profile censored at either end is reported as censored.
  - The equations are written out in `g_ou.py`'s header before coding.
- **Why two.** E1 is model-light; E2 is the standard model. Both can be fooled by error in OGT (noisy own OGT makes relatives' OGT informative), so section 7 tests both against simulated nulls that contain that error.

**Self-test of E1 and E2** (before the confirmatory run, on the confirmatory tree):
- Recovery: data simulated at known t½ of 0.5, 1 and 4 times the threshold h* (section 7), with intercepts and slopes set to the exploratory-set estimates; 200 data sets each, seed 2.
- E2 passes if the 95% interval covers the truth in at least 88% of data sets at every value (exact binomial lower bound for 200 draws at 95%) and the median estimate is within a factor of 1.5 of the truth.
- If it fails, E2 is reported descriptively and Q2 rests on E1 alone, labelled "single estimator".
- **Null and misspecification sets**, 200 each, simulated with no lag (instantaneous adaptation):
  - (a) no OGT error;
  - (b) OGT error with SD 2, 4 and 6 C, independent between tips;
  - (c) the same error SDs, lineage-structured (Brownian on the tree, 50% of the error variance);
  - (d) OGT evolving by jumps: a compound Poisson process with the same tip variance.
- From these, the false-lag rate of each estimator is reported at its decision threshold.

## 7. Primary tests (confirmatory set)
The Holm family is fixed now at 10 tests: 5 for Q1 and 5 for Q2, whatever any gate does. A test that is not run counts as not confirmed, with P = 1. All P values are two-sided except where stated.

**Q1 (5 tests).** A signature "survives ancestry control" if all of these hold:
- (i) the 95% bootstrap interval of the PGLS slope, with GC, excludes 0 in the expected direction;
- (ii) its Holm-adjusted P is at most 0.05;
- (iii) the slope without GC has the same sign with an interval excluding 0;
- (iv) the slope keeps its sign, and at least 50% of the full estimate, when each of these is left out in turn: each phylum holding at least 5% of confirmatory tips, and each GTDB family holding at least 10 confirmatory tips at 50 C or above.

**Q2 (5 tests).**
- **Threshold h\*:** the median patristic distance between each confirmatory tip and its nearest neighbour on the tree. In words, "the signature has not caught up within a typical sister-species divergence". It is computed from the tree before any signature.
- **Rule.** A signature "lags OGT" if all of these hold:
  - (i) E1: b_rel is above 0 in the expected direction, with a one-sided P (parametric bootstrap under the fitted no-lag model, 500 draws, seed 5) whose Holm-adjusted value is at most 0.05;
  - (ii) E1: the observed b_rel exceeds the 95th percentile of b_rel under null set (c) at an OGT error SD of **4 C**;
  - (iii) E2: the lower 95% profile bound of t½ is above h\*, unless E2 failed its self-test;
  - (iv) E2: t½ exceeds the 95th percentile of t½ under null set (c) at 4 C and under null set (d), unless E2 failed its self-test.
- **Break-even error:** the OGT error SD at which the observed b_rel would equal the null 95th percentile is reported for every signature, so readers can judge how much error the result tolerates.
- **Placebo:** if the placebo trait shows a false-positive rate above 10% for Q1 or Q2, that question's results are labelled "pipeline not calibrated" and are not claimed.

## 8. Secondary analyses (cannot change a primary result)
1. Q1 and Q2 on the exploratory set, and on both sets together.
2. Q1 and Q2 with topology-only branch lengths (all set to 1). The GTDB tree is built from 120 marker proteins whose composition may itself bias it.
3. Q1 and Q2 without paper 1's species.
4. Toki-style check: the signature residual against genus-level dOGT (squared-change parsimony), for species with |dOGT| of at least 10 C.
5. Per-protein-median signatures; proteins of at least 100 residues; the 20 single fractions under Q1 (Benjamini-Hochberg).
6. IVYWREL against GC half-life: descriptive only. GC is mutation-driven, so it is not a like-for-like comparison.
7. Archaea (exploratory).
8. Lab-default species added back: only if the PI approves the extra download.

## 9. Power and operating characteristics
- Computed by simulation before the confirmatory run, on the confirmatory tree, with the exploratory-set estimates.
- **Q1:** power at slopes of 0.05, 0.1 and 0.2 SD per 10 C (200 data sets each, seed 6).
- **Q2:** power of the full rule at t½ = h\*, 2h\* and 4h\* in the presence of OGT error with SD 4 C (lineage-structured).
- Written to `data/G_power.csv` and summarised in `G_RESULTS.md` before the primary results are shown.
- If the Q2 power at 4h\* is below 50%, Q2 is labelled "underpowered" in advance, and a negative result is reported as uninformative, not as evidence of no lag.

## 10. Known weaknesses (stated now)
- OGT is curated from culture records; the error size is unknown. The break-even error makes the dependence explicit.
- Branch lengths are substitutions, not time.
- Unannotated genomes are dropped, which favours well-studied taxa; losses among hot tips are reported.
- Plasmid proteins are included.
- Missing covariates: no membrane-protein fraction, lifestyle or host association.
- Hansen's model assumes Brownian OGT. Lee 2024 found jump models fit best for one genus; null set (d) probes this.
- Signatures overlap by construction, and Holm across correlated tests is conservative.

## 11. Outputs
- **Scripts:**
  - `g_data.py`: split, download, QC, signatures. Signatures are computed only after this plan and `G_split.csv` are committed.
  - `g_ou.py`: E2 and the self-tests.
  - `g_analysis.py`: Q1, E1, nulls, power, secondaries.
- **Results:** tables `data/G_*.csv` and one record, `G_RESULTS.md`.
- **Raw data:** proteomes in `data/proteomes/`, git-ignored. Only per-genome amino-acid count tables are kept in the repository.
