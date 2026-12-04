# Project 2: rethinking the approach (options memo)

Written 2026-12-04 by the lead, at the PI's request ("Rethink the approach"). Nothing here is decided; choosing a direction is the PI's call (charter: ask before direction changes). Novelty searches were run by Haiku agents (two rounds, 10 agents, abstracts only; WORKER-REPORTED). The lead checked the closest hits named below at abstract level through PubMed or Consensus. No full text has been read for any option yet.

## Why rethink
Project 2 was going to relate *predicted* protein stability to growth temperature across species (the stability-margin node). Three results this week undercut that plan:
1. **The stability predictor is weak.** SaProt-dG ranks proteins within a species by lysate Tm only weakly: partial Spearman +0.176 [+0.090, +0.260], inconclusive by the pre-set rule. It does no better than amino-acid composition, and between species it agrees with the IVYWREL fraction in the same 26 of 34 pairs (`POSITIVE_CONTROL_STABILITY_v2_RESULTS.md`). A growth-temperature trend from it could not be separated from composition.
2. **Protein-level Tm is noisy.** The same proteins measured by two methods agree poorly: Spearman 0.27, n = 227, from the TPP and LiP-MS data (log, 2026-12-02).
3. **The temperature side of the margin question is taken.** Dehouck 2008 and Cho 2026 have done it; only the effective-population-size side is open (`NOVELTY_FUNDAMENTAL.md`).

Lesson carried forward (interpretation): the program's reliable assets are exact sequence data, AlphaFold structures, the GTDB tree, the comparative-statistics pipeline (PGLS with Pagel's λ, pooling, cluster bootstrap) and the habit of pre-specification. Anything that depends on a noisy per-protein stability number is weak footing.

## The options

### G. How fast do the genomic thermometers catch up? (RECOMMENDED, revised after critique)
**Question.** Classic genome-wide thermophily signatures are reported as plain correlations across species: IVYWREL fraction (r = 0.93, 204 proteomes; Zeldovich et al., PLoS Comput Biol, doi 10.1371/journal.pcbi.0030005: Consensus dates the record 2005, the DOI volume suggests 2007, to be checked), charged-minus-polar bias, (E+K)/(Q+H), Arg/(Arg+Lys). Two questions, in this order:
1. **Decomposition (core, safe).** How much of each signature's correlation with growth temperature survives a tree-based model (PGLS with Pagel's lambda on the GTDB tree) across thousands of Bacteria? Archaea only if the power gate below is met.
2. **Adaptive lag (the new part).** How fast does each signature track a change in growth temperature? Fitted as an Ornstein-Uhlenbeck adaptation model with growth temperature as the predictor (Hansen 1997; Hansen, Pienaar & Orzack 2008), which gives a phylogenetic half-life per signature. Toki et al. 2026 proposed, without testing, that amino-acid composition lags behind fast changes in growth temperature ("Our data set is not ideal to test this idea"; lead read the full text, PMC13185595). The lag model tests that directly and asks whether signatures differ in speed (for example, RNA GC fast and proteome composition slow).

**Why this, now.**
- Paper 1 found on 11 families that IVYWREL shrinks from 0.35 to 0.14 under ancestry control and that the charged fraction disappears. G tests this at genome scale and adds a quantity nobody has measured, as far as the searches show.
- The data are exact: composition is counted, not measured. The noise and predictor problems that caused this rethink do not apply.
- Inputs are approved sources or already on disk: growth temperatures (Engqvist 2018, Zenodo 1175609; cross-check against TEMPURA and Toki's merged table, whose code is public at github.com/tsuchimatsu/OGT_prediction), the GTDB tree, and proteomes from GTDB, NCBI or UniProt.

**Novelty (worker-reported searches, 3 rounds, about 20 agents; abstracts only unless stated).**
- *Taken, so cite and do not claim:*
  - Tree-controlled GC against growth temperature: Hurst & Merchant 2001; Musto 2004; Hu et al. 2022, BMC Genomics, 681 bacteria and 155 archaea. GC is a covariate here, not a finding.
  - Convergent or independent origins of thermophily: Boussau 2008, Nature; Hobbs 2011, MBE; Groussin 2013; Catchpole 2019. The discrete "count transitions to thermophily" test is **dropped**: growth temperature is continuous, and ancestral states depend on the model (Groussin 2013 and Koldaeva 2026 disagree about the ancestral temperature).
  - Prediction of growth temperature from composition: Sauer 2019; Colette 2025 and 2026 (OGTFinder); Barnum 2024; Toki 2026 (**lead read in full**: plain Pearson correlations of signatures; tree used only for ancestral growth temperature and its trait autocorrelation; no tree regression of signatures, no OU model).
  - van den Elzen 2023 (NAR, doi 10.1093/nar/gkad560, abstract checked by the lead): YVIWREL in ribosomal proteins across 2,021 bacteria; whether a tree control was used is not stated in the abstract.
- *Apparently open:*
  - The multi-signature tree decomposition at GTDB scale. Partly open: an incremental extension of Hu 2022 from one signature to a panel, so on its own it is a replication with scale.
  - The OU lag per signature. No fitted OU or half-life model for composition against growth temperature was found. The nearest is Hao et al. 2026 (bioRxiv, OU models of GC and rRNA copy number against growth *rate*, 283 species).
  - Weak evidence: about 10 searches, Consensus capped at 3 results, and the cold-lineage study Toki cites (their reference 30) was not identified. It must be found before any novelty claim.

**Measurement and data issues found in this review (lead's observations).**
- **48% of the 21,498 entries in our growth-temperature table sit exactly at 25, 28, 30 or 37 C**, which are standard incubation settings. Toki 2026 drops such values as artefacts. G must apply the same exclusion as a pre-specified rule, plus a sensitivity analysis. **This also affects paper 1** (see below).
- Of the table's entries, 438 are Archaea, before mapping to GTDB and before the exclusion. Hu 2022 found no archaeal GC signal at 155 genomes. **Power gate:** the Archaea arm runs only if enough archaeal genomes remain after exclusions; otherwise it is exploratory or cut.
- Thermophiles cluster on the tree. Toki reports Blomberg's K = 0.16 for thermophiles against 0.04 for psychrophiles. Residual variance after the tree control may be small, so the plan must state power for the expected n.
- Computation: dense GLS at about 10^4 tips is heavy (0.8 GB matrix, cubic time). A linear-time algorithm exists (Ho & Ane 2014, implemented in R's phylolm). R is not installed here. Options: write the linear-time likelihood in Python (a known algorithm, with a test against dense GLS on a 500-tip subtree), or install R. To be decided at Stage 1.
- Mutation bias: GC-driven mutation pressure moves amino-acid composition regardless of temperature. Genome GC goes in as a covariate in every model.

**Plan sketch (nothing pre-specified yet).**
- Stage 0, cheap and needing no downloads beyond what is allowed:
  - Find Toki's reference 30; read Hu 2022 and van den Elzen 2023 in full.
  - Count genomes with a growth temperature (after the lab-default exclusion), a GTDB placement and a proteome, for Bacteria and Archaea separately.
  - Estimate the compressed download size.
- Stage 1: write and commit the analysis plan, with the signature panel fixed in advance, the exclusion rules, a held-out clade set, and the decision rules for "lag differs between signatures". Done before any signature is computed on the full set.
- Stage 2: download the proteomes (after the PI approves the exact size) and compute the signatures.
- Stage 3: the decomposition (PGLS), then the OU lag fits, then confirmation on the held-out clades.

**Stage 0 results (2026-12-04, lead).**
- **Toki's reference 30** is Lee et al. 2024, *ISME Commun*, doi 10.1093/ismeco/ycae163. **Read in full by the lead.** It is a short communication on two genera. It fits OU and jump models to growth temperature itself and compares Arg/(Arg+Lys) between clades. It fits no lag model of any signature. Its "prolonged genome-wide optimization" is a qualitative reading that G can test.
- **Hu et al. 2022**, *BMC Genomics*, doi 10.1186/s12864-022-08353-7 (PubMed abstract checked by the lead). Phylogenetic comparative GC analysis on 681 bacteria and 155 archaea. The archaeal genomic GC correlation is not significant at n = 155.
- **Bacteria**, counted with the existing taxid-to-GTDB map (GTDB release 232, bacterial tree only):
  - 9,236 distinct GTDB tips have a growth temperature;
  - **3,580 tips** remain after excluding 25, 28, 30 and 37 C, across 34 phyla;
  - of those, 372 are at 50 C or above, 170 at 60 C or above, and 131 below 20 C. The exclusion removes mesophiles almost only.
- **Archaea:** 438 in the table; 219 remain after the exclusion, 140 of them at 60 C or above. That is close to Hu's 155, so **Archaea stay exploratory**. Archaea also need the GTDB ar53 tree and metadata (GTDB is an allowed source, about 0.1 GB).
- **Download estimate.** About 0.5 to 0.6 MB per compressed bacterial proteome, so roughly **2 GB for about 3,800 genomes**, or about 5 GB if the lab-default species are also fetched for the sensitivity analysis. Estimated from typical proteome sizes, not measured. Source: NCBI Datasets, by the GTDB representative accession.

**Effort.** About 4 to 6 weeks. Downloads: roughly 3 to 6 GB compressed for 10,000 to 20,000 proteomes (a critic's estimate, unverified); probably less, since only genomes with a growth temperature are needed.

**What could kill it.**
- Toki's reference 30, or a paper the searches missed, already fits lag models.
- After the exclusions, too few independent hot lineages remain to estimate a half-life (the OU half-life is poorly identified when the predictor has strong phylogenetic signal).
- The growth-temperature table has errors that track lineage.
- **Fallback:** the decomposition alone is still a solid, replication-style paper.

### R. How reliable are proteome-wide melting temperatures? (short side paper, second choice)
**Question.** What is the replicate-level reproducibility of Meltome Tm, and how well do TPP and LiP-MS agree on the same proteins? What is the resulting ceiling for machine-learning Tm predictors trained on Meltome? It grows out of our own 0.27 finding.

**Novelty.**
- No paper found reports all three pieces.
- **Pailozian et al. 2026 (bioRxiv, TmProt) overlaps strongly.** Our Meltome training file *is* their ProMelt set. Their abstract already reports "substantial differences between proteomics- and biophysics-based Tm measurements".
- Bailey et al. (*J Am Soc Mass Spectrom*) compares TPP with LiP at the method level.
- Novelty would rest on the replicate-level ceiling alone.

**Data.** Raw Meltome data are on PRIDE, PXD011929, CC0 (per the TmProt Zenodo record; not checked on PRIDE itself). PRIDE is **not** an approved source; using it needs the PI's permission. Reprocessing mass-spectrometry curves is new territory for this program.

**Verdict.** Useful and quick only if replicate-level fitted Tm values exist in a supplement. Otherwise it is a large detour into proteomics processing. A possible later short note, not project 2.

### T. Theory: why does Tm rise more slowly than growth temperature?
**Question.** Derive the observed slope below 1 (0.62 in Dehouck 2008; 0.84 [0.64, 1.05] in our 7 species) from the Gibbs-Helmholtz stability curve plus selection holding stability near a threshold at the living temperature.

**Lead's check (toy calculation, parameters from memory, not sources).** The qualitative result comes out easily: holding stability fixed at the growth temperature gives a slope below 1. The number does not: the slope moved from +0.38 to +0.29 to −0.44 as two uncertain parameters changed. A theory paper would mostly restate the uncertainty in measured heat capacities and enthalpies.

**Novelty.** Partly done. Closest is Priklopil et al. 2025 (*J Theor Biol*, abstract only): a population-genetic model with two-state thermodynamics across thermal environments. Ghosh & Dill 2010 and Sawle & Ghosh 2011 were not re-checked in this round.

**Verdict.** Good learning material for the PI (calculus-level), weak as a paper. Could become a one-page explanation in paper 2's discussion.

### N. Does population size (Ne) set protein stability?
Open as a question: no test of independent Ne estimates against Tm or stability-linked composition was found (worker-reported). In practice it is dead:
- Few species have both Tm and Ne. Meltome has 6 prokaryotes; Bobay & Ochman 2018 has 153 species.
- Ne is tied to growth rate and GC.
- It would need the stability predictor that just failed.

**Not recommended.**

## Recommendation (lead's interpretation)
**Adopt G (decomposition plus lag) as project 2. Keep R as an optional later note; fold T into G's discussion; drop N.**

Three critics attacked the first version of this memo:
- the referee critic: reject;
- the feasibility critic: adopt with changes;
- the strategist critic: adopt with changes.

The changes are folded in above:
- the transition count is dropped;
- GC is a covariate, not a finding;
- the Archaea arm has a power gate;
- the linear-time method is required;
- the lab-default exclusion is added;
- the paper G must differentiate from is named.

The referee critic's main objection, that Toki 2026 already does the fast-shift test, came from its abstract. The full text shows Toki measures prediction *error* against shifts in growth temperature and leaves the lag itself untested. That gap is what G now targets.

**Paper 1 (correction, 2026-12-04).** An earlier version of this memo said paper 1 had not checked lab-default temperatures. That was wrong. PREREGISTRATION section 7 pre-specified a secondary analysis excluding 28, 30 and 37 C, and the draft reports it: flexibility is unchanged (−0.043 against −0.040) and the four signatures stay positive. The only gap is 25 C, which was never excluded (3.7% of bacteria). The PI approved a post-hoc rerun with 25 C added (`sens_lab_defaults.py`; result in RESEARCH_LOG).

## What the PI is asked to decide
1. Direction: G (recommended), R, T, or something else.
2. If G: permission for a proteome download of an estimated 2 to 8 GB from NCBI or UniProt. The exact figure comes after the Stage 0 count; nothing is downloaded before then.
3. Whether the paper-1 sensitivity rerun (lab-default temperatures excluded) should be done now, before posting. Lead recommends yes.
4. Whether project 2 still counts as part of the "what evolution keeps constant" program. G answers "which sequence features track temperature beyond ancestry" rather than "what is held constant".
