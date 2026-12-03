# Positive control for the network flexibility measure: plan

Written 2026-12-02, before the reference data were downloaded or looked at. The git commit that adds this file is the timestamp.

## Why this is needed
Our flexibility measure (Gaussian-network compliance on a single predicted structure) shows no trend with growth temperature. That only means something if the measure can detect flexibility differences between related proteins when they exist. So far we have not shown that it can.

## In plain words
Another group (Kontopoulos et al. 2025, Evolution Letters) ran long, detailed computer simulations of the same enzyme, adenylate kinase, from 70 species and measured how much each one wobbles. Their method is far more expensive and more trusted than ours. If our cheap measure ranks those proteins in roughly the same order as their simulations do, it can see real differences. If it cannot, our "no trend" result says little.

How this can fail as a test: their simulations are also a model, not an experiment; they started from homology models (Phyre2) where we use AlphaFold; adenylate kinase is a hinge enzyme, the hardest case for a static measure; and it is one protein family.

## Reference data
`ADK_characteristics.csv` from the authors' deposit, Figshare doi 10.6084/m9.figshare.28436891 (about 4 KB). Figshare is not on the list of approved download sources, so this needs the PI's approval. Reference variable: the per-protein mean root-mean-square fluctuation of alpha carbons (RMSF) from their simulations (10 replicates of 200 ns each, per the paper, full text read).

Important design fact from their methods: the simulation temperature differed between their four thermal groups. RMSF values are therefore only comparable inside a group.

## Our measure
The same code as the paper (`pilot.gnm`, C-alpha, 7.3 Å, pLDDT filter) applied to the AlphaFold model of the same UniProt entry. If the file gives no accession, the reviewed adenylate kinase of the same species is used. Unmatched proteins are dropped and counted. Trimeric archaeal enzymes are excluded, because we model single chains.

## Test, fixed in advance
- Both ln(compliance) and RMSF are residualised on thermal group (as fixed effects) and on ln(chain length), the covariate used throughout our paper.
- Statistic: Spearman correlation between the two residuals.
- Interval: 95% bootstrap over proteins, 2,000 draws, seed 0.
- **Detects** if the lower bound is above 0.
- **Fails to detect** if the upper bound is below 0.3.
- Otherwise **inconclusive**.
- Reported alongside, without a rule: the same correlation without the length adjustment, and inside each thermal group.

## Consequences, fixed in advance
- Detects: the flexibility result stays in the paper, with this correlation quoted as the measure's demonstrated sensitivity.
- Fails to detect: the flexibility result is reported as uninformative with this instrument, the section is cut to a short paragraph, and the title and abstract rest on the signature results only.
- Inconclusive: said so in the paper; a second control is sought (thermophile and mesophile pairs with experimentally measured rigidity differences and crystal structures in the PDB).

---

# Control B: pairs with experimentally measured rigidity differences

Added 2026-12-02. The control above (Kontopoulos simulations) could not be run: Figshare refused automated download and the PI chose to use a different control. It remains the better test and can still be run if the two files are obtained. Control B was planned before the list of pairs was compiled and before any structure was analysed.

## In plain words
For a small number of protein pairs, one from a heat-loving organism and its relative from a moderate one, experimenters have measured directly which of the two is stiffer at the same temperature (for example by watching how fast hydrogen atoms swap with the surrounding water, or by neutron scattering). These are real measurements, not simulations. For each pair we ask our measure which protein it thinks is stiffer and count how often it agrees with the experiment.

How this can fail as a test: there are only a handful of such pairs; experiments measure flexibility on different time scales and sometimes disagree with each other; crystal structures may contain ligands or differ in assembly state; and our measure sees one chain only.

## Pairs
Compiled by a literature worker under a written brief: homologous proteins from organisms of different growth temperature, flexibility measured experimentally at a common temperature (hydrogen exchange, neutron scattering, NMR relaxation, quenching, proteolysis), experimental structures of both in the PDB. A pair enters the test only if (i) the direction of the measured difference is stated in a paper read in full, or quoted from its abstract, (ii) the direction is unambiguous (pairs reported as "no clear difference" or "region-dependent" are listed but not scored), and (iii) both PDB entries are verified against the RCSB record. The inclusion decisions are made and written down before any compliance value is computed.

## Our measure
`pilot.gnm` (C-alpha, 7.3 Å cutoff), compliance = mean diagonal of the pseudo-inverse, on one chain of each crystal structure (the first protein chain; all modelled residues, no pLDDT filter since these are experimental structures). Because compliance depends on chain length, the prediction for a pair is made on the length-adjusted value: ln(compliance) minus b × ln(length), with b taken from the pooled within-family regression of ln(compliance) on ln(length) in our 68 families (estimated before the pairs are scored). Our measure "calls" the protein with the higher adjusted compliance the more flexible one.

## Test, fixed in advance
- Statistic: the number of scored pairs where our call matches the experiment.
- One-sided exact binomial test against 50% (chance).
- **Detects** if p ≤ 0.05.
- **Fails to detect** if agreement is 50% or lower with at least 8 scored pairs.
- Otherwise **inconclusive**. With fewer than 5 scored pairs the control is declared uninformative, whatever the count.
- Reported alongside, without a rule: the same count on AlphaFold models of the same proteins, and the raw (not length-adjusted) call.

## Consequences, fixed in advance
- Detects: the flexibility result stays, with this agreement quoted as the evidence of sensitivity and its small sample size stated.
- Fails to detect, inconclusive or uninformative: the flexibility result is reported as uninterpretable for lack of a demonstrated instrument, the section is cut to a short paragraph, and the title and abstract rest on the signature results. (Stricter than for the first control, because a small test that does not clearly pass gives no positive evidence.)
