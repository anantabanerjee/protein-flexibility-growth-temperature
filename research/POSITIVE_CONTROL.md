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
