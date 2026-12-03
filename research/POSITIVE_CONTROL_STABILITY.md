# Positive control for the stability predictor (SaProt-dG, Cho et al. 2026)

Written 2026-12-03, BEFORE any measured pair values were collected and before the predictor was run on any pair. At the time of writing the lead knows only the summary numbers of Razvi & Scholtz 2006 (thermophile homologs on average 8.7 kcal/mol more stable, 31.5 C higher melting temperature) and that the predictor's output is confined to about -1 to 5 kcal/mol.

## Question
Can the predictor detect a stability difference that experiments say is there? If it cannot rank a thermophile protein above its mesophile homolog when the measured gap is large, it cannot be used to study stability against growth temperature. This is the step that was skipped for the flexibility measure in paper 1.

## Truth set
Homologous protein pairs (or families) from organisms of different growth temperature whose unfolding free energy has been measured by experiment, taken from published compilations: Razvi & Scholtz 2006 first; then, if more pairs are needed, Sawle & Ghosh 2011, Liu & LiCata 2014, Pucci & Rooman 2014 and Kumar et al. 2001. Values are taken as printed in the compilation; primary papers are not re-read at this stage (a stated limitation).

**Truth for each pair:** the sign and size of the difference in measured unfolding free energy at or near 25 C (the predictor's own conditions). Where a compilation gives stability only at another reference temperature (for example the temperature of maximum stability), that value is used and flagged. Melting temperature difference is recorded as a second truth variable.

## Eligibility (fixed now)
A pair is scorable only if both members:
1. are single-domain and monomeric in the measurement, as far as the compilation or the PDB entry says;
2. are at most 150 residues long (the predictor was trained on 60 to 80 residues and checked on domains up to about 155);
3. have a structure we can obtain: an experimental PDB entry (chain A, or the chain named in the compilation) or, failing that, the AlphaFold model of the UniProt entry;
4. differ in measured free energy by at least 1.0 kcal/mol (about the predictor's stated error of 0.8); smaller gaps are recorded but not scored.
In a family with more than two members, each thermophile (or hyperthermophile) is paired with the mesophile member of lowest growth temperature, so each protein from a hot organism is used once and the family contributes its pairs with a note that they share a reference. Exclusions are listed with reasons.

## Measurement
Predicted stability = mean over the three augmented SaProt-dG checkpoints of the unscaled output (`dg_raw`), on the structure chosen above. The scaled output is reported alongside. No tuning of any kind.

## Outcomes (fixed now)
- **Uninformative:** fewer than 8 scorable pairs. No conclusion about the instrument.
- **Pass (direction):** the predictor ranks the measured-more-stable member higher in at least 75% of scorable pairs AND a one-sided sign test gives P <= 0.05.
- **Fail:** 8 or more scorable pairs and the pass criterion is not met.
- **Secondary, reported whatever the outcome:** Spearman correlation between predicted and measured differences; the ratio of mean predicted to mean measured difference (the compression factor); the same for melting temperature differences; results split by whether an experimental or a predicted structure was used.

## Interpretation fixed in advance
- A pass means the predictor can see large between-homolog stability differences in small domains. It does NOT show it can see the much smaller, graded changes along a growth-temperature gradient, nor that it works on domains cut from larger proteins.
- Strong compression (ratio well below 1) is expected because the output range is narrower than typical measured gaps. It limits what a slope in kcal/mol per degree can mean and must be reported with any later result.
- A fail or an uninformative outcome stops stage one as designed; the decision then goes back to the PI.
- Known weakness: the truth set is small, is biased toward well-studied model proteins, and some of these proteins may have been in the training data of the base model (sequence and structure) though not of the stability head. A pass on famous proteins is weaker evidence than a pass on unseen ones.
