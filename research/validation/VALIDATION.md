# Validation: AlphaFold models versus crystal structures for GNM flexibility

## Question

Does the flexibility we compute from an AlphaFold-predicted shape agree with the flexibility computed from an experimentally solved crystal structure of the same protein? If it does, AlphaFold models can be used in the temperature study without a separate experimental check for each protein.

## What was done

1. **Candidates.** I took the proteins of five families (triosephosphate isomerase `tpiA`, adenylate kinase `adk`, RNase H `rnhA`, phosphoglycerate kinase `pgk`, nucleoside diphosphate kinase `ndk`) from the pilot tables in `../data/pilot_<gene>.csv`. I kept only those whose AlphaFold model was already in `../data/af/`. That gave 1,123 candidates.
2. **Crystal match.** I asked UniProt which of the 1,123 accessions carry any PDB cross-reference. Thirty-six did. For each of those, I queried the UniProt REST entry (one request at a time, 0.3 s pause) and kept X-ray entries with resolution at or below 3.0 Å and a chain covering at least 70% of the UniProt sequence. I ranked them by resolution, then by coverage, and tried the best three.
3. **Chain choice.** I used the first chain letter that UniProt lists for the entry. I downloaded the coordinate file from `files.rcsb.org` into `cache/pdb/`.
4. **Pairing.** I aligned the crystal chain's C-alpha sequence to the full AlphaFold sequence with a local Biopython alignment (BLOSUM62). I required at least 90% identity over aligned residues and at least 50 aligned residues.
5. **Measurement.** On the paired residues only, and only where the AlphaFold pLDDT is at least 70 (the same cut as `pilot.py`), I computed:
   - the mean GNM compliance of the crystal chain,
   - the mean GNM compliance of the AlphaFold model,
   - the per-residue Pearson correlation between the two compliance profiles,
   - the C-alpha RMSD after Kabsch superposition.

   The GNM function is copied unchanged from `pilot.py` (cutoff 7.3 Å, Kirchhoff matrix, pseudo-inverse diagonal). I did not import `pilot.py` and did not run it.

The script is `validate.py` in this folder. The per-protein results are in `validation_results.csv`, and the rejected candidates with their reasons are in `selection_log.csv`. The figure is `validation.png`.

I first wrote a different version of `validate.py` that searched the RCSB and added B-factor and temperature analyses. It did not match this brief, so I replaced it and deleted its cache.

## Results

**Sample.** 35 protein pairs. Families: tpiA 15, adk 10, rnhA 5, pgk 4, ndk 1. Organism growth temperatures: 3 cold (below 25 °C), 20 mesophilic (25–45 °C), 12 thermophilic (above 45 °C). Crystal resolution ranged from 1.30 to 2.80 Å (median 2.00 Å).

**Agreement of mean compliance.**
- Pearson r between crystal and AlphaFold mean compliance is 0.855 (p = 6e-11).
- Spearman rho is 0.904 (p = 9e-14).
- Without the one outlier discussed below, Pearson r is 0.929 and Spearman rho is 0.911 (34 pairs).

**Ratio AlphaFold / crystal.**
- Mean 0.977, SD 0.046, median 0.984, range 0.787 to 1.058.
- Mean absolute difference 3.4%, largest 21.3%.
- So AlphaFold gives compliances about 2% lower than the crystal on average, with a spread of about 5%.

**Per-residue profiles.** The median Pearson correlation between the crystal and AlphaFold per-residue compliance profiles is 0.970 (interquartile range 0.951 to 0.977). The lowest is 0.796.

**Geometry.** Median C-alpha RMSD after superposition is 0.69 Å (mean 0.95 Å, maximum 6.67 Å).

**Temperature dependence.** The ratio AlphaFold / crystal shows no detectable trend with growth temperature. Spearman rho against growth temperature is 0.130 (p = 0.46). The slope of log(ratio) against temperature is +0.0004 per °C (p = 0.31). Without the outlier, rho is 0.136 (p = 0.44). With only 3 cold and 12 hot organisms, this test has little power to detect a small trend.

**Outlier.** UniProt Q9KTB7 (crystal 4NP6, adenylate kinase family) has an RMSD of 6.67 Å and a profile correlation of 0.80. Its crystal compliance is 0.307 against 0.241 for the model. I did not investigate the cause. A large domain or lid rearrangement, which adenylate kinases are known for, is a likely explanation, but I have not checked it against the structure.

## Limits

- **Sample size and selection.** Only 36 of 1,123 candidates had a PDB cross-reference in UniProt, so the sample is what UniProt provides, not a random draw. It is weighted toward well-studied organisms. Cold-adapted proteins are scarce (3 pairs), so the temperature conclusion is weak.
- **Family balance.** The ndk family has one pair, which says nothing about ndk on its own.
- **Monomer chains from oligomers.** I used one chain of each crystal. For 22 of the 35 entries, UniProt maps that chain to two or more copies in the asymmetric unit, so the chain was taken out of a dimer, trimer or larger assembly. Contacts across copies are absent from the calculation, while the AlphaFold model is a monomer.
- **Ligands and partners.** 26 of the 35 crystal entries contain bound ligands, ions or cofactors (for example ADP, AMP, sulphate, magnesium). They are not in the GNM. AlphaFold models are apo.
- **Missing loops.** Crystal chains are only the modelled residues. Disordered loops and tails are absent, so the crystal network has gaps where the model has residues. Common residues are only those present in both, which can drop several residues per protein.
- **Confidence filter.** Residues with pLDDT below 70 in the model were removed, following `pilot.py`. This can remove the flexible regions that matter most for the comparison.
- **Conformational state.** A crystal captures one state. AlphaFold also predicts one state. For proteins with large domain motions, such as adenylate kinase, a mismatch in state is a mismatch in flexibility and is not an error in the model.
- **Resolution.** Crystals were limited to 3.0 Å or better, and the median is 2.0 Å. Coordinate error at lower resolution would add noise to the crystal side of each comparison. I did not quantify that effect.

## What this does and does not show

Within this sample, the GNM compliance computed from an AlphaFold model tracks the compliance computed from a crystal structure closely. The typical difference is a few percent, and the per-residue profiles agree well. This supports using AlphaFold models for the flexibility measure in this study, for proteins whose predicted structure is confident and whose fold is not known to change shape a great deal.

It does not show that AlphaFold is equally reliable for every protein. It does not show that the error is independent of temperature across the full range, because the sample has few cold-adapted proteins. It also does not check flexibility against experimental B-factors, which this comparison did not measure.
