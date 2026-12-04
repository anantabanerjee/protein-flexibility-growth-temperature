# Positive control v2 for the stability predictor: results

Run 2026-12-04, under the plan `POSITIVE_CONTROL_STABILITY_v2.md` (commit f243980, fixed before any prediction). Script `stability_control_v2.py` (5f12207; the only change after the run is cff0380, renaming a column that crashed secondary analysis 9; no statistic changed). Summary table: `data/stability_control_v2_summary.csv`.

## Verdict: INCONCLUSIVE (by the plan's rule)
- Statistic A (within-species partial Spearman of predicted stability with Tm; controls length, mean pLDDT, fraction pLDDT < 50): **+0.176, 95% interval +0.090 to +0.260**, n = 746. The pass rule needed the lower bound above +0.10. It is 0.010 short. The fail rule needed the upper bound below +0.10; it is far above.
- Statistic B (A plus the cross-validated composition prediction): +0.100 [+0.018, +0.164]. Its lower bound is above 0, as the pass rule required.
- Point estimate positive in 5 of 5 eligible species.
- Independent check (Haiku agent, own code from the plan text, worker-reported and compared by the lead): A, its interval and all five per-species values reproduced to 3 or 4 decimals; verdict confirmed. B came out at 0.112 there. Cause found by the lead: only the random split into cross-validation folds differs. Over fold seeds 1 to 10, B ranges 0.100 to 0.130 in the script and 0.107 to 0.123 in the independent code. Seed 3 (pre-specified) is at the low end. B therefore carries about ±0.015 of fold noise that its bootstrap interval only partly reflects.

## Data
- 923 eligible proteins; 861 with an AlphaFold model (all 62 Geobacillus have none, as expected); every download succeeded; 746 pass the structure gate (B. subtilis 184, E. coli 248, Oleispira 55, Picrophilus 118, Thermus 141). Inputs were not truncated (predicted sequence length equals protein length for all 746). Checkpoint SHA-256 values in `data/stability_control_v2_checkpoints.csv`.

## Secondary analyses (cannot change the verdict)
| | Value |
|---|---|
| Per species A [95%] | E. coli +0.162 [+0.044, +0.283]; B. subtilis +0.249 [+0.089, +0.395]; Thermus +0.117 [−0.061, +0.289]; Picrophilus +0.148 [−0.034, +0.318]; Oleispira +0.243 [−0.029, +0.501] |
| A with ranks over all species (paper 1's form) | +0.183 |
| Composition with Tm, same controls | IVYWREL −0.072; charged fraction −0.277; composition prediction +0.285 |
| Composition prediction, plain out-of-sample Spearman with Tm, per species | 0.12 to 0.34 (predictor: 0.12 to 0.29) |
| A without ribosomal proteins (n 662) | +0.100 |
| A without complex members (n 638) | +0.194 |
| A without membrane or signal-peptide proteins (n 692) | +0.133 |
| A without top and bottom 5% of Tm per species (n 671) | +0.119 |
| A with ≥ 90% of residues at pLDDT ≥ 70 (n 618) | +0.201 |
| Leave one species out | +0.154 to +0.198 |
| Slope of predicted stability on Tm, species intercepts | +0.036 kcal/mol per °C |
| Predicted stability with mean pLDDT, within species | +0.093 |
| Between species (25 clusters, 34 pairs, growth temperatures ≥ 10 °C apart): hotter member ranked higher | predictor 26 of 34 (0.76 [0.61, 0.89]); IVYWREL 26 of 34 (0.76 [0.61, 0.91]) |

Deviations found by the independent audit (worker-reported, checked by the lead), none affecting the verdict: per-species intervals use 1,000 draws (the plan gave 2,000 for the primary only); inside the bootstrap the composition folds use a new seed per draw (the plan says seed 3), which affects B's interval only; secondary 10 (version 1 pairs) is in the research log rather than the script; the plain out-of-sample composition score was added above after the audit flagged it missing.

## Reading (lead's interpretation)
1. The predictor carries a modest protein-specific signal: within each species it ranks proteins by lysate Tm better than chance (A about 0.18; every species positive), and part of that survives controlling composition (B about 0.10 to 0.13). This is clearly better than paper 1's network measures (about −0.02 on a different sample).
2. It is weak, and the pre-set bar was not cleared. A composition-only model fitted to Tm does as well or better within species (+0.285 against +0.176 under the same controls). That comparison flatters composition, because that model was trained on Tm while the predictor never saw Tm.
3. The signal is fragile to two exclusions: without ribosomal proteins A falls to +0.100, and without the Tm extremes to +0.119.
4. Between species, the predictor adds nothing visible over IVYWREL: both rank the hotter homolog higher in the same 26 of 34 pairs. A growth-temperature trend from this predictor would be hard to separate from composition. That is the circularity this control was designed to detect.
5. Pre-exposure is not excluded (paper unread; the repository loads a Meltome structure in a test block).

## What the plan says follows
Inconclusive: the predictor is not usable for project 2 as it stands. The PI decides whether to widen eligibility (for example 60 to 200 residues, about 1,600 proteins before filters), which would be a new, separately committed plan, or to change course. Widening would mostly add proteins beyond the predictor's training range, so a pass there would be weaker evidence per protein.
