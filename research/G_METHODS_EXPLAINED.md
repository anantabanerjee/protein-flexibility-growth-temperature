# Project 2 (G): the methods in plain language

Written for the PI so each method can be defended to a reviewer or mentor. The binding version is PLAN_G.md; this page explains it.

## The question
Bacteria that live hot have proteins with a recognisable composition (more I, V, Y, W, R, E, L; more charged residues). Two questions:
- **Q1:** does that link survive once we allow for the fact that relatives resemble each other?
- **Q2:** when a lineage moves to a new temperature, does its protein composition catch up quickly, or does it lag behind?

## Why "relatives resemble each other" is a problem (Q1)
Imagine 50 hot-spring species that all descend from one hot ancestor. They will all share both high OGT and the composition, even if the composition had nothing to do with heat. Counted naively, that is 50 data points; really it is closer to 1. **PGLS** (phylogenetic generalised least squares) is ordinary regression in which the errors of close relatives are allowed to be correlated, by an amount read off the tree.
- **Pagel's λ** sets how strongly to trust the tree. λ = 0 means relatives are no more alike than strangers (ordinary regression); λ = 1 means they are as alike as pure random drift along the tree predicts. We let the data choose λ.
- **Assumptions:** the tree is right; residuals drift like Brownian motion scaled by λ; the effect is linear.
- **How it fails:** a wrong tree, or a single big clade driving everything. That is why we leave out each big phylum and each family with many hot species in turn (rule iv).
- **Check:** our fit gives the same numbers as paper 1's code to 10 decimal places.

## Why a parametric bootstrap
We simulate 500 new data sets from the fitted model, refit each one (including re-choosing λ), and see how much the slope moves. That gives an interval that includes our uncertainty about λ, which a textbook formula ignores.

## Lag (Q2): two independent ways to look for it
- **E1, relatives' temperature.** If composition lags, a species still partly carries the composition of its ancestors' temperature. Its relatives' OGT is a stand-in for the ancestors' OGT. So we add "relatives' OGT" to the regression. If it still predicts composition after the species' own OGT is in the model, that points to lag.
- **E2, the OU half-life.** We model composition as constantly pulled towards an optimum set by temperature (an Ornstein-Uhlenbeck process). The **half-life** is how long, in tree units, it takes to close half the gap after the temperature changes. A long half-life means lag. The maths is written out in g_ou.py.
- **Why two:** they rest on different assumptions, so agreement means more than either alone.

## The main trap, and how the plan defends against it
Recorded OGT values are noisy. If a species' own OGT is wrong, its relatives' OGT becomes informative even with zero lag, because it helps correct the error. This fakes lag. Defences:
- **Null sets:** we simulate data with **no lag at all** but with OGT errors of 2, 4 and 6 °C (independent, or shared within lineages), and with temperature changing by sudden jumps instead of drift. We then see how often each estimator claims lag. A real result has to beat the 95th percentile of these fakes.
- **Break-even error:** for each signature we report how large the OGT error would have to be to explain the result away. Readers can then judge.
- **Placebo:** a fake "signature" with no link to temperature goes through the whole pipeline 200 times. If it "passes" more than 10% of the time, the pipeline is declared not calibrated and nothing is claimed.
- **Self-test:** E2 has to recover known half-lives from simulated data (≥ 88% interval coverage, median within a factor of 1.5) before its real result counts.
- **Power:** before the real result is seen, we estimate how often the method would detect lag of a given size. If it is under 50% at 4 × h*, a null result is called "uninformative", not "no lag".

## Why the exploratory/confirmatory split
A quarter of the GTDB orders (chosen at random within each phylum) are kept apart for debugging and for setting simulation parameters. The tests that count use only the other three quarters, with rules fixed in advance. This stops us from tuning the method until it gives a nice answer.

## Multiple testing
There are 10 primary tests (5 signatures × 2 questions). **Holm's correction** keeps the chance of even one false positive among all 10 at 5%.

## Honest limits
- OGT comes from culture records, and its error is unknown. The break-even analysis makes that dependence visible but cannot remove it.
- Tree branch lengths count substitutions, not years, so "half-life" is in units of sequence change.
- The five signatures overlap (Charged sits inside CvP), so they are not five independent findings.
