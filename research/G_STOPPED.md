# Project 2 (option G): STOPPED by the PI, 2026-12-04

The PI stopped project 2 on 2026-12-04. The calibration run was killed partway through
(E2 grid point 20 of 60); no primary/confirmatory result was ever computed, so nothing is
half-reported. Nothing has been deleted, published or sent to anyone.

## State at the stop
- Data on disk (not committed; `research/data/proteomes/` is gitignored): 3,234 proteomes, 2.93 GB,
  from NCBI Datasets. 18 genomes had no protein annotation; 0 download failures.
- Committed and pushed: PLAN_G.md (v2, pre-registered), g_data.py, g_ou.py, g_analysis.py,
  g_indep.py (independent implementation), g_e2b.py, data/G_split.csv, data/G_signatures.csv,
  data/G_counts.csv, data/G_explore.csv, G_NOVELTY.md, G_E2_LITERATURE.md.
- NOT computed: any confirmatory (held-out) result. The exploratory-set fits in G_explore.csv are
  parameters for simulation only and are not tests.

## What was established before the stop (all verified, not worker-reported)
1. The analysis code matches paper 1's PGLS to 1e-10, and an independently written implementation
   (g_indep.py, from the plan text alone) matches it to 6 decimals on all five signatures.
2. A real bug was found and fixed by review: leave-out slopes had been compared on different scales.
3. **A design flaw in estimator E2**, found by the calibration smoke test: with no lag at all, the
   Hansen-model half-life comes out at 3 to 10 tree units against an h* of 0.039 u, because residual
   phylogenetic signal unrelated to temperature is absorbed as slow adaptation. E1 is unaffected
   (null b_rel is about 0). The literature confirms the confound is real and under-discussed
   (G_E2_LITERATURE.md). A fix was coded and checked but never adopted:
   g_ou.direct_profile_many, the slouch-style direct-vs-lagged likelihood comparison, which on test
   data separates lag from no lag cleanly.
4. Novelty (G_NOVELTY.md): Q1 would have been a large-scale robustness test, not a first
   demonstration. Q2, the lag of proteome composition behind growth temperature, appears to be
   genuinely new; no prior paper estimating it was found.

## If anyone resumes this
The open decision is point 3: whether the direct-vs-lagged comparison replaces E2's decision rule.
That is a plan amendment and needs the PI's approval BEFORE the confirmatory run, because the plan is
pre-registered. Order of work would be: run `g_e2b.py` on a fresh calibration cache, then calib, then
commit the calibration outputs, then primary. Nothing else is blocked.

## Reusable regardless
- `research/mcp/bio_structures_server.py`: local MCP server for PDB, UniProt and AlphaFold DB.
- `g_data.py`: resumable NCBI proteome downloader and proteome composition pipeline.
- `g_ou.py`: an OU-on-Brownian-predictor likelihood derived from the SDEs, with self-tests.
