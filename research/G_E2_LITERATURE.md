# E2 confound: literature check (2026-12-04; worker-reported by a sub-agent, read status per source)

Problem: in no-lag null data with Brownian residuals, the Hansen 2008 half-life comes out long, so t1/2 confounds lag with residual phylogenetic inertia.

Findings (worker-reported):
- Hansen, Pienaar & Orzack 2008 (doi:10.1111/j.1558-5646.2008.00412.x; full text read by the agent): a single alpha governs both the lag and the residual covariance; no separate Brownian residual. The confound is built in but is not discussed as such.
- slouch R package 2.1.5 (doi:10.32614/CRAN.package.slouch; vignette read): "phylogenetic effects are not necessarily the same thing as phylogenetic inertia". Its example gives t1/2 of about 1 to 2.5 Myr with brain mass as a random (lagged) covariate vs about 106 Myr as a direct covariate: the same phenomenon.
- Cooper et al. 2016 (doi:10.1111/bij.12701; full text): a small-alpha OU often reflects noise, not an OU process.
- Grabowski et al. 2023 (doi:10.1093/sysbio/syad012; full text): interpret estimates, correct for measurement error.
- Hansen & Bartoszek 2012 (doi:10.1093/sysbio/syr122; abstract only): correlated "biological error" plus inertia biases the evolutionary regression.
- Grabowski, Voje & Hansen 2016 (doi:10.1016/j.jhevol.2016.03.001; abstract only): direct vs random covariate contrast used to separate lagged adaptation from constraint.
- No paper found that estimates an adaptation lag of genome or proteome composition to OGT (nearest: Lartillot 2014, doi:10.1093/bioinformatics/btt707, abstract only; Forni et al. 2024, doi:10.1093/nargab/lqae088, abstract only).

Method options the agent ranked:
1. Direct vs random covariate: fit OGT as a direct (instant) predictor with an OU residual, and as a lagged (Brownian random) predictor. Compare likelihoods and calibrate the comparison by simulation.
2. Non-nested comparison against PGLS (Pagel residual) with a parametric bootstrap.
3. Optimal vs evolutionary slope ratio check.
4. Joint lag OU plus independent Brownian residual (hard; identifiability doubtful).
