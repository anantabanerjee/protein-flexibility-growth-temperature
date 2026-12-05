# Project G: novelty check (2026-12-04)
Sub-agent searches (Haiku; PubMed, OpenAlex, web; worker-reported, abstracts unless stated) plus my own checks.

## Q1: phylogeny-controlled thermophily signatures
- Established: IVYWREL-type signatures track OGT (Zeldovich et al. 2007, doi:10.1371/journal.pcbi.0030005, 204 proteomes, no phylogenetic control; abstract). A proteome-wide thermal bias survives phylogenetic control (Wang & Lercher 2010, doi:10.1186/1471-2148-10-263; read in full for paper 1).
- No 2020-2026 PGLS of proteome signatures on bacterial OGT found; recent work is prediction (Sauer & Wang 2019; Li et al. 2019; Toki et al. 2026; abstracts).
- **Framing:** Q1 is a large-scale robustness test (about 2,600 GTDB genomes, five signatures, GC and size covariates, held-out clades, leave-one-phylum-out), not a first demonstration.

## Q2: lag of composition behind OGT
- Lartillot 2014 (doi:10.1093/bioinformatics/btt707): correlated Brownian characters, Archaea (33 species), rRNA GC and amino-acid composition; no lag or half-life parameter (abstract, introduction and start of Methods read verbatim by a sub-agent; rest summarised).
- Naya et al. 2006 (doi:10.1093/molbev/msj023): phylogenetic mixed model of amino-acid usage on OGT; no lag (abstract).
- Puigbò et al. 2008 (doi:10.1016/j.tig.2007.10.005, PubMed abstract read by me): thermophilic signature mapped on 279 prokaryotes; gains and losses "over relatively short evolutionary periods"; no lag quantified. A prior expectation that the lag is short.
- Groussin & Gouy 2011, Boussau et al. 2008, Groussin et al. 2013: ancestral-state reconstructions with non-homogeneous models; no lag parameter (abstracts).
- No microbial use found of a lag half-life, of relatives' OGT as a lag predictor (E1), or of the direct-vs-random covariate comparison.
- **Verdict (interpretation):** estimating the lag of proteome composition behind OGT appears new. Risk a reviewer will raise: rate heterogeneity and tree error (Groussin and Lartillot work); OGT error (handled by our null sets).
- Coverage limits: no bioRxiv keyword search; plant and animal random-covariate OU literature not searched (likely prior art for the METHOD, not the question).
