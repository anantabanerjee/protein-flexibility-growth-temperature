# Research program: stopped by the PI, 2026-12-04

The PI stopped project 2, then paper 1, on 2026-12-04. Everything below is a record of where things
were left, so that nothing has to be rediscovered if anyone picks this up.

## Nothing went out
No preprint was posted. No submission, registration, email or message was ever sent. The GitHub
repository is private. No external person has read any of it. There is nothing to retract or undo.

## Nothing was deleted
All code, data and drafts are on disk and, where they belong in version control, committed and pushed.
That includes the 2.93 GB of proteomes in research/data/proteomes/ (gitignored, re-downloadable with
research/g_data.py). Deleting was not asked for and was not done.

## Where each piece was left
- **Paper 1** ("flexibility does not track growth temperature", about 10,300 words):
  research/paper1/DRAFT_v0.9.md, with a built PDF and a posting copy. The AI-side work was finished:
  pre-registered analysis, 57 held-out families, independent recomputation of features and slopes,
  a mock referee report, two code reviews, a clean-clone reproduction. What it still needed was the
  PI's own read-through and the items in research/paper1/SUBMISSION_PACK.md Part A (affiliation, age,
  name, acknowledgements, repository link, go-ahead). It is a complete draft, not a fragment.
- **Project 2 (option G)**: research/G_STOPPED.md has the full handover. Pre-registered plan, data and
  code are committed; no confirmatory result was ever computed.
- **Earlier threads**: the stability-predictor positive control came out inconclusive
  (research/POSITIVE_CONTROL_STABILITY_v2_RESULTS.md); the flexibility positive control was still
  waiting on two files the PI had to download by hand.

## Things built here that keep working on their own
- research/mcp/bio_structures_server.py: local MCP server for the PDB, UniProt and AlphaFold DB
  (standard library only, read-only, no credentials). Registered in .mcp.json.
- research/g_data.py: resumable NCBI proteome downloader plus a proteome composition pipeline.
- research/g_ou.py: an Ornstein-Uhlenbeck likelihood on a Brownian predictor, derived from the SDEs,
  with self-tests; and g_indep.py, an independent PGLS implementation.
- research/tree.py, confirm.py and the statistical helpers, with 13 tests.

## The two findings worth remembering
1. Paper 1's result: of the published heat-adaptation signatures, IVYWREL and charged-minus-polar bias
   survive ancestry control; several classic ones shrink to a fifth or vanish; the "thermophile
   proteins are more compact" claim found no support. Pre-registered and held out.
2. Project 2's methods finding: the standard Hansen OU half-life cannot separate adaptation lag from
   ordinary phylogenetic inertia. On simulated data with zero lag it returned half-lives about 100
   times too long. A fix was coded and checked (g_ou.direct_profile_many) but never adopted.
   This is a real, publishable observation about a method other people use.
