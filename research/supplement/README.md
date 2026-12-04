# Supplementary tables for paper 1

Built by `paper1_supplement.py` from the result tables in `data/`; nothing is refitted.

## S1_families.csv (71 rows)
One row per protein family and set. analysed = False for the three families skipped by the fixed inclusion rules. hot_species = species at or above 50 C, all domains, before any filter. hot_bacterial_species = bacterial species at or above 50 C after the length filter (the count used in the text).

Columns: set, gene, proteins, bacterial_proteins, species, hot_species, hot_bacterial_species, median_kept_length, analysed

## S2_species.csv (584 rows)
One row per species (NCBI taxid). Growth temperatures from Engqvist (2018). gtdb_* empty = not mapped to the GTDB tree.

Columns: taxid, domain, phylum, taxonomic_family, growth_temperature_C, families_exploratory, families_confirmatory, gtdb_tip, genome_gc_percent, gtdb_phylum, gtdb_family

## S3_family_fits.csv (4420 rows)
Per-family slopes (within-family SD per 10 C; flexibility per unit ln T). se = bootstrap SE. n = proteins used; n_groups = phyla or taxonomic families with their own intercept.

Columns: set, gene, quantity, level, est, se, n, n_groups

## S4_pooled_levels.csv (146 rows)
Pooled slopes (DerSimonian-Laird mean; lo_hk, hi_hk = Hartung-Knapp 95% interval). note marks the refit without species at 28, 30 or 37 C. q_bh_nonprimary = Benjamini-Hochberg q over non-primary comparisons.

Columns: set, quantity, level, note, k, est, lo_hk, hi_hk, I2, p_hk_vs0, q_bh_nonprimary

## S5_primary_tests.csv (24 rows)
The 12 pre-specified tests (plan committed in the author's repository, not an external registry). P is two-sided for T1a, T2 and T3 and the equivalence (TOST) P for T1b and T4. lo, hi = species-cluster bootstrap interval (level in the interval column); fam_lo, fam_hi = across-family interval; p_holm = Holm-adjusted P after the P-floor correction. The exploratory rows are a descriptive dry run with 200 draws.

Columns: set, test, quantity, claim, est, lo, hi, interval, p, criterion, L1, L4, p_holm, fam_lo, fam_hi, family_criterion, confirmed, k_families

## S6_tree_family_fits.csv (2312 rows)
Per-family phylogenetic GLS. version A = no GC, B = with genome GC. lam = fitted Pagel's lambda; ols_* = same data with lambda 0.

Columns: set, gene, quantity, version, n_tips, species_before, species_mapped, est, se, lam, ols_est, ols_se

## S7_tree_pooled.csv (102 rows)
Pooled tree-model slopes with across-family (Hartung-Knapp) intervals; species_* and se_species = delete-half jackknife over species (68 families, version B only).

Columns: set, quantity, version, k, est, lo95, hi95, lo90, hi90, I2, median_lambda, no_tree_est, no_tree_lo95, no_tree_hi95, median_tips, se_species, half_sample_mean, species_lo95, species_hi95, species_lo90, species_hi90

## S8_leave_one_phylum_out.csv (144 rows)
144 rows: the 132 checks (11 phyla x 12 tests) plus 12 baseline rows with dropped = none. dropped = NCBI taxid of the phylum removed; phylum_name = its NCBI name. k = families left for that test, which differs by test because a family needs at least 30 Bacteria for that quantity. criterion = whether the across-family criterion of that primary test was still met.

Columns: dropped, phylum_name, proteins_removed, test, quantity, k, est, lo, hi, criterion

## S9_post_hoc_checks.csv (36 rows)
All chosen after the main results were seen. Slopes in within-family SD per 10 C with Hartung-Knapp 95% intervals.

Columns: check, set, model, k, est, lo95, hi95

## S9b_counts.csv (28 rows)
Sample sizes, overlap of species between the two sets, and how many GTDB phyla and families hold the hot species (>= 50 C).

Columns: set, quantity, value
