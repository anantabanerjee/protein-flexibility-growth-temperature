"""Build the supplementary tables for paper 1 from the result tables (no refitting).

Usage:  ../.venv/bin/python paper1_supplement.py

Every table is a relabelled copy or a join of files already in data/, so a reader can
check any pooled number in the paper against the per-family values behind it.
Output folder: supplement/ (one csv per table plus README.md listing the columns).

S1  families: set, gene, proteins, bacterial proteins, species, hot species (>= 50 C),
    median kept length, and whether the family entered the analyses
S2  species: taxid, domain, phylum, taxonomic family, growth temperature, number of
    families it appears in per set, GTDB tip, genome GC
S3  per-family fits, stages 1 and 2: every quantity at levels L1 to L4
S4  pooled results, stages 1 and 2: every quantity at every level, with intervals
S5  the 12 primary tests in both sets (all intervals, P, Holm P)
S6  per-family tree fits (versions A and B): estimate, SE, lambda, tips
S7  pooled tree results, plus species-level (jackknife) intervals where computed
S8  leave-one-phylum-out: all 132 checks
S9  post hoc checks: apolar surface (levels and tree), salt bridges without histidine,
    salt bridges adjusted for charged fraction, model confidence against temperature,
    sample and lineage counts
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "supplement")
HOT = 50.0
# NCBI phylum names, checked against lineage_text in temperature_data.tsv (2026-12-04).
PHYLA = {1090: "Chlorobi", 1117: "Cyanobacteria", 1224: "Proteobacteria", 1239: "Firmicutes",
         1297: "Deinococcus-Thermus", 200795: "Chloroflexi", 200918: "Thermotogae", 201174: "Actinobacteria",
         203691: "Spirochaetes", 544448: "Tenericutes", 976: "Bacteroidetes"}


def rd(name):
    return pd.read_csv(os.path.join(DATA, name + ".csv"))


def main():
    os.makedirs(OUT, exist_ok=True)
    tabs = {k: rd(f"confirm_{k}_signatures") for k in ("exploratory", "confirmatory")}
    tree_fam = rd("tree_families")
    used = {k: set(tree_fam[tree_fam.set == k].gene) for k in tabs}
    smap = rd("gtdb_species_map")
    notes = {}

    rows = []
    for k, t in tabs.items():
        for g, d in t.groupby("gene"):
            sp = d.drop_duplicates("taxid")
            b = d[d.domain == "Bacteria"]
            ref = b.n.median()
            b = b[(b.n - ref).abs() <= 0.15 * ref]  # the length filter of levels L2 to L4
            rows.append(dict(set=k, gene=g, proteins=len(d), bacterial_proteins=int((d.domain == "Bacteria").sum()),
                             species=len(sp), hot_species=int((sp.ogt >= HOT).sum()),
                             hot_bacterial_species=int(b[b.ogt >= HOT].taxid.nunique()),
                             median_kept_length=float(d.n.median()), analysed=g in used[k]))
    s1 = pd.DataFrame(rows)
    notes["S1_families"] = ("One row per protein family and set. analysed = False for the three families skipped by the fixed "
                            "inclusion rules. hot_species = species at or above 50 C, all domains, before any filter. "
                            "hot_bacterial_species = bacterial species at or above 50 C after the length filter "
                            "(the count used in the text).")

    both = pd.concat([t.assign(set=k) for k, t in tabs.items()])
    sp = both.groupby("taxid").agg(domain=("domain", "first"), phylum=("phylum", "first"), family=("family", "first"),
                                   growth_temperature_C=("ogt", "first")).reset_index()
    for k in tabs:
        sp[f"families_{k}"] = sp.taxid.map(tabs[k].groupby("taxid").gene.nunique()).fillna(0).astype(int)
    s2 = sp.merge(smap[["taxid", "tip", "gc", "gtdb_phylum", "gtdb_family"]], on="taxid", how="left") \
           .rename(columns={"tip": "gtdb_tip", "gc": "genome_gc_percent", "family": "taxonomic_family"})
    notes["S2_species"] = "One row per species (NCBI taxid). Growth temperatures from Engqvist (2018). gtdb_* empty = not mapped to the GTDB tree."

    s3 = pd.concat([rd(f"confirm_{k}_families").assign(set=k) for k in tabs])
    s3 = s3[["set", "gene", "quantity", "level", "est", "se", "n", "n_groups"]]
    notes["S3_family_fits"] = "Per-family slopes (within-family SD per 10 C; flexibility per unit ln T). se = bootstrap SE. n = proteins used; n_groups = phyla or taxonomic families with their own intercept."

    s4 = pd.concat([rd(f"confirm_{k}_secondary").assign(set=k) for k in tabs])
    s4 = s4[["set"] + [c for c in s4.columns if c != "set"]]
    notes["S4_pooled_levels"] = "Pooled slopes (DerSimonian-Laird mean; lo_hk, hi_hk = Hartung-Knapp 95% interval). note marks the refit without species at 28, 30 or 37 C. q_bh_nonprimary = Benjamini-Hochberg q over non-primary comparisons."

    s5 = pd.concat([rd(f"confirm_{k}_primary").assign(set=k) for k in tabs])
    s5 = s5[["set"] + [c for c in s5.columns if c != "set"]]
    notes["S5_primary_tests"] = "The 12 pre-specified tests (plan committed in the author's repository, not an external registry). P is two-sided for T1a, T2 and T3 and the equivalence (TOST) P for T1b and T4. lo, hi = species-cluster bootstrap interval (level in the interval column); fam_lo, fam_hi = across-family interval; p_holm = Holm-adjusted P after the P-floor correction. The exploratory rows are a descriptive dry run with 200 draws."

    s6 = tree_fam
    notes["S6_tree_family_fits"] = "Per-family phylogenetic GLS. version A = no GC, B = with genome GC. lam = fitted Pagel's lambda; ols_* = same data with lambda 0."

    s7 = rd("tree_summary").merge(
        rd("tree_cluster").assign(set="all", version="B")[["set", "version", "quantity", "se_species", "half_sample_mean",
                                                            "lo95", "hi95", "lo90", "hi90"]]
        .rename(columns={c: "species_" + c for c in ("lo95", "hi95", "lo90", "hi90")}),
        on=["set", "version", "quantity"], how="left")
    notes["S7_tree_pooled"] = "Pooled tree-model slopes with across-family (Hartung-Knapp) intervals; species_* and se_species = delete-half jackknife over species (68 families, version B only)."

    s8 = rd("secondary_lopo")
    s8.insert(1, "phylum_name", pd.to_numeric(s8.dropped, errors="coerce").map(PHYLA).fillna(""))
    notes["S8_leave_one_phylum_out"] = ("144 rows: the 132 checks (11 phyla x 12 tests) plus 12 baseline rows with dropped = none. "
                                        "dropped = NCBI taxid of the phylum removed; phylum_name = its NCBI name. k = families "
                                        "left for that test, which differs by test because a family needs at least 30 Bacteria "
                                        "for that quantity. criterion = whether the across-family criterion of that primary "
                                        "test was still met.")

    s9 = pd.concat([
        rd("secondary_sasa").query("gene == 'POOLED'").assign(check="apolar surface, levels L1-L4")
        .rename(columns={"level": "model"})[["check", "set", "model", "n", "est", "lo95", "hi95"]].rename(columns={"n": "k"}),
        rd("secondary_sasa_tree").assign(check="apolar surface, tree model", model=lambda d: "tree " + d.version)[
            ["check", "set", "model", "k", "est", "lo95", "hi95"]],
        rd("salt_bridge_his").assign(check=lambda d: "salt bridges, " + d.variant.str.replace("_", " "))
        .rename(columns={"level": "model"})[["check", "set", "model", "k", "est", "lo95", "hi95"]],
        # model confidence was computed for the confirmatory families only; referee_checks.py also wrote
        # those two rows under set "all" (k = 57), so the duplicates are dropped here
        rd("referee_tree").query("not (set == 'all' and model in ['mean_plddt_all_residues', 'fraction_residues_kept'])")
        .assign(check="tree model with GC")[["check", "set", "model", "k", "est", "lo95", "hi95"]],
    ])
    notes["S9_post_hoc_checks"] = "All chosen after the main results were seen. Slopes in within-family SD per 10 C with Hartung-Knapp 95% intervals."
    s9b = rd("referee_counts")
    notes["S9b_counts"] = "Sample sizes, overlap of species between the two sets, and how many GTDB phyla and families hold the hot species (>= 50 C)."

    out = {"S1_families": s1, "S2_species": s2, "S3_family_fits": s3, "S4_pooled_levels": s4, "S5_primary_tests": s5,
           "S6_tree_family_fits": s6, "S7_tree_pooled": s7, "S8_leave_one_phylum_out": s8, "S9_post_hoc_checks": s9,
           "S9b_counts": s9b}
    lines = ["# Supplementary tables for paper 1", "",
             "Built by `paper1_supplement.py` from the result tables in `data/`; nothing is refitted.", ""]
    for name, df in out.items():
        df.to_csv(os.path.join(OUT, name + ".csv"), index=False, float_format="%.5g")
        lines += [f"## {name}.csv ({len(df)} rows)", notes[name], "", "Columns: " + ", ".join(df.columns), ""]
        print(f"{name}: {len(df)} rows")
    open(os.path.join(OUT, "README.md"), "w").write("\n".join(lines))


if __name__ == "__main__":
    main()
