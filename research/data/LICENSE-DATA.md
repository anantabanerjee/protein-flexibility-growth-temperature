# Data license and attribution

The data tables in this folder are derived from the sources below. The tables are distributed under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) with attribution to these sources.
The code in this repository is licensed separately under the MIT License.

## Sources

1. **Growth-temperature dataset.** Engqvist MKM (2018), Zenodo, concept DOI
   10.5281/zenodo.1175608. License: CC BY-SA 4.0.
2. **GTDB release 232** (bac120 tree and metadata), Genome Taxonomy Database.
   License: CC BY-SA 4.0.
3. **Protein structures and annotations** come from AlphaFold DB and UniProt
   (CC BY 4.0). Structures are read at analysis time and are not redistributed here
   except through the derived feature values.

4. **Not redistributed here** (PI decision, 3 December 2026): measured melting temperatures (ProMelt and Meltome-derived tables) and KEGG-derived orthologue tables. Only the download script, the list of protein IDs used (`calibrate_ids.csv`) and our own summary tables are included.

5. **Present in the commit history only.** Commits 7057e9d and 5e79a62 (1 December 2026) contain
   `research/data/calibrate_sample.csv` (about 2,100 proteins with measured melting temperatures) and
   `calibrate_fetch.csv` (download status). They were removed from the working tree afterwards and are kept
   in history so that commit identifiers cited in the paper stay valid. The melting temperatures come from
   Pailozian K, Kohout P, Damborsky J, Mazurenko S (2026), "Training and evaluation datasets for the TmProt
   tool", Zenodo record 20067528, licence CC BY 4.0, which compiles the Meltome Atlas (Jarzab et al. 2020,
   Nature Methods) and ProThermDB (Nikam et al. 2021, Nucleic Acids Research). Please cite those sources if
   you use these values.

## Which files carry which source

| File pattern | Source |
|---|---|
| `pilot_*.csv` | Engqvist growth temperatures (merged with UniProt/AlphaFold-derived values) |
| `confirm_*_signatures.csv` | Engqvist growth temperatures (merged with UniProt/AlphaFold-derived features) |
| `gtdb_species_map.csv` | GTDB |
| `gtdb_pruned.tree` | GTDB bac120 tree |
| `tree_*.csv` | GTDB (tree-based results, merged with the tables above) |

## Changes made

- Tables from different sources were merged (species matched by NCBI taxonomy ID).
- Rows were filtered (for example by domain, protein length, and minimum group size).
- Features were derived (for example sequence and structure signatures, flexibility
  measures, and per-species averages).
- The GTDB tree was pruned to the species used in the analysis.

Values in these files are therefore modified from the originals and are not the
original datasets. Please cite the original sources when using them.
