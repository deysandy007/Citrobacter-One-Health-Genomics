# Citrobacter One Health comparative genomics — analysis source code

This repository holds the research Python scripts recovered from the original Citrobacter project files for genome characterization, master-dataset integration, phylogeny, cgMLST, antimicrobial-resistance annotation, predicted antiphage-defense comparisons, sequence variation and visualization.

## Main manuscript figures (Figures 1–4)

| Figure | Relevant source script(s) |
| --- | --- |
| 1 — geographic, source and temporal overview | `analysis/CITROBACTER_ONE_HEALTH_MAIN_FIGURES/FIGURE_01_CONTINENT_REDESIGN/MAKE_FIGURE_01_CONTINENT.py` |
| 2 — resistance determinants and source comparisons | `analysis/CITROBACTER_ONE_HEALTH_MAIN_FIGURES/FIGURE_02_FINAL_STATISTICAL/MAKE_FINAL_FIGURE_02.py` |
| 3 — predicted antiphage defenses and within-species analyses | `analysis/CITROBACTER_ONE_HEALTH_MAIN_FIGURES/FIGURE_03_FINAL_REVISED/MAKE_FIGURE3_FINAL.py` and `MAKE_REGRESSION_ALL_SPECIES.py` in that folder |
| 4 — carbapenemase family alleles and amino-acid variation | `analysis/12_LAST_RESORT_AMR_SNP/13_FIVE_ARG_FINAL_NO_ONEHEALTH/MAKE_FINAL_FIVE_ARG.py` |

**Figure 5 was removed from the manuscript.** The earlier combined Figure 4/5 script was intentionally excluded to avoid reproducing the withdrawn panel. Earlier exploratory plotting variants are segregated under `archive/` and must not be mistaken for the final figures.

## Upstream analysis

The `analysis/` hierarchy preserves original relative paths for computational characterization, annotation, metadata integration, cgMLST, phylogeny, and ARG-protein workflows. Use `SCRIPT_INVENTORY.csv` for the file-by-file manifest and SHA-256 hashes.

## Running the scripts

1. Install dependencies as needed (a suggested unpinned Python list is in `requirements.txt`; bioinformatics command-line tools are additional requirements).
2. Obtain the study-specific input metadata, integrated Excel workbooks, annotated genomes, reference sequences, and tree files through the authors or the public source repositories indicated by the study, subject to availability.
3. Adjust absolute Windows/Linux input/output paths in each script to point to local files.
4. Run the scripts in dependency order: source-genome annotation and QC → master integration → phylogeny/cgMLST/ARG variation → final figure scripts.

The scripts have passed **Python syntax compilation**. This is not a claim that all analyses were re-executed successfully: the intermediate source datasets and external tools were not supplied in the ZIP. Manuscript panel fidelity and package versions remain to be independently validated. The number of publicly deposited genomes represents archive availability, not disease incidence. PADLOC predictions are computational defense-system annotations, not experimentally established bacteriophage resistance. Observed amino-acid sequence differences are not, by themselves, evidence of altered resistance function.

## Public code and exclusions

This code repository contains **Python source code only**, with a manifest, documentation and dependency notes. It does not contain manuscript figures, genome assemblies, raw sequence reads, Excel data workbooks, credentials or a copy of the manuscript. No software license is granted by default until the authors choose and add an explicit LICENSE file.
