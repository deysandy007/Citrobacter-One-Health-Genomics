# Citrobacter One Health genomics

This public repository contains recovered Python scripts for comparative genomic analysis and visualization of antimicrobial resistance and predicted bacterial defense systems in Citrobacter genomes from One Health sources.

## Available scripts

- `scripts/MAKE_ALL_4_CITROBACTER_MAIN_FIGURES.py` generates an earlier four-figure overview using an integrated workbook.
- `scripts/MAKE_FIGURE3_SEPARATE_CORRECTED.py` and `scripts/MAKE_FIGURE3_REANALYZED.py` are alternative Figure 3 analysis and plotting scripts.
- `scripts/MAKE_COMPLETE_ARG_ATLAS.py` plots acquired resistance gene sequence variation using prepared workbooks and a phylogenetic tree.
- `scripts/MAKE_CITROBACTER_RECTANGULAR_ALL_AMR_CLASSES.py` plots a phylogeny with antimicrobial resistance annotations.

## Reproducibility

These scripts are recovered development versions. Their correspondence to all four final manuscript figures has not been verified. The two Figure 3 scripts include a co-occurrence panel and do not establish provenance of the final manuscript regression forest plot. Input workbooks, trees, upstream processing code and raw genomes are not included. Original paths were adjusted to remove machine-specific paths. Review each script's input and output settings before running. Required package versions are not yet recorded. Predicted defense systems do not establish phenotypic phage resistance.
