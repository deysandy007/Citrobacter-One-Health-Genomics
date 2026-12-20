#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

BASE = Path(
    "/home/s/Desktop/Citrobacter_NCBI/"
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN/04_PROTEIN_SNP"
)

SOURCE = BASE / (
    "Citrobacter_2129_CHROMOSOMAL_COLISTIN_"
    "PROTEIN_SNP_CORRECTED.xlsx"
)

OUTPUT = BASE / (
    "Citrobacter_COLISTIN_VARIANT_PRIORITY_ANALYSIS.xlsx"
)

print("=" * 75)
print("CITROBACTER — CHROMOSOMAL COLISTIN VARIANT PRIORITIZATION")
print("=" * 75)

variants = pd.read_excel(
    SOURCE,
    sheet_name="AA_SUBSTITUTIONS"
)

proteins = pd.read_excel(
    SOURCE,
    sheet_name="PROTEIN_LEVEL"
)

print("Substitution records:", len(variants))
print("Protein assignments:", len(proteins))

# Eligible denominator: complete, same-length proteins
# with species-specific study-modal references.
eligible = proteins[
    proteins["Mutation_Status"]
    == "COMPLETE_SAME_LENGTH_PROTEIN"
].copy()

denominators = (
    eligible.groupby(["Species", "Gene"])["Genome"]
    .nunique()
    .reset_index(name="Eligible_Genomes")
)

# Count each mutation once per genome.
variants = variants.drop_duplicates(
    ["Genome", "Species", "Gene", "AA_Change"]
)

ranked = (
    variants.groupby(
        ["Species", "Gene", "AA_Change",
         "Reference_AA", "Position", "Alternative_AA"]
    )
    .agg(
        Genomes_With_Variant=("Genome", "nunique"),
        Countries=("Country", "nunique")
    )
    .reset_index()
)

ranked = ranked.merge(
    denominators,
    on=["Species", "Gene"],
    how="left",
    validate="many_to_one"
)

ranked["Frequency_Percent"] = (
    100
    * ranked["Genomes_With_Variant"]
    / ranked["Eligible_Genomes"]
).round(3)

ranked["Priority_Category"] = "LOW_FREQUENCY"

ranked.loc[
    ranked["Genomes_With_Variant"] >= 5,
    "Priority_Category"
] = "RECURRENT"

ranked.loc[
    ranked["Genomes_With_Variant"] >= 20,
    "Priority_Category"
] = "HIGHLY_RECURRENT"

# Frequency is a descriptive priority only.
# It is not evidence that a mutation causes resistance.
ranked["Resistance_Evidence"] = (
    "Uncharacterized; literature and phenotype review required"
)

ranked = ranked.sort_values(
    ["Genomes_With_Variant", "Countries"],
    ascending=[False, False]
)

gene_summary = (
    ranked.groupby("Gene")
    .agg(
        Distinct_Species_Reference_Variants=(
            "AA_Change", "count"
        ),
        Recurrent_Variants=(
            "Priority_Category",
            lambda x: x.isin([
                "RECURRENT", "HIGHLY_RECURRENT"
            ]).sum()
        )
    )
    .reset_index()
)

species_summary = (
    ranked.groupby(["Species", "Gene"])
    .agg(
        Distinct_Variant_Records=("AA_Change", "count"),
        Highly_Recurrent=(
            "Priority_Category",
            lambda x: (x == "HIGHLY_RECURRENT").sum()
        )
    )
    .reset_index()
)

top_variants = ranked[
    ranked["Genomes_With_Variant"] >= 5
].copy()

qc_summary = (
    proteins.groupby(["Gene", "Mutation_Status"])
    .size()
    .reset_index(name="Proteins")
)

with pd.ExcelWriter(
    OUTPUT,
    engine="openpyxl"
) as writer:

    ranked.to_excel(
        writer,
        sheet_name="ALL_RANKED_VARIANTS",
        index=False
    )

    top_variants.to_excel(
        writer,
        sheet_name="RECURRENT_VARIANTS",
        index=False
    )

    gene_summary.to_excel(
        writer,
        sheet_name="GENE_SUMMARY",
        index=False
    )

    species_summary.to_excel(
        writer,
        sheet_name="SPECIES_SUMMARY",
        index=False
    )

    qc_summary.to_excel(
        writer,
        sheet_name="PROTEIN_QC",
        index=False
    )

print("\nTOTAL DISTINCT SPECIES-REFERENCE VARIANT RECORDS:")
print(len(ranked))

print("\nRECURRENT VARIANTS (>=5 genomes):")
print(len(top_variants))

print("\nTOP 20 VARIANTS:")
print(
    ranked[
        [
            "Species", "Gene", "AA_Change",
            "Genomes_With_Variant",
            "Eligible_Genomes",
            "Frequency_Percent"
        ]
    ].head(20).to_string(index=False)
)

print("\nGENE SUMMARY:")
print(gene_summary.to_string(index=False))

print("\nOUTPUT:")
print(OUTPUT)

print("\nIMPORTANT:")
print("Variant positions are species-modal-reference relative.")
print("Variants have not been validated as resistance-conferring.")
print("Shared residue numbers across species are not necessarily homologous.")
print("=" * 75)
