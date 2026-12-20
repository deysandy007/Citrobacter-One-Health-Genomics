#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

BASE = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN"
)

INPUT = BASE / (
    "02_HOMOLOG_SCREEN/"
    "Citrobacter_COLISTIN_HOMOLOGS_ALL_2129.xlsx"
)

ARG = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "Citrobacter_2129_LAST_RESORT_ARG_MASTER.xlsx"
)

OUT = BASE / "03_QC"
OUT.mkdir(parents=True, exist_ok=True)

OUTPUT = OUT / "Citrobacter_COLISTIN_HOMOLOG_QC.xlsx"

GENES = ["pmrA", "pmrB", "phoP", "phoQ", "mgrB"]

print("=" * 75)
print("CITROBACTER — COLISTIN HOMOLOG QUALITY CONTROL")
print("=" * 75)

print("\n[1] Reading previous results")

genomes = pd.read_excel(INPUT, sheet_name="GENOME_LEVEL")

hits = pd.read_excel(
    INPUT,
    sheet_name="BEST_HOMOLOG_CANDIDATES"
)

all_hits = pd.read_excel(
    INPUT,
    sheet_name="ALL_FILTERED_HITS"
)

arg = pd.read_excel(
    ARG,
    sheet_name="GENOME_LEVEL_MASTER"
)

assert len(genomes) == 2129

print("Genomes:", len(genomes))
print("Candidate homolog assignments:", len(hits))

print("\n[2] Species-wise detection")

records = []

for species, group in genomes.groupby("Species", dropna=False):

    row = {
        "Species": species,
        "Total_Genomes": len(group)
    }

    for gene in GENES:

        status = group[gene + "_Status"].fillna("")

        detected = (
            status != "NOT_DETECTED_BY_SCREEN"
        ).sum()

        row[gene + "_Detected"] = int(detected)

        row[gene + "_Not_Detected"] = int(
            len(group) - detected
        )

        row[gene + "_Detection_Percent"] = round(
            100 * detected / len(group), 2
        )

    records.append(row)

species_df = pd.DataFrame(records).sort_values(
    "Total_Genomes",
    ascending=False
)

print(
    species_df[
        [
            "Species",
            "Total_Genomes",
            "mgrB_Detected",
            "mgrB_Not_Detected",
            "mgrB_Detection_Percent"
        ]
    ].to_string(index=False)
)

print("\n[3] Homolog quality flags")

qc = hits.copy()

for column in [
    "Identity_Percent",
    "Query_Coverage",
    "Subject_Coverage",
    "Bitscore"
]:
    qc[column] = pd.to_numeric(
        qc[column],
        errors="coerce"
    )

qc["Low_Identity"] = qc["Identity_Percent"] < 70

qc["Low_Query_Coverage"] = qc["Query_Coverage"] < 0.85

qc["Low_Subject_Coverage"] = qc["Subject_Coverage"] < 0.85

qc["Requires_Orthology_Review"] = (
    qc["Low_Identity"]
    | qc["Low_Query_Coverage"]
    | qc["Low_Subject_Coverage"]
    | ~qc["Same_Species_Reference"].fillna(False).astype(bool)
)

quality_df = (
    qc.groupby("Target_Gene")
    .agg(
        Candidate_Homologs=("Genome", "count"),
        Median_Identity=("Identity_Percent", "median"),
        Median_Query_Coverage=("Query_Coverage", "median"),
        Median_Protein_Coverage=("Subject_Coverage", "median"),
        Review_Required=("Requires_Orthology_Review", "sum")
    )
    .reset_index()
)

print(quality_df.to_string(index=False))

print("\n[4] Ambiguous regulatory protein assignments")

# Inspect proteins that align to more than one target family.
ambiguity = (
    all_hits.groupby(["Genome", "Protein_ID"])
    .agg(
        Target_Genes=(
            "Target_Gene",
            lambda x: ";".join(sorted(set(x)))
        ),
        Target_Gene_Count=("Target_Gene", "nunique")
    )
    .reset_index()
)

ambiguity = ambiguity[
    ambiguity["Target_Gene_Count"] > 1
].copy()

print(
    "Proteins matching multiple target families:",
    len(ambiguity)
)

print("\n[5] MgrB detection and acquired mcr")

arg = arg[
    [
        "Assembly_Accession",
        "COLISTIN_Gene_Count",
        "COLISTIN_Genes"
    ]
].copy()

arg["mcr_Positive"] = (
    pd.to_numeric(
        arg["COLISTIN_Gene_Count"],
        errors="coerce"
    ).fillna(0) > 0
)

mgrb = genomes[
    [
        "Genome",
        "Species",
        "Country",
        "mgrB_Status",
        "mgrB_Protein"
    ]
].copy()

mgrb = mgrb.merge(
    arg,
    left_on="Genome",
    right_on="Assembly_Accession",
    how="left"
)

mgrb["mgrB_Detected"] = (
    mgrb["mgrB_Status"]
    != "NOT_DETECTED_BY_SCREEN"
)

cross = pd.crosstab(
    mgrb["mcr_Positive"].fillna(False),
    mgrb["mgrB_Detected"]
)

print("\nMgrB screen versus mcr status:")
print(cross.to_string())

print("\n[6] Saving QC workbook")

with pd.ExcelWriter(
    OUTPUT,
    engine="openpyxl"
) as writer:

    species_df.to_excel(
        writer,
        sheet_name="SPECIES_DETECTION",
        index=False
    )

    quality_df.to_excel(
        writer,
        sheet_name="PROTEIN_QUALITY_SUMMARY",
        index=False
    )

    qc.to_excel(
        writer,
        sheet_name="ALL_HOMOLOG_QC",
        index=False
    )

    ambiguity.to_excel(
        writer,
        sheet_name="AMBIGUOUS_PROTEINS",
        index=False
    )

    mgrb.to_excel(
        writer,
        sheet_name="MGRB_GENOME_LEVEL",
        index=False
    )

    cross.to_excel(
        writer,
        sheet_name="MCR_MGRB_CROSSTAB"
    )

print("\n" + "=" * 75)
print("HOMOLOG QC COMPLETED")
print("=" * 75)

print("OUTPUT:", OUTPUT)

print("\nNEXT: Validate orthologs before calculating SNPs.")
print("=" * 75)
