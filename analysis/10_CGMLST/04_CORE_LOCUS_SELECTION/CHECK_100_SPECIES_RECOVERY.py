#!/usr/bin/env python3

from pathlib import Path
import re
import pandas as pd
import numpy as np

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

PROFILE = ROOT / (
    "10_CGMLST/03_ALLELE_CALLING/"
    "VALIDATION_100/results_alleles.tsv"
)

MANIFEST = ROOT / (
    "10_CGMLST/03_ALLELE_CALLING/"
    "VALIDATION_100_PREPARATION/"
    "VALIDATION_100_MANIFEST.xlsx"
)

OUT = ROOT / (
    "10_CGMLST/04_CORE_LOCUS_SELECTION/"
    "VALIDATION_100"
)

OUT.mkdir(parents=True, exist_ok=True)

print("=" * 70)
print("CITROBACTER — SPECIES-WISE cgMLST QUALITY CONTROL")
print("=" * 70)

profiles = pd.read_csv(
    PROFILE,
    sep="\t",
    dtype=str,
    keep_default_na=False
)

manifest = pd.read_excel(
    MANIFEST,
    dtype=str,
    keep_default_na=False
)

if profiles.shape[0] != 100:
    raise RuntimeError(
        f"Expected 100 profiles, found {profiles.shape[0]}"
    )

genome_col = profiles.columns[0]
locus_cols = list(profiles.columns[1:])

if len(locus_cols) != 2766:
    raise RuntimeError(
        f"Expected 2766 loci, found {len(locus_cols)}"
    )

def get_accession(value):
    match = re.search(
        r"GC[AF]_\d+\.\d+",
        str(value)
    )
    if not match:
        raise RuntimeError(
            f"Cannot identify accession: {value}"
        )
    return match.group()

profiles["Assembly_Accession"] = (
    profiles[genome_col].map(get_accession)
)

if profiles["Assembly_Accession"].duplicated().any():
    raise RuntimeError("Duplicate profile accessions")

if set(profiles["Assembly_Accession"]) != set(
    manifest["Assembly_Accession"]
):
    raise RuntimeError(
        "Profile and manifest accessions do not match"
    )

profiles = profiles.merge(
    manifest[
        ["Assembly_Accession", "Species"]
    ],
    on="Assembly_Accession",
    how="left",
    validate="one_to_one"
)

results = []

for _, row in profiles.iterrows():

    values = [
        str(row[col]).strip()
        for col in locus_cols
    ]

    exact = sum(
        bool(re.fullmatch(r"\d+", value))
        and int(value) > 0
        for value in values
    )

    inferred = sum(
        bool(re.fullmatch(
            r"INF-\d+(?:\.\d+)?",
            value,
            flags=re.IGNORECASE
        ))
        for value in values
    )

    # Calls not recognized as exact or inferred
    # are conservatively classified as other.
    other = len(values) - exact - inferred

    results.append({
        "Assembly_Accession": row["Assembly_Accession"],
        "Species": row["Species"],
        "Total_Loci": len(values),
        "Exact_Calls": exact,
        "Inferred_Calls": inferred,
        "Other_Calls": other,
        "Callable_Loci": exact + inferred,
        "Callable_Percent": round(
            100 * (exact + inferred) / len(values),
            3
        )
    })

genome_qc = pd.DataFrame(results)

species_qc = (
    genome_qc.groupby("Species")
    .agg(
        Genomes=("Assembly_Accession", "count"),
        Mean_Callable_Percent=("Callable_Percent", "mean"),
        Min_Callable_Percent=("Callable_Percent", "min"),
        Max_Callable_Percent=("Callable_Percent", "max"),
        Mean_Exact_Calls=("Exact_Calls", "mean"),
        Mean_Inferred_Calls=("Inferred_Calls", "mean"),
        Mean_Other_Calls=("Other_Calls", "mean")
    )
    .reset_index()
    .sort_values(
        "Mean_Callable_Percent",
        ascending=True
    )
)

for col in species_qc.columns:

    if col.startswith(("Mean_", "Min_", "Max_")):
        species_qc[col] = species_qc[col].round(2)

excel = OUT / (
    "Citrobacter_100_GENOME_SPECIES_CGMLST_QC.xlsx"
)

with pd.ExcelWriter(
    excel,
    engine="openpyxl"
) as writer:

    genome_qc.to_excel(
        writer,
        sheet_name="GENOME_QC",
        index=False
    )

    species_qc.to_excel(
        writer,
        sheet_name="SPECIES_QC",
        index=False
    )

    for sheet in writer.sheets.values():
        sheet.freeze_panes = "B2"
        sheet.auto_filter.ref = sheet.dimensions

print("\nSPECIES-WISE LOCUS RECOVERY")
print("=" * 70)

print(
    species_qc[
        [
            "Species",
            "Genomes",
            "Mean_Callable_Percent",
            "Min_Callable_Percent"
        ]
    ].to_string(index=False)
)

print("\nOVERALL RESULTS")
print("=" * 70)

print("Genomes:", len(genome_qc))
print("Taxonomic categories:", len(species_qc))
print("Candidate loci:", len(locus_cols))

print(
    "Mean callable percentage:",
    round(genome_qc["Callable_Percent"].mean(), 2)
)

print(
    "Minimum callable percentage:",
    round(genome_qc["Callable_Percent"].min(), 2)
)

print("\nExcel:", excel)

print("\nQUALITY CONTROL COMPLETED")
print("=" * 70)

