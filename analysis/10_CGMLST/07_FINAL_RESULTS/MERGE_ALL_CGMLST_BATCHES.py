#!/usr/bin/env python3

import csv
import re
from pathlib import Path
from collections import Counter
import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

BASE = ROOT / (
    "10_CGMLST/03_ALLELE_CALLING/"
    "FULL_2129_BATCHED"
)

MASTER = ROOT / (
    "01_METADATA/"
    "Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

OUT = ROOT / "10_CGMLST/07_FINAL_RESULTS"
OUT.mkdir(parents=True, exist_ok=True)

MERGED = OUT / "Citrobacter_2129_ALL_ALLELES_UNHARMONIZED.tsv"
REPORT = OUT / "Citrobacter_2129_CGMLST_PRELIMINARY_QC.xlsx"

files = sorted(BASE.glob("BATCH_*_RESULTS/results_alleles.tsv"))

if len(files) != 22:
    raise RuntimeError(
        f"Expected 22 completed batch profiles; found {len(files)}"
    )

metadata = pd.read_excel(
    MASTER,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

expected = set(metadata["Assembly_Accession"])

if len(metadata) != 2129 or len(expected) != 2129:
    raise RuntimeError("Unexpected master genome count")

pattern = re.compile(r"GC[AF]_\d+\.\d+")

def accession(text):
    match = pattern.search(str(text))
    if not match:
        raise RuntimeError(
            f"Cannot identify genome accession: {text}"
        )
    return match.group(0)

all_headers = None
seen = set()
genome_records = []
batch_records = []
locus_counts = None
total_rows = 0

with MERGED.open("w", newline="") as outfile:

    writer = csv.writer(outfile, delimiter="\t")

    for file in files:

        batch = file.parent.name.replace("_RESULTS", "")

        print(f"Reading {batch}", flush=True)

        batch_genomes = 0

        with file.open(newline="") as handle:

            reader = csv.reader(handle, delimiter="\t")

            header = next(reader)

            if all_headers is None:

                all_headers = header

                if len(header) != 2767:
                    raise RuntimeError(
                        f"Expected 2766 loci, found {len(header)-1}"
                    )

                if len(set(header)) != len(header):
                    raise RuntimeError(
                        "Duplicate locus identifiers"
                    )

                writer.writerow(header)

                locus_counts = [0] * (len(header)-1)

            elif header != all_headers:

                raise RuntimeError(
                    f"Locus columns differ in {batch}"
                )

            for row in reader:

                if len(row) != len(header):
                    raise RuntimeError(
                        f"Malformed profile in {batch}"
                    )

                genome = accession(row[0])

                if genome in seen:
                    raise RuntimeError(
                        f"Duplicate genome: {genome}"
                    )

                if genome not in expected:
                    raise RuntimeError(
                        f"Unexpected genome: {genome}"
                    )

                seen.add(genome)

                exact = 0
                inferred = 0
                other = 0

                for i, value in enumerate(row[1:]):

                    value = value.strip()

                    if value.isdigit() and int(value) > 0:
                        exact += 1
                        locus_counts[i] += 1

                    elif re.fullmatch(
                        r"INF-\d+(?:\.\d+)?",
                        value,
                        flags=re.IGNORECASE
                    ):
                        inferred += 1
                        locus_counts[i] += 1

                    else:
                        other += 1

                genome_records.append({
                    "Assembly_Accession": genome,
                    "Batch": batch,
                    "Exact_Calls": exact,
                    "Inferred_Calls": inferred,
                    "Other_Calls": other,
                    "Callable_Loci": exact + inferred,
                    "Callable_Percent": round(
                        100 * (exact + inferred) / 2766, 3
                    )
                })

                writer.writerow(row)

                batch_genomes += 1
                total_rows += 1

        batch_records.append({
            "Batch": batch,
            "Genomes": batch_genomes
        })

if seen != expected:
    missing = expected - seen
    raise RuntimeError(
        f"Missing {len(missing)} genomes: {sorted(missing)[:10]}"
    )

if total_rows != 2129:
    raise RuntimeError(
        f"Expected 2129 profiles, found {total_rows}"
    )

qc = pd.DataFrame(genome_records)

qc = qc.merge(
    metadata[["Assembly_Accession", "Species"]],
    on="Assembly_Accession",
    how="left",
    validate="one_to_one"
)

species_qc = (
    qc.groupby("Species")
    .agg(
        Genomes=("Assembly_Accession", "size"),
        Mean_Recovery=("Callable_Percent", "mean"),
        Minimum_Recovery=("Callable_Percent", "min"),
        Mean_Exact=("Exact_Calls", "mean"),
        Mean_Inferred=("Inferred_Calls", "mean")
    )
    .reset_index()
    .sort_values("Mean_Recovery")
)

locus_qc = pd.DataFrame({
    "Locus": all_headers[1:],
    "Callable_Genomes": locus_counts
})

locus_qc["Recovery_Percent"] = (
    100 * locus_qc["Callable_Genomes"] / total_rows
).round(3)

thresholds = pd.DataFrame([
    {
        "Threshold": threshold,
        "Core_Loci": int(
            (
                locus_qc["Callable_Genomes"] / total_rows
            ).ge(threshold).sum()
        )
    }
    for threshold in [0.90, 0.95, 0.99]
])

with pd.ExcelWriter(REPORT, engine="openpyxl") as writer:

    qc.to_excel(
        writer,
        sheet_name="GENOME_QC",
        index=False
    )

    species_qc.to_excel(
        writer,
        sheet_name="SPECIES_QC",
        index=False
    )

    locus_qc.to_excel(
        writer,
        sheet_name="LOCUS_QC",
        index=False
    )

    thresholds.to_excel(
        writer,
        sheet_name="CORE_THRESHOLDS",
        index=False
    )

    pd.DataFrame(batch_records).to_excel(
        writer,
        sheet_name="BATCH_VALIDATION",
        index=False
    )

print("\n" + "=" * 70)
print("CITROBACTER FULL cgMLST CONSOLIDATION")
print("=" * 70)

print("Genomes:", total_rows)
print("Species/categories:", qc["Species"].nunique())
print("Loci:", len(all_headers)-1)
print("Completed batches:", len(files))

print("\nCORE LOCUS COUNTS")
print(thresholds.to_string(index=False))

print("\nSPECIES-WISE RECOVERY")
print(
    species_qc[
        ["Species", "Genomes", "Mean_Recovery", "Minimum_Recovery"]
    ].round(2).to_string(index=False)
)

print("\nMerged allele profiles:", MERGED)
print("Quality-control workbook:", REPORT)

print("\nIMPORTANT:")
print("Inferred allele identifiers are NOT harmonized across batches.")
print("Do not use this matrix directly for cross-batch allele distances.")

print("\nALL 2129 GENOMES VALIDATED")
print("=" * 70)

