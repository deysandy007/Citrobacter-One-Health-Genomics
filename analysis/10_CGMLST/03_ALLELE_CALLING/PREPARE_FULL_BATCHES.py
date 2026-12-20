#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

MASTER = ROOT / (
    "01_METADATA/Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

OUT = ROOT / (
    "10_CGMLST/03_ALLELE_CALLING/FULL_2129_BATCHED"
)

OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_excel(
    MASTER,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

assert len(df) == 2129
assert df["Assembly_Accession"].nunique() == 2129

# Reproducible ordering.
df = df.sort_values(
    ["Species", "Assembly_Accession"]
).reset_index(drop=True)

# Mix species across batches to provide diverse samples.
groups = [
    group.reset_index(drop=True)
    for _, group in df.groupby("Species", sort=True)
]

interleaved = []

maximum = max(len(group) for group in groups)

for i in range(maximum):
    for group in groups:
        if i < len(group):
            interleaved.append(group.iloc[i].to_dict())

df = pd.DataFrame(interleaved)

assert len(df) == 2129

records = []

batch_size = 100

for start in range(0, len(df), batch_size):

    batch_number = start // batch_size + 1

    batch = df.iloc[
        start:start + batch_size
    ].copy()

    filename = OUT / f"BATCH_{batch_number:03d}.list"

    if filename.exists():
        raise RuntimeError(
            f"Batch manifest already exists: {filename}"
        )

    paths = [
        str(Path(p).resolve())
        for p in batch["FASTA_Path"]
    ]

    for path in paths:
        if not Path(path).is_file():
            raise FileNotFoundError(path)

    filename.write_text(
        "\n".join(paths) + "\n"
    )

    for _, row in batch.iterrows():
        records.append({
            "Assembly_Accession": row["Assembly_Accession"],
            "Species": row["Species"],
            "Batch": batch_number,
            "FASTA_Path": row["FASTA_Path"]
        })

manifest = pd.DataFrame(records)

manifest.to_excel(
    OUT / "FULL_2129_BATCH_MANIFEST.xlsx",
    index=False
)

print("=" * 65)
print("CITROBACTER FULL cgMLST BATCH PREPARATION")
print("=" * 65)

print("Genomes:", len(manifest))
print("Taxonomic categories:", manifest["Species"].nunique())
print("Total batches:", manifest["Batch"].nunique())
print("Maximum genomes per batch:", batch_size)

print("\nBATCH PREPARATION COMPLETED")
print("=" * 65)
