#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

MASTER = ROOT / (
    "01_METADATA/"
    "Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

OUT = ROOT / (
    "10_CGMLST/01_REPRESENTATIVE_GENOMES"
)

OUT.mkdir(parents=True, exist_ok=True)

print("=" * 75)
print("CITROBACTER GENUS-WIDE cgMLST PILOT")
print("=" * 75)

df = pd.read_excel(
    MASTER,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

required = [
    "Assembly_Accession",
    "Species",
    "FASTA_Path"
]

for column in required:
    if column not in df.columns:
        raise RuntimeError(
            f"Missing required column: {column}"
        )

if len(df) != 2129:
    raise RuntimeError(
        f"Expected 2129 genomes; found {len(df)}"
    )

if df["Assembly_Accession"].duplicated().any():
    raise RuntimeError("Duplicate accessions")

# Validate every input FASTA.

df["FASTA_Path"] = df["FASTA_Path"].map(
    lambda x: str(Path(x).expanduser().resolve())
)

missing = df[
    ~df["FASTA_Path"].map(
        lambda x: Path(x).is_file()
    )
]

if not missing.empty:
    print(
        missing[
            ["Assembly_Accession", "FASTA_Path"]
        ].head(15).to_string(index=False)
    )

    raise RuntimeError(
        f"{len(missing)} genome FASTA files missing"
    )

# Prefer higher assembly completeness and lower
# contamination when the corresponding values exist.

def find_column(names):
    for name in names:
        if name in df.columns:
            return name
    return None

completeness_col = find_column([
    "CheckM_Completeness",
    "Completeness",
    "Completeness_Percent",
    "CheckM2_Completeness"
])

contamination_col = find_column([
    "CheckM_Contamination",
    "Contamination",
    "Contamination_Percent",
    "CheckM2_Contamination"
])

df["_Completeness"] = (
    pd.to_numeric(
        df[completeness_col],
        errors="coerce"
    ).fillna(-1)
    if completeness_col
    else -1.0
)

df["_Contamination"] = (
    pd.to_numeric(
        df[contamination_col],
        errors="coerce"
    ).fillna(999)
    if contamination_col
    else 999.0
)

# Prefer a reproducible ordering. This is a technical
# pilot, not the final diversity-balanced schema selection.

ranked = df.sort_values(
    [
        "Species",
        "_Completeness",
        "_Contamination",
        "Assembly_Accession"
    ],
    ascending=[True, False, True, True],
    kind="stable"
)

pilot = (
    ranked.groupby("Species", sort=True)
    .head(1)
    .copy()
)

if pilot["Species"].nunique() != df["Species"].nunique():
    raise RuntimeError(
        "Representative selection missed species"
    )

if pilot["FASTA_Path"].duplicated().any():
    raise RuntimeError(
        "Duplicate FASTA paths in pilot"
    )

pilot_file = OUT / "PILOT_GENOMES.list"

pilot_file.write_text(
    "\n".join(pilot["FASTA_Path"]) + "\n"
)

manifest = OUT / "PILOT_REPRESENTATIVES.xlsx"

pilot[
    [
        "Assembly_Accession",
        "Species",
        "FASTA_Path"
    ]
].to_excel(
    manifest,
    index=False
)

print("\nTotal filtered genomes:", len(df))
print("Taxonomic categories:", df["Species"].nunique())
print("Pilot representatives:", len(pilot))

print("\nSelected representatives:")

print(
    pilot[
        ["Assembly_Accession", "Species"]
    ].to_string(index=False)
)

print("\nGenome list:")
print(pilot_file)

print("\nSelection manifest:")
print(manifest)

print("\nPILOT PREPARATION COMPLETED")
print("=" * 75)

