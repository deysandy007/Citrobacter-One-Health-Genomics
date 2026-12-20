from pathlib import Path
import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

MASTER = ROOT / "01_METADATA/Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"

PILOT = ROOT / "10_CGMLST/01_REPRESENTATIVE_GENOMES/PILOT_REPRESENTATIVES.xlsx"

OUT = ROOT / "10_CGMLST/03_ALLELE_CALLING/VALIDATION_100_PREPARATION"

df = pd.read_excel(
    MASTER,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

pilot = pd.read_excel(
    PILOT,
    dtype=str,
    keep_default_na=False
)

pilot_ids = set(pilot["Assembly_Accession"])

if len(pilot_ids) != 20:
    raise RuntimeError("Expected 20 unique pilot representatives")

df = df.sort_values("Assembly_Accession").copy()

selected = set(pilot_ids)

remaining = df[
    ~df["Assembly_Accession"].isin(selected)
].copy()

# Allocate additional genomes proportionally by species.
# Preserve representation of all species through the pilot set.

while len(selected) < 100:

    counts = (
        df[df["Assembly_Accession"].isin(selected)]
        ["Species"]
        .value_counts()
    )

    candidates = remaining[
        ~remaining["Assembly_Accession"].isin(selected)
    ]

    if candidates.empty:
        raise RuntimeError("Insufficient genomes")

    # Prefer species currently underrepresented relative
    # to their frequency in the full dataset.
    full_counts = df["Species"].value_counts()

    species = min(
        candidates["Species"].unique(),
        key=lambda s: (
            counts.get(s, 0) / full_counts[s],
            s
        )
    )

    candidate = candidates[
        candidates["Species"] == species
    ].iloc[0]

    selected.add(candidate["Assembly_Accession"])

subset = df[
    df["Assembly_Accession"].isin(selected)
].copy()

if len(subset) != 100:
    raise RuntimeError("Incorrect validation count")

if subset["Species"].nunique() != df["Species"].nunique():
    raise RuntimeError("Missing species")

for path in subset["FASTA_Path"]:
    if not Path(path).is_file():
        raise FileNotFoundError(path)

paths = OUT / "VALIDATION_100_GENOMES.list"

paths.write_text(
    "\n".join(subset["FASTA_Path"]) + "\n"
)

subset[
    ["Assembly_Accession", "Species", "FASTA_Path"]
].to_excel(
    OUT / "VALIDATION_100_MANIFEST.xlsx",
    index=False
)

print("=" * 65)
print("CITROBACTER cgMLST VALIDATION PREPARATION")
print("=" * 65)

print("Selected genomes:", len(subset))
print("Taxonomic categories:", subset["Species"].nunique())

print("\nSpecies distribution:")
print(subset["Species"].value_counts().to_string())

print("\nGenome list:", paths)
print("=" * 65)
