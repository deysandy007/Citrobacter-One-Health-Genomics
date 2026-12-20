#!/usr/bin/env python3

from pathlib import Path
from collections import Counter

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex
from Bio import Phylo

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

TREE = ROOT / (
    "05_PHYLOGENY/"
    "Citrobacter_2129_FINAL_TREE.nwk"
)

MASTER = ROOT / (
    "01_METADATA/"
    "Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

OUT = ROOT / "05_PHYLOGENY/iTOL"
OUT.mkdir(parents=True, exist_ok=True)

EXPECTED = 2129

print("=" * 75)
print("CITROBACTER iTOL ANNOTATION GENERATOR")
print("=" * 75)

# ============================================================
# LOAD TREE AND METADATA
# ============================================================

tree = Phylo.read(TREE, "newick")

tips = [t.name for t in tree.get_terminals()]

if len(tips) != EXPECTED or len(set(tips)) != EXPECTED:
    raise RuntimeError("Tree must contain 2129 unique tips.")

df = pd.read_excel(
    MASTER,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

if len(df) != EXPECTED:
    raise RuntimeError("Unexpected genome count in Excel.")

if df["Assembly_Accession"].nunique() != EXPECTED:
    raise RuntimeError("Duplicate assembly accession.")

if set(tips) != set(df["Assembly_Accession"]):
    raise RuntimeError(
        "Tree accessions do not match Excel master."
    )

df = df.set_index("Assembly_Accession").loc[tips].reset_index()

print("Genomes validated:", len(df))

# ============================================================
# SPECIES COLOURS
# ============================================================

species_counts = Counter(df["Species"])

species_names = [
    name for name, count in species_counts.most_common()
]

# Distinct colours for species-level overview.
palette = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7",
    "#E69F00", "#56B4E9", "#8B5CF6", "#A6761D",
    "#E7298A", "#66A61E", "#7570B3", "#E6AB02",
    "#1B9E77", "#D95F02", "#8DA0CB", "#FC8D62",
    "#4DAF4A", "#984EA3", "#A65628", "#F781BF",
    "#999999", "#66C2A5"
]

species_colors = {
    name: palette[i % len(palette)]
    for i, name in enumerate(species_names)
}

# ============================================================
# ONE HEALTH COLOURS
# ============================================================

source_colors = {
    "Human": "#E69F00",
    "Animal": "#56B4E9",
    "Environment": "#009E73",
    "Food": "#CC79A7"
}

source_column = "Final_One_Health_Source"

if source_column not in df.columns:
    raise RuntimeError(
        "Missing One Health classification."
    )

if not set(df[source_column]).issubset(source_colors):
    raise RuntimeError(
        "Unexpected One Health category detected."
    )

# ============================================================
# iTOL COLOUR STRIP WRITER
# ============================================================

def write_strip(
    filename,
    label,
    values,
    colors,
    legend_order,
    width=50
):

    path = OUT / filename

    with path.open("w", encoding="utf-8") as handle:

        handle.write("DATASET_COLORSTRIP\n")
        handle.write("SEPARATOR TAB\n")
        handle.write(f"DATASET_LABEL\t{label}\n")
        handle.write("COLOR\t#777777\n")
        handle.write("COLOR_BRANCHES\t0\n")
        handle.write(f"STRIP_WIDTH\t{width}\n")
        handle.write("MARGIN\t2\n")
        handle.write("BORDER_WIDTH\t0\n")
        handle.write("SHOW_STRIP_LABELS\t0\n")

        handle.write(f"LEGEND_TITLE\t{label}\n")

        handle.write(
            "LEGEND_SHAPES\t"
            + "\t".join(["1"] * len(legend_order))
            + "\n"
        )

        handle.write(
            "LEGEND_COLORS\t"
            + "\t".join(
                colors[name]
                for name in legend_order
            )
            + "\n"
        )

        handle.write(
            "LEGEND_LABELS\t"
            + "\t".join(
                f"{name} (n={sum(v == name for v in values)})"
                for name in legend_order
            )
            + "\n"
        )

        handle.write("DATA\n")

        for accession, value in zip(
            df["Assembly_Accession"],
            values
        ):

            handle.write(
                f"{accession}\t{colors[value]}\t{value}\n"
            )

    print("Created:", path)


# ============================================================
# SPECIES RING
# ============================================================

write_strip(
    filename="Citrobacter_iTOL_SPECIES.txt",
    label="Citrobacter species",
    values=df["Species"].tolist(),
    colors=species_colors,
    legend_order=species_names,
    width=60
)

# ============================================================
# ONE HEALTH RING
# ============================================================

source_order = [
    "Human",
    "Animal",
    "Environment",
    "Food"
]

write_strip(
    filename="Citrobacter_iTOL_ONE_HEALTH.txt",
    label="One Health source",
    values=df[source_column].tolist(),
    colors=source_colors,
    legend_order=source_order,
    width=60
)

# ============================================================
# VALIDATION
# ============================================================

for filename in [
    "Citrobacter_iTOL_SPECIES.txt",
    "Citrobacter_iTOL_ONE_HEALTH.txt"
]:

    path = OUT / filename

    content = path.read_text(encoding="utf-8")

    if "DATASET_COLORSTRIP" not in content:
        raise RuntimeError("Invalid iTOL header.")

    if content.count("\nGCA_") != EXPECTED:
        raise RuntimeError(
            f"Incorrect number of accessions in {filename}"
        )

print("\n" + "=" * 75)
print("iTOL FILE GENERATION COMPLETE")
print("=" * 75)

print("Tree tips:", len(tips))
print("Species represented:", len(species_names))
print("One Health categories:", len(source_order))

print("\nSPECIES COUNTS")
for name, count in species_counts.most_common():
    print(f"{name}: {count}")

print("\nONE HEALTH COUNTS")
for name, count in Counter(df[source_column]).most_common():
    print(f"{name}: {count}")

print("\nOUTPUT DIRECTORY:")
print(OUT)

print("=" * 75)

