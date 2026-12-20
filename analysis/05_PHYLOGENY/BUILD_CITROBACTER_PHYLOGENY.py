#!/usr/bin/env python3

import os
import re
import shutil
import subprocess
from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from Bio import Phylo

# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

INPUT = ROOT / (
    "01_METADATA/"
    "Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

OUT = ROOT / "05_PHYLOGENY"

GENOMES = OUT / "GENOME_LINKS"

OUT.mkdir(parents=True, exist_ok=True)
GENOMES.mkdir(parents=True, exist_ok=True)

EXPECTED = 2129
THREADS = 8

SKETCH_SIZE = 2000
KMER_SIZE = 21

SKETCH = OUT / "Citrobacter_2129.msh"

MATRIX_FILE = OUT / "Citrobacter_Mash_Matrix.npy"

PHYLIP_FILE = OUT / "Citrobacter_FastME_Matrix.phy"

RAW_TREE = OUT / "Citrobacter_FastME_RAW.nwk"

FINAL_TREE = OUT / "Citrobacter_2129_FINAL_TREE.nwk"

FIGURE = OUT / "Citrobacter_2129_PHYLOGENETIC_TREE_600DPI.jpg"

EXCEL = OUT / "Citrobacter_PHYLOGENY_SOURCE_DATA.xlsx"

# ============================================================
# START
# ============================================================

print("=" * 78)
print("CITROBACTER GENUS-WIDE WHOLE-GENOME PHYLOGENY")
print("=" * 78)

print("\n[1] Loading final One Health master")

df = pd.read_excel(
    INPUT,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

if len(df) != EXPECTED:
    raise RuntimeError(
        f"Expected {EXPECTED} genomes; found {len(df)}"
    )

required = [
    "Assembly_Accession",
    "Species",
    "FASTA_Path"
]

for col in required:
    if col not in df.columns:
        raise RuntimeError(f"Missing column: {col}")

if df["Assembly_Accession"].nunique() != EXPECTED:
    raise RuntimeError("Repeated accession in input")

df = df.sort_values(
    "Assembly_Accession"
).reset_index(drop=True)

accessions = df["Assembly_Accession"].tolist()

accession_to_index = {
    accession: i
    for i, accession in enumerate(accessions)
}

# ============================================================
# 2. LINK GENOMES
# ============================================================

print("\n[2] Preparing genomic FASTA files")

fasta_list = []

for i, row in df.iterrows():

    accession = row["Assembly_Accession"]

    source = Path(row["FASTA_Path"])

    if not source.is_file():
        raise FileNotFoundError(source)

    target = GENOMES / f"{accession}.fna"

    if target.is_symlink():

        if target.resolve() != source.resolve():
            target.unlink()

    elif target.exists():

        raise RuntimeError(
            f"Unexpected existing file: {target}"
        )

    if not target.exists():
        target.symlink_to(source)

    fasta_list.append(str(target))

    if (i + 1) % 250 == 0:
        print(
            f"Prepared {i+1}/{EXPECTED} genomes",
            flush=True
        )

LIST = OUT / "Citrobacter_2129_FASTA.list"

with LIST.open("w") as handle:

    for path in fasta_list:
        handle.write(path + "\n")

print("FASTA links prepared:", len(fasta_list))

# ============================================================
# 3. MASH SKETCH
# ============================================================

print("\n[3] Generating Mash sketches")

if not SKETCH.exists():

    cmd = [
        "mash",
        "sketch",
        "-p", str(THREADS),
        "-k", str(KMER_SIZE),
        "-s", str(SKETCH_SIZE),
        "-l", str(LIST),
        "-o", str(SKETCH.with_suffix(""))
    ]

    print("Running:", " ".join(cmd), flush=True)

    subprocess.run(cmd, check=True)

if not SKETCH.exists():
    raise RuntimeError("Mash sketch not created")

print("Mash sketch:", SKETCH)

# ============================================================
# 4. MASH DISTANCE MATRIX
# ============================================================

print("\n[4] Calculating whole-genome Mash distances")

if MATRIX_FILE.exists():

    matrix = np.load(MATRIX_FILE)

    if matrix.shape != (EXPECTED, EXPECTED):
        raise RuntimeError(
            "Existing Mash matrix has incorrect dimensions"
        )

else:

    matrix = np.full(
        (EXPECTED, EXPECTED),
        np.nan,
        dtype=np.float32
    )

    np.fill_diagonal(matrix, 0.0)

    cmd = [
        "mash",
        "dist",
        "-p", str(THREADS),
        str(SKETCH),
        str(SKETCH)
    ]

    process = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1
    )

    count = 0
    saturated = 0

    for line in process.stdout:

        fields = line.rstrip("\n").split("\t")

        if len(fields) < 3:
            continue

        reference = Path(fields[0]).name
        query = Path(fields[1]).name

        reference = re.sub(
            r"\.(fna|fa|fasta)(\.gz)?$",
            "",
            reference,
            flags=re.I
        )

        query = re.sub(
            r"\.(fna|fa|fasta)(\.gz)?$",
            "",
            query,
            flags=re.I
        )

        if reference not in accession_to_index:
            raise RuntimeError(
                f"Unknown Mash reference: {reference}"
            )

        if query not in accession_to_index:
            raise RuntimeError(
                f"Unknown Mash query: {query}"
            )

        i = accession_to_index[reference]
        j = accession_to_index[query]

        distance = float(fields[2])

        if not np.isfinite(distance):
            raise RuntimeError(
                "Nonfinite Mash distance encountered"
            )

        matrix[i, j] = distance
        matrix[j, i] = distance

        if i < j and distance >= 1.0:
            saturated += 1

        count += 1

        if count % 500000 == 0:
            print(
                f"Mash comparisons processed: {count:,}",
                flush=True
            )

    process.stdout.close()

    stderr = process.stderr.read()
    return_code = process.wait()

    if return_code != 0:
        raise RuntimeError(
            "Mash distance calculation failed:\n"
            + stderr
        )

    if np.isnan(matrix).any():
        missing = int(np.isnan(matrix).sum())

        raise RuntimeError(
            f"Incomplete Mash matrix: "
            f"{missing} cells missing"
        )

    if not np.allclose(matrix, matrix.T):
        raise RuntimeError(
            "Mash matrix is not symmetric"
        )

    np.fill_diagonal(matrix, 0.0)

    np.save(MATRIX_FILE, matrix)

    print(
        "Mash distances at saturation (>=1):",
        saturated
    )

print("Distance matrix shape:", matrix.shape)

upper = matrix[
    np.triu_indices(EXPECTED, 1)
]

print("Minimum pairwise distance:", float(upper.min()))
print("Median pairwise distance:", float(np.median(upper)))
print("Maximum pairwise distance:", float(upper.max()))

print(
    "Saturated pairwise comparisons:",
    int((upper >= 1.0).sum())
)

# ============================================================
# 5. PHYLIP DISTANCE MATRIX
# ============================================================

print("\n[5] Preparing FastME distance matrix")

short_ids = [
    f"T{i+1:06d}"
    for i in range(EXPECTED)
]

short_to_accession = dict(
    zip(short_ids, accessions)
)

if not PHYLIP_FILE.exists():

    with PHYLIP_FILE.open("w") as handle:

        handle.write(f"{EXPECTED}\n")

        for i in range(EXPECTED):

            values = " ".join(
                f"{float(x):.8f}"
                for x in matrix[i]
            )

            handle.write(
                f"{short_ids[i]:<10} {values}\n"
            )

print("PHYLIP matrix prepared")

# ============================================================
# 6. FASTME PHYLOGENY
# ============================================================

print("\n[6] Constructing minimum-evolution tree")

if not RAW_TREE.exists():

    cmd = [
        "fastme",
        "-i", str(PHYLIP_FILE),
        "-o", str(RAW_TREE)
    ]

    print("Running:", " ".join(cmd), flush=True)

    subprocess.run(
        cmd,
        check=True
    )

if not RAW_TREE.exists():
    raise RuntimeError("FastME tree not generated")

# ============================================================
# 7. RESTORE ASSEMBLY ACCESSIONS
# ============================================================

print("\n[7] Restoring original accession labels")

tree = Phylo.read(
    str(RAW_TREE),
    "newick"
)

for terminal in tree.get_terminals():

    if terminal.name not in short_to_accession:

        raise RuntimeError(
            f"Unknown tree tip: {terminal.name}"
        )

    terminal.name = short_to_accession[
        terminal.name
    ]

tree_accessions = {
    tip.name
    for tip in tree.get_terminals()
}

if tree_accessions != set(accessions):

    raise RuntimeError(
        "Tree tip identifiers do not match input genomes"
    )

Phylo.write(
    tree,
    str(FINAL_TREE),
    "newick"
)

print("Final tree saved:", FINAL_TREE)

# ============================================================
# 8. SPECIES COLORS
# ============================================================

print("\n[8] Preparing species-coloured tree")

species_map = dict(
    zip(
        df["Assembly_Accession"],
        df["Species"]
    )
)

species_counts = Counter(
    df["Species"]
)

major_species = [
    species
    for species, count in species_counts.most_common()
    if count >= 15
]

palette = plt.get_cmap("tab20")

species_colors = {
    species: palette(i % 20)
    for i, species in enumerate(major_species)
}

OTHER_COLOR = "#808080"

def species_color(accession):

    species = species_map.get(
        accession,
        "Unknown"
    )

    return species_colors.get(
        species,
        OTHER_COLOR
    )

# ============================================================
# 9. RECTANGULAR TREE DRAWING
# ============================================================

print("\n[9] Rendering phylogenetic tree")

# Arbitrary display root. Do not interpret as an
# inferred evolutionary root.

terminals = tree.get_terminals()

tip_order = [
    terminal.name
    for terminal in terminals
]

y_positions = {
    terminal: i
    for i, terminal in enumerate(terminals)
}

# Compute vertical positions of internal nodes.
for clade in tree.get_nonterminals(order="postorder"):

    children = clade.clades

    y_positions[clade] = (
        y_positions[children[0]]
        + y_positions[children[-1]]
    ) / 2.0

x_positions = {
    tree.root: 0.0
}

for parent in tree.find_clades(order="preorder"):

    parent_x = x_positions[parent]

    for child in parent.clades:

        length = child.branch_length

        if length is None:
            length = 0.0

        x_positions[child] = (
            parent_x + max(0.0, float(length))
        )

segments = []

for parent in tree.find_clades(order="preorder"):

    if not parent.clades:
        continue

    px = x_positions[parent]

    child_y = [
        y_positions[child]
        for child in parent.clades
    ]

    segments.append([
        (px, min(child_y)),
        (px, max(child_y))
    ])

    for child in parent.clades:

        segments.append([
            (px, y_positions[child]),
            (
                x_positions[child],
                y_positions[child]
            )
        ])

xmax = max(
    x_positions[tip]
    for tip in terminals
)

if xmax <= 0:
    xmax = 1.0

fig, ax = plt.subplots(
    figsize=(15, 20)
)

collection = LineCollection(
    segments,
    colors="#555555",
    linewidths=0.35,
    rasterized=True
)

ax.add_collection(collection)

# A coloured strip identifies each terminal's species.
strip_start = xmax * 1.015
strip_end = xmax * 1.045

for i, accession in enumerate(tip_order):

    ax.plot(
        [strip_start, strip_end],
        [i, i],
        color=species_color(accession),
        linewidth=1.2,
        solid_capstyle="butt"
    )

ax.set_xlim(
    -xmax * 0.02,
    xmax * 1.12
)

ax.set_ylim(
    len(terminals),
    -1
)

ax.set_yticks([])

ax.set_xlabel(
    "Mash-derived genomic distance (minimum-evolution tree)",
    fontsize=12
)

ax.set_title(
    "Genus-wide genomic relationships of Citrobacter",
    fontsize=16,
    fontweight="bold",
    pad=15
)

for spine in [
    "top",
    "right",
    "left"
]:
    ax.spines[spine].set_visible(False)

legend_items = []

for species in major_species:

    legend_items.append(
        Line2D(
            [0],
            [0],
            color=species_colors[species],
            linewidth=4,
            label=(
                f"{species} "
                f"(n={species_counts[species]})"
            )
        )
    )

legend_items.append(
    Line2D(
        [0],
        [0],
        color=OTHER_COLOR,
        linewidth=4,
        label="Other species"
    )
)

ax.legend(
    handles=legend_items,
    loc="center left",
    bbox_to_anchor=(1.01, 0.5),
    fontsize=8,
    frameon=False
)

fig.text(
    0.5,
    0.015,
    (
        "Whole-genome Mash distances; FastME minimum-evolution "
        "topology. Tip strip indicates reported species. "
        "Display root is arbitrary."
    ),
    ha="center",
    fontsize=9
)

fig.savefig(
    FIGURE,
    dpi=600,
    format="jpeg",
    bbox_inches="tight",
    pil_kwargs={
        "quality": 90,
        "optimize": True
    }
)

plt.close(fig)

print("Figure saved:", FIGURE)

# ============================================================
# 10. SAVE EXCEL SOURCE DATA
# ============================================================

print("\n[10] Saving tree metadata")

tree_metadata = df.copy()

tree_metadata["Tree_Tip_ID"] = tree_metadata[
    "Assembly_Accession"
]

tree_metadata["Tree_Tip_Order"] = (
    tree_metadata["Assembly_Accession"]
    .map({
        accession: i + 1
        for i, accession in enumerate(tip_order)
    })
)

tree_metadata["Phylogeny_Method"] = (
    "Mash k=21, sketch=2000; FastME minimum evolution"
)

tree_metadata["Reported_Species_Color"] = (
    tree_metadata["Species"].map(
        lambda s: (
            matplotlib.colors.to_hex(
                species_colors[s]
            )
            if s in species_colors
            else OTHER_COLOR
        )
    )
)

tree_metadata = tree_metadata.sort_values(
    "Tree_Tip_Order"
)

species_summary = (
    df.groupby("Species")
    .size()
    .reset_index(name="Genome_Count")
    .sort_values(
        "Genome_Count",
        ascending=False
    )
)

source_column = "Final_One_Health_Source"

if source_column in df.columns:

    source_summary = (
        df.groupby(source_column)
        .size()
        .reset_index(name="Genome_Count")
    )

else:

    source_summary = pd.DataFrame(
        columns=[
            source_column,
            "Genome_Count"
        ]
    )

parameters = pd.DataFrame([
    ["Genome count", EXPECTED],
    ["Genome selection", "Final One Health master"],
    ["Distance method", "Mash"],
    ["Mash k-mer length", KMER_SIZE],
    ["Mash sketch size", SKETCH_SIZE],
    ["Phylogenetic method", "FastME minimum evolution"],
    ["Tree rooting", "Unrooted; arbitrary display orientation"],
    ["Minimum Mash distance", float(upper.min())],
    ["Median Mash distance", float(np.median(upper))],
    ["Maximum Mash distance", float(upper.max())],
    [
        "Saturated Mash pairs",
        int((upper >= 1.0).sum())
    ],
    ["Tree tips", len(tree_accessions)]
], columns=["Parameter", "Value"])

with pd.ExcelWriter(
    EXCEL,
    engine="openpyxl"
) as writer:

    tree_metadata.to_excel(
        writer,
        sheet_name="TREE_METADATA",
        index=False
    )

    species_summary.to_excel(
        writer,
        sheet_name="SPECIES_SUMMARY",
        index=False
    )

    source_summary.to_excel(
        writer,
        sheet_name="SOURCE_SUMMARY",
        index=False
    )

    parameters.to_excel(
        writer,
        sheet_name="TREE_PARAMETERS",
        index=False
    )

    for sheet in writer.sheets.values():
        sheet.freeze_panes = "B2"
        sheet.auto_filter.ref = sheet.dimensions

# ============================================================
# FINISH
# ============================================================

print("\n" + "=" * 78)
print("CITROBACTER PHYLOGENETIC ANALYSIS COMPLETE")
print("=" * 78)

print("Genomes included:", EXPECTED)
print("Species represented:", len(species_counts))
print("Tree tips:", len(tree_accessions))

print("\nOUTPUT TREE:")
print(FINAL_TREE)

print("\n600-DPI FIGURE:")
print(FIGURE)

print("\nSOURCE DATA EXCEL:")
print(EXCEL)

print("\nAll original genomic FASTA files preserved.")

print("=" * 78)

