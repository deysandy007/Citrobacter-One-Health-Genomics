#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
import re
import math
import colorsys
import textwrap

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgba

from Bio import Phylo
from PIL import Image


# ============================================================
# PATHS
# ============================================================

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

BASE = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN"
)

OUT = BASE / "09_SEPARATE_SPECIES_FIGURES"
OUT.mkdir(parents=True, exist_ok=True)

TREE_FILE = ROOT / (
    "05_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk"
)

MASTER_FILE = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

SNP_FILE = BASE / (
    "04_PROTEIN_SNP/"
    "Citrobacter_2129_CHROMOSOMAL_COLISTIN_"
    "PROTEIN_SNP_CORRECTED.xlsx"
)

HAP_FILE = BASE / (
    "05_HAPLOTYPE/"
    "Citrobacter_COLISTIN_PROTEIN_HAPLOTYPE_ANALYSIS.xlsx"
)

STAT_FILE = BASE / (
    "06_PHYLOGENETIC_VALIDATION/"
    "Citrobacter_COLISTIN_PHYLOGENETIC_CLUSTERING.xlsx"
)

EXCEL = OUT / "Citrobacter_TWO_SPECIES_FIGURE_SOURCE_MASTER_V2.xlsx"

DPI = 600
MAX_JPEG_BYTES = 25 * 1024 * 1024

CONFIG = [
    {
        "species": "Citrobacter freundii",
        "gene": "phoQ",
        "title": "Citrobacter freundii | PhoQ polymorphisms",
        "prefix": "FIG_01_C_FREUNDII_PHOQ_V2",
        "variants": ["V72I", "S92A", "Q107K", "V306I"],
        "branch_color": "#416C91",
    },
    {
        "species": "Citrobacter portucalensis",
        "gene": "pmrB",
        "title": "Citrobacter portucalensis | PmrB polymorphisms",
        "prefix": "FIG_02_C_PORTUCALENSIS_PMRB_V2",
        "variants": ["P3L", "E134D", "N213H", "N229S", "I281S"],
        "branch_color": "#007E87",
    },
]

ID_RE = re.compile(r"GC[AF]_\d+\.\d+", re.I)

MISSING_COLOR = "#D8DDE4"

ONE_HEALTH_FIXED = {
    "human": "#E69F00",
    "animal": "#56B4E9",
    "environment": "#009E73",
}

VARIANT_PRESENT = "#174A7E"
VARIANT_ABSENT = "#EFF2F6"
NOT_ASSESSED = "#9DA5B2"
HAPLOTYPE_PRESENT = "#8B5CF6"

RECOVERY_CMAP = plt.get_cmap("viridis")


def accession(value):
    match = ID_RE.search(str(value))
    return match.group(0).upper() if match else None


def normalize(value):
    return re.sub(r"[^a-z0-9]", "", str(value).lower())


def find_col(df, names):
    lookup = {
        normalize(col): col
        for col in df.columns
    }

    for name in names:
        if normalize(name) in lookup:
            return lookup[normalize(name)]

    return None


def clean_value(value):
    if pd.isna(value):
        return "Missing"

    value = str(value).strip()

    if value.lower() in {
        "", "na", "n/a", "nan",
        "none", "unknown", "missing",
        "not provided", "not available",
        "unclassified",
    }:
        return "Missing"

    return value


def categorical_colors(categories, offset=0):
    mapping = {}

    for i, category in enumerate(
        sorted(set(categories) - {"Missing"})
    ):
        hue = ((i + offset) * 0.61803398875) % 1.0
        lightness = [0.42, 0.58, 0.71][i % 3]
        saturation = 0.73

        mapping[category] = colorsys.hls_to_rgb(
            hue, lightness, saturation
        )

    mapping["Missing"] = MISSING_COLOR

    return mapping


def one_health_colors(categories):
    mapping = {
        "Missing": MISSING_COLOR
    }

    other_index = 0

    for category in sorted(set(categories)):

        if category == "Missing":
            continue

        key = category.lower()

        if key in ONE_HEALTH_FIXED:
            mapping[category] = ONE_HEALTH_FIXED[key]
        else:
            mapping[category] = categorical_colors(
                [category], offset=other_index + 30
            )[category]
            other_index += 1

    return mapping


def legend_rows(items, columns=2):
    return math.ceil(len(items) / columns)


def legend_height(items, columns=2, row_inches=0.29):
    return legend_rows(items, columns) * row_inches


def add_legend_entry(
    ax, x, y, label, color,
    fontsize=7.2, width_chars=43
):
    ax.add_patch(
        Rectangle(
            (x, y - 0.115),
            0.11,
            0.11,
            facecolor=color,
            edgecolor="#9099A5",
            linewidth=0.25,
        )
    )

    label = str(label)

    lines = textwrap.wrap(
        label,
        width=width_chars,
        break_long_words=True,
        break_on_hyphens=False,
    )

    if not lines:
        lines = [label]

    ax.text(
        x + 0.15,
        y,
        "\n".join(lines),
        fontsize=fontsize,
        va="top",
        color="#222832",
        linespacing=1.0,
    )


def legend_section(ax, y, title, mapping, row_height=0.29):
    ax.text(
        0.02,
        y,
        title,
        fontsize=10,
        fontweight="bold",
        va="top",
        color="#1F2937",
    )

    y -= 0.32

    entries = sorted(
        mapping.items(),
        key=lambda item: (
            item[0] == "Missing",
            item[0].lower()
        )
    )

    # Always show the full category set.
    # Two-column layout gives longer names more space.
    rows = math.ceil(len(entries) / 2)

    for index, (label, color) in enumerate(entries):

        col = index // rows
        row = index % rows

        x = 0.02 + col * 0.50

        add_legend_entry(
            ax,
            x,
            y - row * row_height,
            label,
            color,
            fontsize=7.0,
            width_chars=35,
        )

    y -= rows * row_height + 0.20

    return y


def safe_jpeg(fig, output):
    fig.savefig(
        output,
        format="jpeg",
        dpi=DPI,
        facecolor="white",
        pil_kwargs={
            "quality": 85,
            "optimize": True,
            "progressive": True,
            "dpi": (DPI, DPI),
        },
    )

    if output.stat().st_size <= MAX_JPEG_BYTES:
        return

    with Image.open(output) as original:
        image = original.convert("RGB")

        for quality in [78, 70, 62, 55, 48, 40, 32]:
            image.save(
                output,
                "JPEG",
                quality=quality,
                optimize=True,
                progressive=True,
                dpi=(DPI, DPI),
            )

            if output.stat().st_size <= MAX_JPEG_BYTES:
                return

    raise RuntimeError(
        f"Unable to compress {output.name} below 25 MB"
    )


print("=" * 80)
print("CITROBACTER — TWO SEPARATE PHYLOGENETIC MUTATION FIGURES")
print("=" * 80)

for path in [
    TREE_FILE, MASTER_FILE,
    SNP_FILE, HAP_FILE, STAT_FILE
]:
    if not path.is_file():
        raise FileNotFoundError(path)

if EXCEL.exists():
    raise RuntimeError(
        "Output source workbook already exists. "
        "Existing files are preserved."
    )

for cfg in CONFIG:
    for suffix in ["_600DPI.jpg", ".pdf"]:
        path = OUT / (cfg["prefix"] + suffix)
        if path.exists():
            raise RuntimeError(
                f"Output exists: {path}"
            )


# ============================================================
# READ MASTER
# ============================================================

print("\n[1] Reading final 2,129-genome master")

master = pd.read_excel(
    MASTER_FILE,
    sheet_name="FINAL_INTEGRATED_MASTER",
)

id_col = find_col(master, ["Assembly_Accession"])
species_col = find_col(master, ["Species"])

country_col = find_col(master, [
    "Country",
    "Collection_Country",
    "Country_of_Origin",
    "Isolation_Country",
    "Geo_Loc_Name_Country",
])

onehealth_col = find_col(master, [
    "One_Health_Source",
    "OneHealth_Source",
    "One_Health_Category",
    "OneHealth_Category",
    "Source_Category",
    "Source_Group",
    "Host_Category",
    "Host_Group",
    "One_Health",
])

isolation_col = find_col(master, [
    "Isolation_Source",
    "Isolation_Source_Normalized",
    "Isolate_Source",
    "Sample_Source",
    "Sample_Type",
    "Source_Detail",
])

mlst_col = find_col(master, [
    "MLST_ST",
    "MLST_Sequence_Type",
    "Conventional_MLST_ST",
    "MLST_Assigned_ST",
    "MLST_ST_Number",
    "Sequence_Type",
    "MLST_SequenceType",
])

cgmlst_col = find_col(master, [
    "cgMLST_Recovery_Percent",
])

if id_col is None or species_col is None:
    raise RuntimeError("Master accession/species column missing")

if country_col is None or onehealth_col is None:
    raise RuntimeError(
        "Country or One Health column not identified"
    )

master["_Genome"] = master[id_col].map(accession)

if (
    len(master) != 2129
    or master["_Genome"].isna().any()
    or master["_Genome"].duplicated().any()
):
    raise RuntimeError("Unexpected master genome IDs")

meta = master.set_index("_Genome", drop=False)

meta["Plot_Species"] = meta[species_col].map(clean_value)
meta["Plot_Country"] = meta[country_col].map(clean_value)
meta["Plot_OneHealth"] = meta[onehealth_col].map(clean_value)

meta["Plot_Isolation"] = (
    meta[isolation_col].map(clean_value)
    if isolation_col
    else "Missing"
)

meta["Plot_MLST"] = (
    meta[mlst_col].map(clean_value)
    if mlst_col
    else "Missing"
)

if cgmlst_col:
    meta["Plot_cgMLST"] = pd.to_numeric(
        meta[cgmlst_col],
        errors="coerce",
    )
else:
    meta["Plot_cgMLST"] = np.nan

if (
    meta["Plot_cgMLST"].notna().any()
    and meta["Plot_cgMLST"].median() <= 1
):
    meta["Plot_cgMLST"] *= 100

print("Country:", country_col)
print("One Health:", onehealth_col)
print("Isolation:", isolation_col)
print("MLST:", mlst_col)
print("cgMLST:", cgmlst_col)


# ============================================================
# SNP DATA
# ============================================================

print("\n[2] Loading existing mutation and haplotype data")

proteins = pd.read_excel(
    SNP_FILE,
    sheet_name="PROTEIN_LEVEL",
)

mutations = pd.read_excel(
    SNP_FILE,
    sheet_name="AA_SUBSTITUTIONS",
)

haplotypes = pd.read_excel(
    HAP_FILE,
    sheet_name="GENOME_HAPLOTYPES",
)

phylo_stats = pd.read_excel(
    STAT_FILE,
    sheet_name="PHYLOGENETIC_TESTS",
)

for frame in [proteins, mutations, haplotypes]:
    frame["Genome"] = frame["Genome"].map(accession)

eligible = set(
    zip(
        proteins.loc[
            proteins["Mutation_Status"]
            == "COMPLETE_SAME_LENGTH_PROTEIN",
            "Genome"
        ],
        proteins.loc[
            proteins["Mutation_Status"]
            == "COMPLETE_SAME_LENGTH_PROTEIN",
            "Species"
        ],
        proteins.loc[
            proteins["Mutation_Status"]
            == "COMPLETE_SAME_LENGTH_PROTEIN",
            "Gene"
        ],
    )
)

mutation_map = (
    mutations.groupby(
        ["Genome", "Species", "Gene"]
    )["AA_Change"]
    .agg(lambda x: set(x.dropna().astype(str)))
    .to_dict()
)


# ============================================================
# PHYLOGENETIC TREE
# ============================================================

print("\n[3] Reading existing phylogenetic tree")

tree = Phylo.read(
    str(TREE_FILE),
    "newick"
)

tips = tree.get_terminals()

if len(tips) != 2129:
    raise RuntimeError("Expected 2,129 tree tips")

tree_ids = [
    accession(tip.name)
    for tip in tips
]

if set(tree_ids) != set(meta.index):
    raise RuntimeError(
        "Tree and genome master accessions differ"
    )

depths = tree.depths()

if max(depths.values()) <= 0:
    depths = tree.depths(unit_branch_lengths=True)

print("Tree and master accessions matched")


# ============================================================
# CREATE BOTH FIGURES
# ============================================================

all_source_rows = []
all_summary_rows = []

for figure_no, cfg in enumerate(CONFIG, 1):

    species = cfg["species"]
    gene = cfg["gene"]
    variants = cfg["variants"]

    print("\n" + "=" * 75)
    print(f"FIGURE {figure_no}: {species}")
    print("=" * 75)

    selected_tips = [
        tip for tip in tips
        if meta.at[
            accession(tip.name),
            "Plot_Species"
        ] == species
    ]

    genome_order = [
        accession(tip.name)
        for tip in selected_tips
    ]

    n = len(genome_order)

    if n == 0:
        raise RuntimeError(
            f"No genomes for {species}"
        )

    subset = meta.loc[genome_order]

    countries = sorted(
        set(subset["Plot_Country"])
    )

    # Retain every original isolation source in Excel.
    # Display the 12 most frequent recorded categories
    # separately; group the remainder only in the figure.
    isolation_counts = subset["Plot_Isolation"].value_counts()

    main_isolation_sources = [
        name
        for name in isolation_counts.index
        if name != "Missing"
    ][:12]

    isolation_sources = list(main_isolation_sources)

    if any(
        name not in main_isolation_sources
        and name != "Missing"
        for name in isolation_counts.index
    ):
        isolation_sources.append("Other recorded sources")

    if "Missing" in isolation_counts.index:
        isolation_sources.append("Missing")

    onehealth_sources = sorted(
        set(subset["Plot_OneHealth"])
    )

    country_colors = categorical_colors(countries)
    isolation_colors = categorical_colors(
        isolation_sources, offset=30
    )

    isolation_colors["Other recorded sources"] = "#A7A1B7"
    isolation_colors["Missing"] = MISSING_COLOR
    health_colors = one_health_colors(
        onehealth_sources
    )

    # Explicitly calculate space required for the right legend.
    country_rows = legend_rows(countries)
    isolation_rows = legend_rows(isolation_sources)
    health_rows = legend_rows(onehealth_sources)

    legend_required = (
        3.1
        + legend_height(countries)
        + legend_height(isolation_sources)
        + legend_height(onehealth_sources)
        + 0.35 * (len(variants) + 7)
    )

    FIG_W = 22
    FIG_H = max(
        22.0,
        (legend_required + 3.5) / 0.860
    )

    print("Genomes:", n)
    print("Countries:", len(countries))
    print("Isolation-source categories:", len(isolation_sources))
    print("Figure canvas:", FIG_W, "x", round(FIG_H, 2), "inches")

    # --------------------------------------------------------
    # RETAIN ORIGINAL TREE ORDER
    # --------------------------------------------------------

    positions = {
        tip: float(index)
        for index, tip in enumerate(selected_tips)
    }

    subtree_counts = {}
    segments = []

    for node in tree.find_clades(order="postorder"):

        if node.is_terminal():
            subtree_counts[node] = (
                1 if node in positions else 0
            )
            continue

        present = [
            child for child in node.clades
            if subtree_counts.get(child, 0) > 0
        ]

        subtree_counts[node] = sum(
            subtree_counts[ch] for ch in present
        )

        if not present:
            continue

        child_y = [
            positions[ch] for ch in present
        ]

        weights = [
            subtree_counts[ch] for ch in present
        ]

        positions[node] = float(
            np.average(child_y, weights=weights)
        )

        px = depths[node]

        if len(child_y) > 1:
            segments.append([
                (px, min(child_y)),
                (px, max(child_y))
            ])

        for child in present:
            segments.append([
                (px, positions[child]),
                (depths[child], positions[child])
            ])

    # --------------------------------------------------------
    # METADATA + MUTATION TRACKS
    # --------------------------------------------------------

    track_labels = [
        "Country",
        "One Health",
        "Isolation source",
        "MLST status",
        "cgMLST recovery",
    ] + variants + ["Combined haplotype"]

    track_count = len(track_labels)

    colors = np.ones(
        (n, track_count, 4),
        dtype=np.float32
    )

    track_counts = Counter()
    assessable_count = 0

    for i, genome in enumerate(genome_order):

        row = subset.loc[genome]

        country = row["Plot_Country"]
        health = row["Plot_OneHealth"]
        isolation = row["Plot_Isolation"]
        mlst = row["Plot_MLST"]
        recovery = row["Plot_cgMLST"]

        colors[i, 0] = to_rgba(
            country_colors[country]
        )

        colors[i, 1] = to_rgba(
            health_colors[health]
        )

        isolation_display = (
            isolation
            if isolation in main_isolation_sources
            else (
                "Missing"
                if isolation == "Missing"
                else "Other recorded sources"
            )
        )

        colors[i, 2] = to_rgba(
            isolation_colors[isolation_display]
        )

        colors[i, 3] = to_rgba(
            "#2A9D8F"
            if mlst != "Missing"
            else MISSING_COLOR
        )

        if pd.notna(recovery):
            colors[i, 4] = RECOVERY_CMAP(
                np.clip(
                    (float(recovery) - 90) / 10,
                    0, 1
                )
            )
        else:
            colors[i, 4] = to_rgba(MISSING_COLOR)

        key = (
            genome,
            species,
            gene
        )

        assessable = key in eligible
        observed = mutation_map.get(
            key, set()
        )

        if assessable:
            assessable_count += 1

        for j, mutation in enumerate(variants):

            present = (
                assessable
                and mutation in observed
            )

            colors[i, 5 + j] = to_rgba(
                VARIANT_PRESENT
                if present
                else (
                    VARIANT_ABSENT
                    if assessable
                    else NOT_ASSESSED
                )
            )

            if present:
                track_counts[mutation] += 1

        combined = (
            assessable
            and all(
                mutation in observed
                for mutation in variants
            )
        )

        colors[i, -1] = to_rgba(
            HAPLOTYPE_PRESENT
            if combined
            else (
                VARIANT_ABSENT
                if assessable
                else NOT_ASSESSED
            )
        )

        if combined:
            track_counts["Combined haplotype"] += 1

        source = {
            "Genome": genome,
            "Species": species,
            "Protein": gene,
            "Tree_Tip_Order": i + 1,
            "Country": country,
            "One_Health_Source": health,
            "Isolation_Source": isolation,
            "MLST_ST": (
                mlst
                if mlst != "Missing"
                else pd.NA
            ),
            "cgMLST_Recovery_Percent": recovery,
            "Protein_Assessable": assessable,
        }

        for mutation in variants:
            source[mutation] = (
                "PRESENT"
                if assessable and mutation in observed
                else (
                    "ABSENT"
                    if assessable
                    else "NOT_ASSESSED"
                )
            )

        source["Combined_Haplotype"] = (
            "PRESENT"
            if combined
            else (
                "ABSENT"
                if assessable
                else "NOT_ASSESSED"
            )
        )

        all_source_rows.append(source)

    # --------------------------------------------------------
    # FIGURE
    # --------------------------------------------------------

    fig = plt.figure(
        figsize=(FIG_W, FIG_H),
        facecolor="white"
    )

    fig.text(
        0.035,
        0.975,
        cfg["title"],
        fontsize=19,
        fontweight="bold",
        va="top"
    )

    fig.text(
        0.035,
        0.953,
        f"{n} genomes | Whole-genome Mash/FastME tree | "
        f"{assessable_count} proteins eligible for mutation comparison",
        fontsize=10,
        va="top"
    )

    # Left: phylogeny
    tree_ax = fig.add_axes([
        0.035,
        0.105,
        0.425,
        0.790
    ])

    tree_ax.add_collection(
        LineCollection(
            segments,
            colors=cfg["branch_color"],
            linewidths=0.55,
            alpha=0.9,
            rasterized=True,
        )
    )

    xmax = max(
        depths[tip] for tip in selected_tips
    )

    tree_ax.set_xlim(
        -xmax * 0.012,
        xmax * 1.025
    )

    tree_ax.set_ylim(
        n - 0.5,
        -0.5
    )

    tree_ax.set_yticks([])

    tree_ax.set_xlabel(
        "Whole-genome phylogenetic distance",
        fontsize=10
    )

    tree_ax.tick_params(
        axis="x",
        labelsize=8
    )

    for side in ["left", "top", "right"]:
        tree_ax.spines[side].set_visible(False)

    # Middle: numbered metadata and SNP tracks
    heat_ax = fig.add_axes([
        0.475,
        0.105,
        0.215,
        0.790
    ])

    heat_ax.imshow(
        colors,
        interpolation="nearest",
        aspect="auto",
        origin="upper",
        extent=[
            -0.5,
            track_count - 0.5,
            n - 0.5,
            -0.5
        ],
        rasterized=True
    )

    heat_ax.set_ylim(
        n - 0.5, -0.5
    )

    heat_ax.set_xticks(
        np.arange(track_count)
    )

    heat_ax.set_xticklabels(
        [str(i) for i in range(1, track_count + 1)],
        fontsize=11,
        fontweight="bold"
    )

    heat_ax.xaxis.tick_top()

    heat_ax.tick_params(
        axis="x",
        length=0,
        pad=7
    )

    heat_ax.set_yticks([])

    for boundary in np.arange(0.5, track_count, 1):
        heat_ax.axvline(
            boundary,
            color="white",
            linewidth=1.0
        )

    for spine in heat_ax.spines.values():
        spine.set_visible(False)

    # --------------------------------------------------------
    # RIGHT-SIDE LEGEND: FIXED SEPARATE AREA
    # --------------------------------------------------------

    legend_ax = fig.add_axes([
        0.725,
        0.075,
        0.255,
        0.860
    ])

    # Use physical inches as vertical units.
    # This keeps text spacing consistent when height changes.
    legend_height_inches = FIG_H * 0.860

    legend_ax.set_xlim(0, 1)
    legend_ax.set_ylim(
        0,
        legend_height_inches
    )
    legend_ax.axis("off")

    y = legend_height_inches - 0.05

    legend_ax.text(
        0.02,
        y,
        "TRACK DEFINITIONS",
        fontsize=11,
        fontweight="bold",
        va="top"
    )

    y -= 0.34

    for j, label in enumerate(track_labels, 1):

        legend_ax.text(
            0.02,
            y,
            f"{j}. {label}",
            fontsize=8,
            va="top"
        )

        y -= 0.245

    y -= 0.20

    legend_ax.text(
        0.02,
        y,
        "MUTATION STATUS",
        fontsize=10,
        fontweight="bold",
        va="top"
    )

    y -= 0.30

    status_entries = [
        ("Variant present", VARIANT_PRESENT),
        ("Variant absent", VARIANT_ABSENT),
        ("Protein not assessable", NOT_ASSESSED),
        ("Complete haplotype", HAPLOTYPE_PRESENT),
        ("MLST ST assigned", "#2A9D8F"),
        ("Missing metadata / ST", MISSING_COLOR),
    ]

    for label, color in status_entries:

        add_legend_entry(
            legend_ax,
            0.02,
            y,
            label,
            color,
            fontsize=7.6,
        )

        y -= 0.26

    y -= 0.13

    y = legend_section(
        legend_ax,
        y,
        "ONE HEALTH SOURCE",
        health_colors
    )

    y = legend_section(
        legend_ax,
        y,
        "COUNTRY OF ORIGIN — ALL COUNTRIES",
        country_colors
    )

    y = legend_section(
        legend_ax,
        y,
        "ISOLATION SOURCE — ALL CATEGORIES",
        isolation_colors
    )

    # cgMLST scale below categorical legends.
    legend_ax.text(
        0.02,
        y,
        "cgMLST RECOVERY (%)",
        fontsize=10,
        fontweight="bold",
        va="top"
    )

    y -= 0.32

    for i in range(80):
        value = i / 79

        legend_ax.add_patch(
            Rectangle(
                (
                    0.02 + value * 0.76,
                    y - 0.14
                ),
                0.76 / 79 + 0.001,
                0.14,
                facecolor=RECOVERY_CMAP(value),
                linewidth=0
            )
        )

    legend_ax.text(
        0.02, y - 0.23,
        "90%",
        fontsize=7
    )

    legend_ax.text(
        0.40, y - 0.23,
        "95%",
        fontsize=7
    )

    legend_ax.text(
        0.78, y - 0.23,
        "100%",
        fontsize=7,
        ha="right"
    )

    if y - 0.30 < 0:
        raise RuntimeError(
            "Legend requires more vertical space. "
            "Increase the figure height; no overlapping "
            "output has been accepted."
        )

    fig.text(
        0.035,
        0.035,
        "Variants are relative to species-specific study-modal "
        "protein sequences. They are not confirmed colistin-"
        "resistance mutations. Missing protein calls are "
        "not interpreted as gene deletions.",
        fontsize=8,
        va="bottom"
    )

    # --------------------------------------------------------
    # SAVE
    # --------------------------------------------------------

    jpg = OUT / (
        cfg["prefix"] + "_600DPI.jpg"
    )

    pdf = OUT / (
        cfg["prefix"] + ".pdf"
    )

    print("Saving JPEG:", jpg.name)

    safe_jpeg(fig, jpg)

    print("Saving PDF:", pdf.name)

    fig.savefig(
        pdf,
        format="pdf",
        dpi=300,
        facecolor="white"
    )

    plt.close(fig)

    all_summary_rows.append({
        "Species": species,
        "Gene": gene,
        "Total_Genomes": n,
        "Protein_Assessable": assessable_count,
        "Countries": len(countries),
        "Isolation_Categories": len(isolation_sources),
        "Combined_Haplotype_Carriers": (
            track_counts["Combined haplotype"]
        ),
        "JPEG": str(jpg),
        "PDF": str(pdf),
    })

    print("JPEG size:", round(jpg.stat().st_size / 1048576, 2), "MB")
    print("PDF size:", round(pdf.stat().st_size / 1048576, 2), "MB")


# ============================================================
# SOURCE DATA WORKBOOK
# ============================================================

print("\n[4] Writing figure source workbook")

source_df = pd.DataFrame(
    all_source_rows
)

summary_df = pd.DataFrame(
    all_summary_rows
)

# Preserve all 2,129 genomes in the integrated source workbook.
integrated = master.copy()

# Append figure-specific columns with distinct prefixes.
for cfg in CONFIG:

    species = cfg["species"]
    prefix = (
        "PhoQ_Freundii"
        if cfg["gene"] == "phoQ"
        else "PmrB_Portucalensis"
    )

    subset = source_df[
        source_df["Species"] == species
    ].copy()

    figure_columns = [
        "Genome",
        "Protein_Assessable",
        "Combined_Haplotype",
    ] + cfg["variants"]

    subset = subset[figure_columns]

    subset = subset.rename(
        columns={
            c: f"{prefix}_{c}"
            for c in figure_columns
            if c != "Genome"
        }
    )

    integrated = integrated.merge(
        subset,
        left_on="_Genome",
        right_on="Genome",
        how="left",
        validate="one_to_one"
    )

    integrated = integrated.drop(
        columns=["Genome"]
    )

if len(integrated) != 2129:
    raise RuntimeError(
        "Integrated master genome count changed"
    )

with pd.ExcelWriter(
    EXCEL,
    engine="openpyxl"
) as writer:

    integrated.to_excel(
        writer,
        sheet_name="COMPLETE_2129_MASTER",
        index=False
    )

    source_df[
        source_df["Species"] == "Citrobacter freundii"
    ].to_excel(
        writer,
        sheet_name="FIG1_FREUNDII_SOURCE",
        index=False
    )

    source_df[
        source_df["Species"] == "Citrobacter portucalensis"
    ].to_excel(
        writer,
        sheet_name="FIG2_PORTUCALENSIS_SOURCE",
        index=False
    )

    summary_df.to_excel(
        writer,
        sheet_name="FIGURE_SUMMARY",
        index=False
    )

    phylo_stats.to_excel(
        writer,
        sheet_name="PHYLOGENETIC_STATISTICS",
        index=False
    )

    pd.DataFrame([
        {
            "Parameter": "Tree",
            "Value": str(TREE_FILE)
        },
        {
            "Parameter": "Protein variation",
            "Value": str(SNP_FILE)
        },
        {
            "Parameter": "Reference definition",
            "Value": "Species-specific study-modal protein"
        },
        {
            "Parameter": "Conventional MLST",
            "Value": (
                "Only existing valid sequence types; "
                "no new ST assignments"
            )
        },
        {
            "Parameter": "cgMLST",
            "Value": (
                "Recovery from study-specific "
                "2,674-locus candidate panel"
            )
        },
        {
            "Parameter": "Mutation interpretation",
            "Value": (
                "Exploratory amino-acid polymorphisms; "
                "resistance phenotype not established"
            )
        },
    ]).to_excel(
        writer,
        sheet_name="METHODS",
        index=False
    )


print("\n" + "=" * 80)
print("BOTH SPECIES FIGURES COMPLETED")
print("=" * 80)

for file in sorted(OUT.glob("*")):

    if file.suffix.lower() in {
        ".jpg", ".pdf", ".xlsx"
    }:
        print(
            file.name,
            "—",
            round(
                file.stat().st_size / 1048576,
                2
            ),
            "MB"
        )

print("\nGenomes retained in master:", len(integrated))
print("Figure source genomes:", len(source_df))

print("\nOutput directory:")
print(OUT)

print("=" * 80)
