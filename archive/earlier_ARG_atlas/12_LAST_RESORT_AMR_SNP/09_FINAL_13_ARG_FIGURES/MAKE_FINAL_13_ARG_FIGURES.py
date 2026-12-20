#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
import re
import math
import textwrap

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle
from Bio import Phylo
from PIL import Image


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")
BASE = ROOT / "12_LAST_RESORT_AMR_SNP"

OUT = BASE / "09_FINAL_13_ARG_FIGURES"
OUT.mkdir(parents=True, exist_ok=True)

MASTER_PATH = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

ARG_PATH = BASE / (
    "04_ACQUIRED_ARG_EVOLUTION/"
    "Citrobacter_2129_ACQUIRED_LAST_RESORT_ARG_EVOLUTION_MASTER.xlsx"
)

TREE_PATH = ROOT / (
    "05_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk"
)

OUTPUT_EXCEL = OUT / "Citrobacter_COMPLETE_2129_ARG_MASTER.xlsx"

DPI = 600
MAX_MB = 25

FAMILIES = [
    "NDM", "KPC", "IMP", "VIM", "OXA48", "GES",
    "MCR1", "MCR3", "MCR8", "MCR10",
    "TMEXC", "TMEXD", "TOPRJ"
]

FAMILY_COLORS = {
    "NDM": "#0072B2",
    "KPC": "#D55E00",
    "IMP": "#6A51A3",
    "VIM": "#009E73",
    "OXA48": "#CC79A7",
    "GES": "#A6761D",
    "MCR1": "#0072B2",
    "MCR3": "#009E73",
    "MCR8": "#D55E00",
    "MCR10": "#9467BD",
    "TMEXC": "#0072B2",
    "TMEXD": "#D55E00",
    "TOPRJ": "#009E73",
}

ONE_HEALTH_COLORS = {
    "Human": "#E69F00",
    "Animal": "#56B4E9",
    "Environment": "#009E73",
    "Other": "#9299A5",
    "Missing": "#D9DDE4",
}

QC_COLORS = {
    "FULL_LENGTH_COMPARABLE": "#0072B2",
    "TERMINAL_LENGTH_DIFFERENCE": "#E69F00",
    "CANDIDATE_INTERNAL_INDEL": "#D55E00",
    "PARTIAL_OR_LENGTH_DIVERGENT": "#CC79A7",
    "MIXED_QC": "#9467BD",
    "Missing": "#D9DDE4",
}

ACCESSION = re.compile(r"GC[AF]_\d+\.\d+", re.I)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.6,
    "savefig.facecolor": "white"
})


# ============================================================
# HELPERS
# ============================================================

def accession(x):
    m = ACCESSION.search(str(x))
    return m.group(0).upper() if m else None


def normal(x):
    return re.sub(r"[^a-z0-9]", "", str(x).lower())


def col(df, aliases):
    lookup = {normal(c): c for c in df.columns}
    for name in aliases:
        if normal(name) in lookup:
            return lookup[normal(name)]
    return None


def clean(x):
    if pd.isna(x):
        return "Missing"

    x = str(x).strip()

    if x.lower() in {
        "", "nan", "none", "missing", "unknown",
        "not available", "not provided", "n/a"
    }:
        return "Missing"

    return x


def health_category(x):
    x = clean(x)
    lower = x.lower()

    if lower == "human":
        return "Human"
    if lower == "animal":
        return "Animal"
    if lower in ("environment", "environmental"):
        return "Environment"
    if x == "Missing":
        return "Missing"

    return "Other"


def palette(values, cmap_name="tab20"):
    names = sorted(set(values))
    cmap = plt.get_cmap(cmap_name)

    colors = {
        name: cmap(i % 20)
        for i, name in enumerate(names)
    }

    colors["Missing"] = "#D9DDE4"
    return colors


def save_figure(fig, stem):
    jpg = OUT / f"{stem}_600DPI.jpg"
    pdf = OUT / f"{stem}.pdf"

    for target in (jpg, pdf):
        if target.exists():
            raise RuntimeError(
                f"Output already exists: {target}"
            )

    fig.savefig(
        jpg,
        format="jpeg",
        dpi=DPI,
        facecolor="white",
        pil_kwargs={
            "quality": 84,
            "optimize": True,
            "progressive": True,
            "dpi": (DPI, DPI)
        }
    )

    max_bytes = MAX_MB * 1048576

    if jpg.stat().st_size > max_bytes:
        with Image.open(jpg) as im:
            rgb = im.convert("RGB")

            for quality in (76, 67, 58, 49, 40, 32):
                rgb.save(
                    jpg,
                    "JPEG",
                    quality=quality,
                    optimize=True,
                    progressive=True,
                    dpi=(DPI, DPI)
                )

                if jpg.stat().st_size <= max_bytes:
                    break

    if jpg.stat().st_size > max_bytes:
        raise RuntimeError(
            f"JPEG exceeds {MAX_MB} MB: {jpg}"
        )

    fig.savefig(
        pdf,
        format="pdf",
        dpi=300,
        facecolor="white"
    )

    plt.close(fig)

    return jpg, pdf


def tree_segments(tree, included, depths):
    positions = {
        node: float(i)
        for i, node in enumerate(included)
    }

    counts = {}
    segments = []

    for node in tree.find_clades(order="postorder"):

        if node.is_terminal():
            counts[node] = 1 if node in positions else 0
            continue

        children = [
            ch for ch in node.clades
            if counts.get(ch, 0) > 0
        ]

        counts[node] = sum(counts[ch] for ch in children)

        if not children:
            continue

        child_y = [positions[ch] for ch in children]
        weights = [counts[ch] for ch in children]

        positions[node] = float(
            np.average(child_y, weights=weights)
        )

        px = depths[node]

        if len(child_y) > 1:
            segments.append(
                [(px, min(child_y)), (px, max(child_y))]
            )

        for ch in children:
            segments.append(
                [(px, positions[ch]), (depths[ch], positions[ch])]
            )

    return segments


def legend(ax, sections):
    """
    Two-column legend within a dedicated figure area.
    All observed country/species/allele labels are retained.
    """
    ax.axis("off")

    entries = []

    for heading, data in sections:
        entries.append(("heading", heading, None))

        for label, color in data:
            entries.append(("entry", str(label), color))

        entries.append(("space", "", None))

    rows = max(1, math.ceil(len(entries) / 2))

    ax.set_xlim(0, 2)
    ax.set_ylim(rows + 1, -1)

    for index, (kind, label, color) in enumerate(entries):

        column = index // rows
        row = index % rows
        x = column + 0.02

        if kind == "heading":
            ax.text(
                x, row,
                label,
                fontsize=8.0,
                fontweight="bold",
                va="top"
            )

        elif kind == "entry":
            ax.scatter(
                [x + 0.035],
                [row + 0.10],
                color=[color],
                marker="s",
                s=27,
                linewidths=0
            )

            ax.text(
                x + 0.10,
                row,
                label,
                fontsize=6.8,
                va="top"
            )


# ============================================================
# INPUT DATA
# ============================================================

print("=" * 78)
print("CITROBACTER — FINAL 13 ACQUIRED ARG FIGURES")
print("=" * 78)

for path in (MASTER_PATH, ARG_PATH, TREE_PATH):
    if not path.is_file():
        raise FileNotFoundError(path)

if OUTPUT_EXCEL.exists():
    raise RuntimeError(
        "Output Excel already exists. Previous results preserved."
    )

print("\n[1] Reading 2129-genome master")

master = pd.read_excel(
    MASTER_PATH,
    sheet_name="FINAL_INTEGRATED_MASTER"
)

id_col = col(master, ["Assembly_Accession"])
species_col = col(master, ["Species"])
country_col = col(master, ["Country"])
oh_col = col(
    master,
    ["One_Health_Category", "One_Health_Source"]
)
source_col = col(master, ["Isolation_Source"])
mlst_col = col(master, ["MLST_ST"])
cgmlst_col = col(master, ["cgMLST_Recovery_Percent"])

if not all((id_col, species_col, country_col, oh_col)):
    raise RuntimeError(
        "Required accession/species/country/One Health column missing"
    )

master["_Genome"] = master[id_col].map(accession)

if (
    len(master) != 2129
    or master["_Genome"].isna().any()
    or master["_Genome"].duplicated().any()
):
    raise RuntimeError("Expected 2129 unique genomes")

metadata = master.set_index("_Genome", drop=False)

print("Genomes:", len(master))

print("\n[2] Reading ARG proteins and exact substitutions")

proteins = pd.read_excel(
    ARG_PATH, sheet_name="ARG_PROTEIN_COMPARISONS"
)

events = pd.read_excel(
    ARG_PATH, sheet_name="AA_CHANGES_AND_INDELS"
)

references = pd.read_excel(
    ARG_PATH, sheet_name="REFERENCE_MANIFEST"
)

for frame in (proteins, events):
    frame["Genome"] = frame["Genome"].map(accession)

print("ARG proteins:", len(proteins))
print("Alignment events:", len(events))

subs = events[
    (events["Event"] == "SUBSTITUTION") &
    (events["Protein_QC"] == "FULL_LENGTH_COMPARABLE")
].copy()

subs = subs.drop_duplicates([
    "Genome", "Protein_ID", "Family",
    "Gene_Allele", "Change"
])

good = proteins[
    proteins["QC_Status"] == "FULL_LENGTH_COMPARABLE"
].copy()

denom = (
    good.groupby(["Family", "Gene_Allele"])
    .size()
    .reset_index(name="Comparable_Protein_Copies")
)

sub_count = (
    subs.groupby(
        [
            "Family", "Gene_Allele",
            "Reference_Allele", "Change",
            "Reference_Position",
        ],
        dropna=False
    )
    .agg(
        Protein_Copies_With_Change=("Protein_ID", "size"),
        Genomes_With_Change=("Genome", "nunique")
    )
    .reset_index()
)

sub_count = sub_count.merge(
    denom,
    on=["Family", "Gene_Allele"],
    how="left",
    validate="many_to_one"
)

sub_count["Frequency_Percent"] = (
    100 * sub_count["Protein_Copies_With_Change"]
    / sub_count["Comparable_Protein_Copies"]
).round(2)

sub_count["Within_Allele_Class"] = np.where(
    sub_count["Protein_Copies_With_Change"]
    == sub_count["Comparable_Protein_Copies"],
    "FIXED_WITHIN_OBSERVED_ALLELE",
    "VARIABLE_WITHIN_OBSERVED_ALLELE"
)

print("Distinct allele-specific changes:", len(sub_count))

allele_genomes = (
    proteins[
        ["Family", "Gene_Allele", "Genome"]
    ]
    .drop_duplicates()
    .groupby(["Family", "Gene_Allele"])["Genome"]
    .nunique()
    .reset_index(name="Genomes")
)

allele_copies = (
    proteins.groupby(["Family", "Gene_Allele"])
    .size()
    .reset_index(name="Protein_Copies")
)

allele_summary = (
    allele_genomes
    .merge(
        allele_copies,
        on=["Family", "Gene_Allele"],
        how="left"
    )
    .merge(
        denom,
        on=["Family", "Gene_Allele"],
        how="left"
    )
)

allele_summary["Comparable_Protein_Copies"] = (
    allele_summary["Comparable_Protein_Copies"]
    .fillna(0)
    .astype(int)
)

allele_summary["QC_Review_Copies"] = (
    allele_summary["Protein_Copies"]
    - allele_summary["Comparable_Protein_Copies"]
)

ref_lookup = dict(
    zip(references["Family"], references["Reference_Allele"])
)

print("\n[3] Reading phylogenetic tree")

tree = Phylo.read(str(TREE_PATH), "newick")
tips = tree.get_terminals()

if len(tips) != 2129:
    raise RuntimeError("Tree must contain 2129 tips")

if set(accession(t.name) for t in tips) != set(metadata.index):
    raise RuntimeError("Tree and master accessions do not match")

depths = tree.depths()

if max(depths.values()) <= 0:
    depths = tree.depths(unit_branch_lengths=True)


# ============================================================
# ONE FIGURE PER ARG FAMILY
# ============================================================

figure_sources = []
figure_manifest = []

for family in FAMILIES:

    family_proteins = proteins[
        proteins["Family"] == family
    ].copy()

    if family_proteins.empty:
        print("NO DATA:", family)
        continue

    family_alleles = allele_summary[
        allele_summary["Family"] == family
    ].sort_values(
        ["Genomes", "Gene_Allele"],
        ascending=[False, True]
    )

    family_changes = sub_count[
        sub_count["Family"] == family
    ].sort_values(
        ["Gene_Allele", "Reference_Position", "Change"]
    )

    genome_set = set(family_proteins["Genome"])

    selected_tips = [
        tip for tip in tips
        if accession(tip.name) in genome_set
    ]

    genome_order = [
        accession(tip.name)
        for tip in selected_tips
    ]

    n = len(genome_order)

    print("\n" + "-" * 76)
    print(
        family,
        "| Genomes:", n,
        "| Proteins:", len(family_proteins),
        "| Alleles:", len(family_alleles),
        "| AA changes:", len(family_changes)
    )

    # --------------------------------------------------------
    # METADATA
    # --------------------------------------------------------

    species = {
        g: clean(metadata.at[g, species_col])
        for g in genome_order
    }

    country = {
        g: clean(metadata.at[g, country_col])
        for g in genome_order
    }

    health = {
        g: health_category(metadata.at[g, oh_col])
        for g in genome_order
    }

    isolation = {
        g: (
            clean(metadata.at[g, source_col])
            if source_col else "Missing"
        )
        for g in genome_order
    }

    allele_by_genome = (
        family_proteins.groupby("Genome")["Gene_Allele"]
        .agg(lambda x: sorted(set(x.astype(str))))
        .to_dict()
    )

    copy_by_genome = (
        family_proteins.groupby("Genome")
        .size()
        .to_dict()
    )

    qc_by_genome = (
        family_proteins.groupby("Genome")["QC_Status"]
        .agg(
            lambda x: (
                "FULL_LENGTH_COMPARABLE"
                if all(
                    v == "FULL_LENGTH_COMPARABLE"
                    for v in x
                )
                else "MIXED_QC"
            )
        )
        .to_dict()
    )

    species_colors = palette(species.values())
    country_colors = palette(country.values())

    observed_alleles = sorted(
        family_proteins["Gene_Allele"].astype(str).unique()
    )

    allele_colors = palette(observed_alleles)
    allele_colors["Multiple"] = "#665191"

    # Isolation source: 8 most frequent exact descriptions,
    # with every original source retained in Excel.
    main_sources = [
        value
        for value, count in Counter(
            isolation.values()
        ).most_common()
        if value != "Missing"
    ][:8]

    def isolation_group(raw):
        if raw == "Missing":
            return "Missing"
        if raw in main_sources:
            return raw
        return "Other recorded"

    source_groups = {
        g: isolation_group(isolation[g])
        for g in genome_order
    }

    source_colors = palette(source_groups.values())
    source_colors["Other recorded"] = "#9299A5"

    # --------------------------------------------------------
    # PHYLOGENETIC TREE AND TRACKS
    # --------------------------------------------------------

    branches = tree_segments(
        tree, selected_tips, depths
    )

    track_names = [
        "Species", "Country", "One Health",
        "Isolation", "ARG allele", "Protein QC"
    ]

    image = np.ones(
        (n, len(track_names), 4),
        dtype=np.float32
    )

    for i, genome in enumerate(genome_order):

        alleles = allele_by_genome.get(genome, [])

        allele_display = (
            alleles[0]
            if len(alleles) == 1
            else "Multiple"
        )

        qc = qc_by_genome.get(genome, "MIXED_QC")

        colors = [
            species_colors[species[genome]],
            country_colors[country[genome]],
            ONE_HEALTH_COLORS[health[genome]],
            source_colors[source_groups[genome]],
            allele_colors[allele_display],
            QC_COLORS.get(qc, "#9299A5"),
        ]

        for j, color in enumerate(colors):
            image[i, j] = to_rgba(color)

        figure_sources.append({
            "Family": family,
            "Genome": genome,
            "Tree_Tip_Order": i + 1,
            "Species": species[genome],
            "Country": country[genome],
            "One_Health_Source": health[genome],
            "Isolation_Source": isolation[genome],
            "Displayed_Isolation_Group": source_groups[genome],
            "ARG_Alleles": "; ".join(alleles),
            "Protein_Copies": copy_by_genome.get(genome, 0),
            "Protein_QC": qc,
        })

    # --------------------------------------------------------
    # EXACT AA TEXT WITH COPY COUNTS
    # --------------------------------------------------------

    # Each line is ONE substitution, never collapsed or
    # truncated to a top-10 list.
    mutation_lines = []

    for row in family_changes.itertuples(index=False):

        mutation_lines.append({
            "Allele": row.Gene_Allele,
            "Change": row.Change,
            "Position": row.Reference_Position,
            "Genomes": int(row.Genomes_With_Change),
            "Copies": int(row.Protein_Copies_With_Change),
            "Denominator": int(row.Comparable_Protein_Copies),
            "Percent": float(row.Frequency_Percent),
        })

    # Every detected allele appears in the figure.
    allele_lines = [
        {
            "Allele": row.Gene_Allele,
            "Genomes": int(row.Genomes),
            "Copies": int(row.Protein_Copies),
            "Comparable": int(row.Comparable_Protein_Copies),
            "Review": int(row.QC_Review_Copies)
        }
        for row in family_alleles.itertuples(index=False)
    ]

    # --------------------------------------------------------
    # DYNAMIC CANVAS
    # --------------------------------------------------------

    # One figure containing the complete allele and change
    # tables. Height scales with the number of records.
    table_rows = (
        len(allele_lines)
        + len(mutation_lines)
        + 5
    )

    table_height_inches = max(
        5.0,
        table_rows * 0.25
    )

    figure_height = (
        9.0 + table_height_inches
    )

    figure_width = 20.0

    # Reserve minimum text space; do not silently discard
    # records to meet a fixed page size.
    fig = plt.figure(
        figsize=(figure_width, figure_height),
        facecolor="white"
    )

    # Physical-height-aware layout.
    upper_height = 7.0 / figure_height
    upper_bottom = (
        1.0 - (8.1 / figure_height)
    )

    bottom_table = 0.80 / figure_height
    table_h = (
        table_height_inches - 0.9
    ) / figure_height

    fig.text(
        0.045,
        0.985,
        f"Acquired {family} ARG diversity in Citrobacter",
        fontsize=17,
        fontweight="bold",
        va="top"
    )

    fig.text(
        0.045,
        0.975,
        f"{n} genomes | "
        f"{len(family_proteins)} protein copies | "
        f"{len(allele_lines)} allele labels | "
        f"{len(mutation_lines)} exact AA-substitution records",
        fontsize=9,
        va="top"
    )

    # --------------------------------------------------------
    # LEFT: GENOME PHYLOGENY
    # --------------------------------------------------------

    tree_ax = fig.add_axes([
        0.045, upper_bottom,
        0.345, upper_height
    ])

    tree_ax.add_collection(
        LineCollection(
            branches,
            colors="#566677",
            linewidths=0.55,
            rasterized=True
        )
    )

    maximum = max(
        depths[t] for t in selected_tips
    )

    tree_ax.set_xlim(
        -max(maximum * 0.01, 1e-8),
        maximum * 1.025
    )

    tree_ax.set_ylim(n - 0.5, -0.5)
    tree_ax.set_yticks([])

    tree_ax.set_xlabel(
        "Whole-genome phylogenetic distance",
        fontsize=8
    )

    for side in ("top", "right", "left"):
        tree_ax.spines[side].set_visible(False)

    # --------------------------------------------------------
    # MIDDLE: COMPLETE METADATA TRACKS
    # --------------------------------------------------------

    heat_ax = fig.add_axes([
        0.405, upper_bottom,
        0.170, upper_height
    ])

    heat_ax.imshow(
        image,
        aspect="auto",
        interpolation="nearest",
        origin="upper",
        rasterized=True
    )

    heat_ax.set_xticks(range(len(track_names)))
    heat_ax.set_xticklabels(
        track_names,
        rotation=50,
        ha="left",
        fontsize=8
    )

    heat_ax.xaxis.tick_top()
    heat_ax.tick_params(
        axis="x",
        pad=6,
        length=0
    )

    heat_ax.set_yticks([])

    for side in heat_ax.spines:
        heat_ax.spines[side].set_visible(False)

    for x in np.arange(
        0.5, len(track_names), 1
    ):
        heat_ax.axvline(
            x,
            color="white",
            linewidth=1
        )

    # --------------------------------------------------------
    # RIGHT: LEGENDS
    # --------------------------------------------------------

    legend_ax = fig.add_axes([
        0.600, upper_bottom,
        0.385, upper_height
    ])

    legend_sections = [
        (
            "ONE HEALTH",
            [
                (name, ONE_HEALTH_COLORS[name])
                for name in sorted(set(health.values()))
            ]
        ),
        ("SPECIES", sorted(species_colors.items())),
        ("COUNTRY", sorted(country_colors.items())),
        ("ISOLATION", sorted(source_colors.items())),
        ("ARG ALLELE", sorted(allele_colors.items())),
        (
            "PROTEIN QUALITY",
            [
                (name, QC_COLORS[name])
                for name in sorted(
                    set(qc_by_genome.values())
                )
                if name in QC_COLORS
            ]
        )
    ]

    legend(
        legend_ax,
        legend_sections
    )

    # --------------------------------------------------------
    # BOTTOM: ALLELE TABLE + EVERY AA SUBSTITUTION
    # --------------------------------------------------------

    fig.text(
        0.045,
        bottom_table + table_h + 0.015,
        "Complete allele prevalence and exact amino-acid variation",
        fontsize=12,
        fontweight="bold"
    )

    table_ax = fig.add_axes([
        0.045,
        bottom_table,
        0.935,
        table_h
    ])

    table_ax.axis("off")

    rows = []

    rows.append({
        "kind": "heading",
        "text": (
            "ALLELE COUNTS — allele | genomes | "
            "protein copies | comparable copies | QC-review copies"
        )
    })

    for r in allele_lines:
        rows.append({
            "kind": "allele",
            "text": (
                f"{r['Allele']}  |  "
                f"Genomes: {r['Genomes']}  |  "
                f"Copies: {r['Copies']}  |  "
                f"Comparable: {r['Comparable']}  |  "
                f"QC review: {r['Review']}"
            )
        })

    rows.append({
        "kind": "heading",
        "text": (
            "EXACT AMINO-ACID SUBSTITUTIONS — "
            "allele | reference-relative change | "
            "position | genomes | protein copies | frequency"
        )
    })

    if not mutation_lines:
        rows.append({
            "kind": "allele",
            "text": (
                "No substitutions detected in comparable "
                "proteins relative to the study reference."
            )
        })

    for r in mutation_lines:
        rows.append({
            "kind": "mutation",
            "text": (
                f"{r['Allele']}  |  "
                f"{r['Change']}  |  "
                f"Position: {r['Position']}  |  "
                f"Genomes: {r['Genomes']}  |  "
                f"Copies: {r['Copies']}/{r['Denominator']}  |  "
                f"{r['Percent']:.2f}%"
            )
        })

    count_rows = len(rows)

    table_ax.set_xlim(0, 1)
    table_ax.set_ylim(count_rows + 1, -1)

    for i, row in enumerate(rows):

        if row["kind"] == "heading":
            table_ax.text(
                0.010, i,
                row["text"],
                fontsize=9,
                fontweight="bold",
                va="top"
            )

        else:
            if i % 2 == 0:
                table_ax.add_patch(
                    Rectangle(
                        (0, i - 0.15),
                        1, 0.92,
                        facecolor="#F1F3F6",
                        edgecolor="none",
                        zorder=-1
                    )
                )

            table_ax.text(
                0.018, i,
                row["text"],
                fontsize=8.0,
                va="top",
                color="#27313D"
            )

    fig.text(
        0.045,
        0.019,
        "All amino-acid positions are relative to the "
        f"study-derived {ref_lookup.get(family, 'family reference')} "
        "protein. Reference-relative differences are not "
        "necessarily novel or resistance-enhancing mutations. "
        "Multiple ARG copies remain individually recorded in Excel.",
        fontsize=7.6
    )

    jpg, pdf = save_figure(fig, family)

    figure_manifest.append({
        "Family": family,
        "Genomes": n,
        "Protein_Copies": len(family_proteins),
        "Alleles": len(allele_lines),
        "Exact_AA_Changes": len(mutation_lines),
        "JPEG": str(jpg),
        "PDF": str(pdf)
    })

    print(
        "Saved:",
        jpg.name,
        "|",
        round(jpg.stat().st_size / 1048576, 2),
        "MB",
        flush=True
    )


# ============================================================
# COMPLETE 2129-GENOME MASTER
# ============================================================

print("\n[4] Integrating all ARG families into one master")

integrated = master.copy()

for family in FAMILIES:

    subset = proteins[
        proteins["Family"] == family
    ]

    allele_map = (
        subset.groupby("Genome")["Gene_Allele"]
        .agg(
            lambda x: "; ".join(
                sorted(set(x.astype(str)))
            )
        )
        .to_dict()
    )

    copy_map = (
        subset.groupby("Genome")
        .size()
        .to_dict()
    )

    integrated[
        family + "_Detected"
    ] = integrated["_Genome"].isin(allele_map)

    integrated[
        family + "_Alleles"
    ] = integrated["_Genome"].map(allele_map)

    integrated[
        family + "_Protein_Copies"
    ] = (
        integrated["_Genome"]
        .map(copy_map)
        .fillna(0)
        .astype(int)
    )

if len(integrated) != 2129:
    raise RuntimeError(
        "Integrated master must retain 2129 genomes"
    )


# ============================================================
# EXCEL SOURCE WORKBOOK
# ============================================================

print("\n[5] Saving final integrated Excel workbook")

with pd.ExcelWriter(
    OUTPUT_EXCEL,
    engine="openpyxl"
) as writer:

    integrated.to_excel(
        writer,
        sheet_name="COMPLETE_2129_GENOME_MASTER",
        index=False
    )

    pd.DataFrame(
        figure_sources
    ).to_excel(
        writer,
        sheet_name="FIGURE_GENOME_METADATA",
        index=False
    )

    allele_summary.to_excel(
        writer,
        sheet_name="ALL_ALLELE_COUNTS",
        index=False
    )

    sub_count.to_excel(
        writer,
        sheet_name="ALL_EXACT_AA_CHANGES",
        index=False
    )

    proteins.to_excel(
        writer,
        sheet_name="ALL_1356_ARG_PROTEINS",
        index=False
    )

    events.to_excel(
        writer,
        sheet_name="ALL_ALIGNMENT_EVENTS",
        index=False
    )

    references.to_excel(
        writer,
        sheet_name="REFERENCE_MANIFEST",
        index=False
    )

    pd.DataFrame(
        figure_manifest
    ).to_excel(
        writer,
        sheet_name="FIGURE_SUMMARY",
        index=False
    )

    pd.DataFrame([
        {
            "Parameter": "Protein reference",
            "Explanation": (
                "Study-derived allele reference; "
                "see REFERENCE_MANIFEST."
            )
        },
        {
            "Parameter": "Exact AA changes",
            "Explanation": (
                "Reference-relative protein substitutions; "
                "positions are family-specific."
            )
        },
        {
            "Parameter": "Copy count",
            "Explanation": (
                "Extracted protein records, not "
                "necessarily unique genomes."
            )
        },
        {
            "Parameter": "Mutation frequency",
            "Explanation": (
                "Copies with substitution divided by "
                "full-length comparable copies within "
                "the same named allele."
            )
        },
        {
            "Parameter": "One Health",
            "Explanation": (
                "Classification from the original genome master."
            )
        },
        {
            "Parameter": "Isolation source",
            "Explanation": (
                "Eight most common descriptions are coloured; "
                "all original values remain in Excel."
            )
        },
        {
            "Parameter": "Phylogeny",
            "Explanation": (
                "Original Mash/FastME whole-genome topology."
            )
        },
        {
            "Parameter": "Interpretation",
            "Explanation": (
                "Protein diversity does not independently "
                "establish antibiotic resistance phenotypes."
            )
        }
    ]).to_excel(
        writer,
        sheet_name="METHODS_AND_CAVEATS",
        index=False
    )


# ============================================================
# FINAL REPORT
# ============================================================

print("\n" + "=" * 78)
print("FINAL 13-ARG FIGURE GENERATION COMPLETED")
print("=" * 78)

print("Original genome master rows:", len(integrated))
print("Total ARG protein records:", len(proteins))
print("Alignment events:", len(events))
print("ARG family figures:", len(figure_manifest))

print("\nFIGURE SUMMARY:")
print(
    pd.DataFrame(figure_manifest)[
        [
            "Family",
            "Genomes",
            "Protein_Copies",
            "Alleles",
            "Exact_AA_Changes"
        ]
    ].to_string(index=False)
)

print("\nOUTPUT FOLDER:")
print(OUT)

print("\nEXCEL MASTER:")
print(OUTPUT_EXCEL)

print("=" * 78)
