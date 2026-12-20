
#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
from itertools import product
import re

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.patches import (
    Arc, Circle, Wedge, Patch, PathPatch
)
from matplotlib.path import Path as MPath

from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests


# ============================================================
# CONFIGURATION
# ============================================================

MASTER = Path(
    r"D:\Citrobacter\CITROBACTER_COMPACT_SUPPLEMENTARY"
    r"\Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

ROOT = Path(
    r"D:\Citrobacter\CITROBACTER_ONE_HEALTH_MAIN_FIGURES"
    r"\FIGURE_04_CIRCULAR_NETWORKS"
)

DPI = 600

# Individual source networks need at least 10 genomes.
# All species remain in descriptive overall networks.
MIN_SOURCE_N = 10

AMR_N = 6
PLASMID_N = 6
PADLOC_N = 6
MAX_EDGES = 38

SOURCES = [
    "Human", "Animal", "Environment", "Food"
]

SOURCE_COLORS = {
    "Human": "#E69F00",
    "Animal": "#56B4E9",
    "Environment": "#009E73",
    "Food": "#8D959E"
}

TYPE_COLORS = {
    "AMR": "#E27E2A",
    "Plasmid": "#287DB7",
    "PADLOC": "#008E76"
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "pdf.fonttype": 42,
    "axes.grid": False,
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})


# ============================================================
# HELPERS
# ============================================================

def short(s):
    return str(s).replace("Citrobacter ", "C. ")


def safe(s):
    return re.sub(
        r"[^A-Za-z0-9]+", "_", str(s)
    ).strip("_")


# ============================================================
# LOAD DATA
# ============================================================

def read_data():

    main = pd.read_excel(
        MASTER,
        sheet_name="FINAL_INTEGRATED_MASTER",
        usecols=[
            "Assembly_Accession",
            "Species",
            "Final_One_Health_Source",
            "FINAL_INCLUDE"
        ]
    )

    included = (
        main["FINAL_INCLUDE"]
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "yes"])
    )

    main = main.loc[included].copy()

    main["Source"] = (
        main["Final_One_Health_Source"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    main["Species"] = (
        main["Species"]
        .fillna("Citrobacter sp.")
        .astype(str)
        .str.strip()
    )

    main = main[
        main["Source"].isin(SOURCES)
    ].copy()

    if main["Assembly_Accession"].duplicated().any():
        raise ValueError(
            "Duplicate Assembly_Accession detected."
        )

    good_ids = set(
        main["Assembly_Accession"]
    )

    # --------------------------------------------------------
    # AMRFinderPlus
    # --------------------------------------------------------

    amr = pd.read_excel(
        MASTER,
        sheet_name="AMRFINDER_ALL_DETECTIONS",
        usecols=[
            "Assembly_Accession",
            "Element symbol",
            "Type"
        ]
    )

    amr = amr[
        amr["Assembly_Accession"].isin(good_ids)
        &
        amr["Type"].astype(str).str.upper().eq("AMR")
    ].copy()

    amr["Feature"] = (
        amr["Element symbol"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    amr = (
        amr.loc[
            amr["Feature"].ne(""),
            ["Assembly_Accession", "Feature"]
        ]
        .drop_duplicates()
    )

    # --------------------------------------------------------
    # PlasmidFinder
    # --------------------------------------------------------

    plasmid = pd.read_excel(
        MASTER,
        sheet_name="PLASMID_ALL_DETECTIONS",
        usecols=[
            "Assembly_Accession",
            "Replicon_Name"
        ]
    )

    plasmid = plasmid[
        plasmid["Assembly_Accession"].isin(good_ids)
    ].copy()

    plasmid["Feature"] = (
        plasmid["Replicon_Name"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    plasmid = (
        plasmid.loc[
            plasmid["Feature"].ne(""),
            ["Assembly_Accession", "Feature"]
        ]
        .drop_duplicates()
    )

    # --------------------------------------------------------
    # PADLOC
    # --------------------------------------------------------

    padloc = pd.read_excel(
        MASTER,
        sheet_name="PADLOC_ALL_DETECTIONS",
        usecols=[
            "Assembly_Accession",
            "seqid",
            "system.number",
            "system"
        ]
    )

    padloc = padloc[
        padloc["Assembly_Accession"].isin(good_ids)
    ].copy()

    padloc["Feature"] = (
        padloc["system"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    padloc = padloc[
        padloc["Feature"].ne("")
        &
        ~padloc["Feature"].str.startswith(
            "PDC-", na=False
        )
    ].copy()

    # Deduplicate component-gene records into
    # predicted system instances first.
    padloc = padloc.drop_duplicates([
        "Assembly_Accession",
        "seqid",
        "system.number",
        "Feature"
    ])

    # Network node presence: once per genome/system.
    padloc = (
        padloc[
            ["Assembly_Accession", "Feature"]
        ]
        .drop_duplicates()
    )

    print("Included genomes:", len(main))
    print("Species:", main["Species"].nunique())
    print("AMR genome-feature records:", len(amr))
    print("Replicon genome-feature records:", len(plasmid))
    print("PADLOC genome-feature records:", len(padloc))

    tables = {
        "AMR": amr,
        "Plasmid": plasmid,
        "PADLOC": padloc
    }

    return main, tables


# ============================================================
# BUILD NETWORK FOR ONE SPECIES / SOURCE
# ============================================================

def create_network(
    main,
    tables,
    species,
    source=None
):

    subset = main[
        main["Species"].eq(species)
    ]

    if source is not None:
        subset = subset[
            subset["Source"].eq(source)
        ]

    n = len(subset)
    ids = set(subset["Assembly_Accession"])

    if n == 0:
        return None

    top = {}
    feature_sets = {}

    limits = {
        "AMR": AMR_N,
        "Plasmid": PLASMID_N,
        "PADLOC": PADLOC_N
    }

    # Select the most prevalent features
    # within the actual species/source subset.
    for kind, table in tables.items():

        part = table[
            table["Assembly_Accession"].isin(ids)
        ]

        features = (
            part["Feature"]
            .value_counts()
            .head(limits[kind])
            .index.tolist()
        )

        top[kind] = features

        grouped = (
            part.groupby("Feature")[
                "Assembly_Accession"
            ].agg(set)
        )

        for feature in features:
            feature_sets[(kind, feature)] = (
                grouped[feature]
            )

    src_map = (
        subset.set_index("Assembly_Accession")[
            "Source"
        ].to_dict()
    )

    # --------------------------------------------------------
    # PAIRWISE CO-OCCURRENCE
    # --------------------------------------------------------

    category_pairs = [
        ("AMR", "Plasmid"),
        ("AMR", "PADLOC"),
        ("Plasmid", "PADLOC")
    ]

    records = []

    for kind_a, kind_b in category_pairs:

        for a in top[kind_a]:

            A = feature_sets[(kind_a, a)]

            for b in top[kind_b]:

                B = feature_sets[(kind_b, b)]

                intersection = A & B
                both = len(intersection)

                if both == 0:
                    continue

                only_a = len(A - B)
                only_b = len(B - A)
                neither = n - len(A | B)

                # Statistical testing requires positive
                # and negative observations for both
                # features. Sparse links remain descriptive.

                if min(
                    len(A),
                    n-len(A),
                    len(B),
                    n-len(B)
                ) >= MIN_SOURCE_N:

                    odds, p = fisher_exact(
                        [
                            [both, only_a],
                            [only_b, neither]
                        ],
                        alternative="two-sided"
                    )

                else:
                    odds, p = np.nan, np.nan

                source_counts = Counter(
                    src_map[accession]
                    for accession in intersection
                )

                record = {
                    "Species": species,
                    "Subset": source or "All",
                    "N": n,
                    "A_Type": kind_a,
                    "A": a,
                    "B_Type": kind_b,
                    "B": b,
                    "Both": both,
                    "Only_A": only_a,
                    "Only_B": only_b,
                    "Neither": neither,
                    "Odds_Ratio": odds,
                    "P_raw": p
                }

                for s in SOURCES:
                    record["Co_" + s] = (
                        source_counts.get(s, 0)
                    )

                records.append(record)

    edges = pd.DataFrame(records)

    # --------------------------------------------------------
    # MULTIPLE-TESTING CORRECTION
    # --------------------------------------------------------

    if not edges.empty:

        edges["P_BH"] = np.nan

        valid = edges["P_raw"].notna()

        if valid.any():

            edges.loc[
                valid, "P_BH"
            ] = multipletests(
                edges.loc[valid, "P_raw"],
                method="fdr_bh"
            )[1]

        edges["Significant_Positive"] = (
            edges["P_BH"].lt(0.05)
            &
            edges["Odds_Ratio"].gt(1)
        )

        # Descriptive links:
        # rank by number of co-occurring genomes.
        minimum_edge = max(
            1,
            int(np.ceil(n * 0.015))
        )

        baseline = (
            edges[
                edges["Both"].ge(minimum_edge)
            ]
            .sort_values(
                "Both", ascending=False
            )
            .head(MAX_EDGES)
        )

        # Add statistically supported positive links
        # that may be missed by frequency ranking.
        significant = (
            edges[
                edges["Significant_Positive"]
            ]
            .sort_values(
                ["P_BH", "Both"],
                ascending=[True, False]
            )
            .head(12)
        )

        shown = (
            pd.concat(
                [baseline, significant],
                ignore_index=True
            )
            .drop_duplicates([
                "A_Type", "A",
                "B_Type", "B"
            ])
            .sort_values("Both", ascending=True)
        )

    else:
        shown = edges

    # --------------------------------------------------------
    # THREE-WAY COOCCURRENCE
    # --------------------------------------------------------

    triplets = []

    if all(
        top[kind]
        for kind in [
            "AMR", "Plasmid", "PADLOC"
        ]
    ):

        for amr, plasmid, defense in product(
            top["AMR"],
            top["Plasmid"],
            top["PADLOC"]
        ):

            intersection = (
                feature_sets[("AMR", amr)]
                &
                feature_sets[("Plasmid", plasmid)]
                &
                feature_sets[("PADLOC", defense)]
            )

            if not intersection:
                continue

            counts = Counter(
                src_map[accession]
                for accession in intersection
            )

            record = {
                "Species": species,
                "Subset": source or "All",
                "AMR": amr,
                "Replicon": plasmid,
                "PADLOC": defense,
                "Genomes": len(intersection)
            }

            for s in SOURCES:
                record["Co_" + s] = (
                    counts.get(s, 0)
                )

            triplets.append(record)

    triple_table = pd.DataFrame(triplets)

    if not triple_table.empty:

        triple_table = (
            triple_table.sort_values(
                ["Genomes", "AMR"],
                ascending=[False, True]
            )
        )

    return (
        subset,
        top,
        feature_sets,
        edges,
        shown,
        triple_table
    )


# ============================================================
# DRAW ONE CIRCULAR NETWORK
# ============================================================

def draw_network(
    main,
    tables,
    species,
    source=None,
    panel=""
):

    result = create_network(
        main,
        tables,
        species,
        source
    )

    if result is None:
        return None

    (
        subset,
        top,
        feature_sets,
        edges,
        shown,
        triples
    ) = result

    n = len(subset)

    # Three circular sectors.
    sectors = {
        "AMR": (28, 152),
        "PADLOC": (156, 272),
        "Plasmid": (276, 388)
    }

    positions = {}

    fig = plt.figure(
        figsize=(13.5, 13.5),
        facecolor="white"
    )

    ax = fig.add_axes([
        0.095, 0.24, 0.81, 0.66
    ])

    ax.set_aspect("equal")

    ax.set_xlim(-1.61, 1.61)
    ax.set_ylim(-1.47, 1.55)

    ax.axis("off")

    # --------------------------------------------------------
    # POSITION NODES ON CIRCLE
    # --------------------------------------------------------

    for kind in [
        "AMR", "PADLOC", "Plasmid"
    ]:

        names = top[kind]

        start, end = sectors[kind]

        degrees = (
            np.linspace(
                start+6,
                end-6,
                len(names)
            )
            if names
            else np.array([])
        )

        for feature, theta in zip(
            names, degrees
        ):

            angle = np.deg2rad(theta)

            positions[(kind, feature)] = (
                np.cos(angle),
                np.sin(angle),
                theta
            )

    # --------------------------------------------------------
    # CURVED INTERNAL CONNECTIONS
    # --------------------------------------------------------

    if not shown.empty:

        max_count = float(
            shown["Both"].max()
        )

        for row in shown.itertuples():

            x1, y1, _ = positions[
                (row.A_Type, row.A)
            ]

            x2, y2, _ = positions[
                (row.B_Type, row.B)
            ]

            counts = {
                s: getattr(row, "Co_" + s)
                for s in SOURCES
            }

            dominant_source = max(
                SOURCES,
                key=lambda s: counts[s]
            )

            color = SOURCE_COLORS[
                dominant_source
            ]

            strength = np.sqrt(
                row.Both / max_count
            )

            # Quadratic Bezier ribbon.
            vertices = [
                (x1*0.96, y1*0.96),
                (0, 0),
                (x2*0.96, y2*0.96)
            ]

            path = MPath(
                vertices,
                [
                    MPath.MOVETO,
                    MPath.CURVE3,
                    MPath.CURVE3
                ]
            )

            ax.add_patch(
                PathPatch(
                    path,
                    facecolor="none",
                    edgecolor=color,
                    linewidth=0.55+5.6*strength,
                    alpha=0.11+0.32*strength,
                    capstyle="round",
                    zorder=2
                )
            )

    # --------------------------------------------------------
    # OUTER SECTORS, NODES AND SOURCE COMPOSITION
    # --------------------------------------------------------

    for kind in [
        "AMR", "PADLOC", "Plasmid"
    ]:

        start, end = sectors[kind]

        ax.add_patch(
            Arc(
                (0, 0),
                2.04,
                2.04,
                theta1=start,
                theta2=end,
                linewidth=11,
                color=TYPE_COLORS[kind],
                alpha=0.92,
                zorder=3
            )
        )

        for feature in top[kind]:

            x, y, theta = positions[
                (kind, feature)
            ]

            angle = np.deg2rad(theta)

            # Category-coloured node
            ax.add_patch(
                Circle(
                    (x, y),
                    radius=0.038,
                    facecolor=TYPE_COLORS[kind],
                    edgecolor="white",
                    linewidth=1.2,
                    zorder=4
                )
            )

            # Tiny exterior source-composition arc
            accessions = feature_sets[
                (kind, feature)
            ]

            counts = Counter(
                subset.loc[
                    subset["Assembly_Accession"]
                    .isin(accessions),
                    "Source"
                ]
            )

            total = sum(counts.values())
            current = theta-4.5

            for s in SOURCES:

                if counts[s] == 0:
                    continue

                width = (
                    9 * counts[s] / total
                )

                ax.add_patch(
                    Wedge(
                        (0, 0),
                        1.135,
                        current,
                        current+width,
                        width=0.037,
                        facecolor=SOURCE_COLORS[s],
                        edgecolor="white",
                        linewidth=0.18,
                        zorder=5
                    )
                )

                current += width

            # Radially arranged node labels.
            radius = 1.27

            text_x = radius*np.cos(angle)
            text_y = radius*np.sin(angle)

            rotation = theta-90

            while rotation > 90:
                rotation -= 180

            while rotation < -90:
                rotation += 180

            font_size = (
                9.8 if len(feature) <= 11
                else 8.7
            )

            ax.text(
                text_x,
                text_y,
                feature,
                rotation=rotation,
                rotation_mode="anchor",
                ha="center",
                va="center",
                fontsize=font_size,
                color="#192A33",
                zorder=6
            )

    # --------------------------------------------------------
    # TITLES
    # --------------------------------------------------------

    prefix = (
        panel + "  "
        if panel
        else ""
    )

    fig.text(
        0.07,
        0.965,
        prefix + short(species) + f"  (n={n})",
        fontweight="bold",
        fontsize=23,
        va="top"
    )

    subtitle = (
        "All One Health sources"
        if source is None
        else source + "-associated genomes"
    )

    fig.text(
        0.07,
        0.927,
        subtitle + "  |  AMR–Plasmid–PADLOC",
        fontsize=12,
        color="#445965"
    )

    fig.text(
        0.19,
        0.879,
        "AMR genes",
        color=TYPE_COLORS["AMR"],
        fontsize=12,
        fontweight="bold"
    )

    fig.text(
        0.08,
        0.31,
        "PADLOC",
        color=TYPE_COLORS["PADLOC"],
        fontsize=12,
        fontweight="bold"
    )

    fig.text(
        0.75,
        0.31,
        "Plasmid replicons",
        color=TYPE_COLORS["Plasmid"],
        fontsize=12,
        fontweight="bold"
    )

    # --------------------------------------------------------
    # TOP THREE TRIPARTITE MODULES
    # --------------------------------------------------------

    fig.text(
        0.075,
        0.212,
        "Most frequent three-way co-occurrences",
        fontsize=13,
        fontweight="bold",
        color="#243944"
    )

    if triples.empty:

        fig.text(
            0.075,
            0.179,
            "None detected among selected nodes",
            fontsize=11
        )

    else:

        for i, row in enumerate(
            triples.head(3).itertuples()
        ):

            caption = (
                f"{i+1}.  "
                f"{row.AMR}  /  "
                f"{row.Replicon}  /  "
                f"{row.PADLOC}  "
                f"(n={row.Genomes})"
            )

            fig.text(
                0.075,
                0.183-i*0.029,
                caption,
                fontsize=10.8,
                color="#20343E"
            )

    # --------------------------------------------------------
    # LEGEND
    # --------------------------------------------------------

    legend = [
        Patch(
            color=TYPE_COLORS["AMR"],
            label="AMR"
        ),
        Patch(
            color=TYPE_COLORS["Plasmid"],
            label="Plasmid"
        ),
        Patch(
            color=TYPE_COLORS["PADLOC"],
            label="PADLOC"
        )
    ]

    legend.extend(
        Patch(
            color=SOURCE_COLORS[s],
            label=s
        )
        for s in SOURCES
    )

    fig.legend(
        handles=legend,
        loc="lower center",
        ncol=7,
        bbox_to_anchor=(0.51, 0.053),
        frameon=False,
        fontsize=9.6,
        handlelength=1.1,
        columnspacing=1.2
    )

    fig.text(
        0.5,
        0.021,
        "Ribbon thickness = co-occurring genomes  |  "
        "Genome-level association, not physical linkage",
        ha="center",
        fontsize=9.5,
        color="#526571"
    )

    return fig, edges, triples


# ============================================================
# GENERATE EVERY SPECIES AND ELIGIBLE SOURCE NETWORK
# ============================================================

def main():

    ROOT.mkdir(
        parents=True,
        exist_ok=True
    )

    if not MASTER.exists():

        raise FileNotFoundError(
            f"Master workbook missing: {MASTER}"
        )

    print("="*75)
    print("CITROBACTER — CIRCULAR AMR–PLASMID–PADLOC NETWORKS")
    print("="*75)

    main_df, tables = read_data()

    species_order = (
        main_df["Species"]
        .value_counts()
        .index.tolist()
    )

    all_edge_tables = []
    all_triplet_tables = []

    for i, sp in enumerate(species_order):

        # Overall network for EVERY species.
        to_generate = [
            (
                None,
                "01_ALL_SPECIES",
                chr(65+i) if i < 3 else ""
            )
        ]

        # Additional source-specific networks
        # only where subgroup n >= 10.
        for source in [
            "Human",
            "Animal",
            "Environment"
        ]:

            n_source = int(
                (
                    main_df["Species"].eq(sp)
                    &
                    main_df["Source"].eq(source)
                ).sum()
            )

            if n_source >= MIN_SOURCE_N:

                to_generate.append(
                    (
                        source,
                        "02_ONE_HEALTH_STRATIFIED",
                        ""
                    )
                )

        for source, subfolder, panel in to_generate:

            output = draw_network(
                main_df,
                tables,
                sp,
                source=source,
                panel=panel
            )

            if output is None:
                continue

            fig, edges, triples = output

            destination = ROOT / subfolder
            destination.mkdir(
                parents=True,
                exist_ok=True
            )

            name = (
                "FIG4_"
                + safe(sp)
                + (
                    "_" + source
                    if source
                    else "_ALL"
                )
            )

            fig.savefig(
                destination / (
                    name + "_600DPI.jpg"
                ),
                dpi=DPI,
                facecolor="white",
                pil_kwargs={
                    "quality": 91,
                    "subsampling": 0
                }
            )

            fig.savefig(
                destination / (
                    name + ".pdf"
                ),
                facecolor="white"
            )

            plt.close(fig)

            if not edges.empty:
                all_edge_tables.append(edges)

            if not triples.empty:
                all_triplet_tables.append(triples)

            print(
                "SAVED:",
                sp,
                source or "All",
                "| candidate edges:",
                len(edges),
                "| triplets:",
                len(triples),
                flush=True
            )

    # --------------------------------------------------------
    # SUPPORTING STATISTICS
    # --------------------------------------------------------

    audit = ROOT / "03_NETWORK_STATISTICS"
    audit.mkdir(
        parents=True,
        exist_ok=True
    )

    if all_edge_tables:

        pd.concat(
            all_edge_tables,
            ignore_index=True
        ).to_csv(
            audit /
            "ALL_PAIRWISE_NETWORK_ASSOCIATIONS.csv",
            index=False
        )

    if all_triplet_tables:

        pd.concat(
            all_triplet_tables,
            ignore_index=True
        ).to_csv(
            audit /
            "ALL_THREE_WAY_COOCCURRENCE_MODULES.csv",
            index=False
        )

    print("="*75)
    print("ALL CIRCULAR NETWORK FIGURES COMPLETED")
    print("OUTPUT:", ROOT)
    print("="*75)


if __name__ == "__main__":
    main()
