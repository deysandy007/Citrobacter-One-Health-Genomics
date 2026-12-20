
#!/usr/bin/env python3

from pathlib import Path
from itertools import combinations
import re
import warnings

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.colors import (
    LinearSegmentedColormap,
    TwoSlopeNorm
)
from matplotlib.patches import (
    Wedge, Circle, Ellipse, Patch
)
from matplotlib.transforms import blended_transform_factory

from scipy.stats import mannwhitneyu, fisher_exact
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm


# ============================================================
# CONFIGURATION
# ============================================================

MASTER = Path(
    r"D:\Citrobacter\CITROBACTER_COMPACT_SUPPLEMENTARY"
    r"\Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

ROOT = Path(
    r"D:\Citrobacter\CITROBACTER_ONE_HEALTH_MAIN_FIGURES"
    r"\FIGURE_03_FINAL_REVISED"
)

DPI = 600
MIN_N = 10
TOP_SYSTEMS = 16
BUBBLE_SYSTEMS = 10

SOURCES = [
    "Human", "Animal", "Environment", "Food"
]

TEST_SOURCES = SOURCES[:3]

COLORS = {
    "Human": "#E69F00",
    "Animal": "#56B4E9",
    "Environment": "#009E73",
    "Food": "#899199"
}

AMR_FAMILIES = {
    "NDM": r"^blaNDM(?:-|$)",
    "KPC": r"^blaKPC(?:-|$)",
    "OXA-48-like":
        r"^blaOXA-(?:48|181|232|244|162|204|370|436|484)(?:$|[^0-9])",
    "CTX-M": r"^blaCTX-M(?:-|$)",
    "qnrB": r"^qnrB(?:-|\d|$)"
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12,
    "axes.titlesize": 17,
    "axes.labelsize": 12,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "pdf.fonttype": 42,
    "savefig.facecolor": "white"
})


# ============================================================
# UTILITIES
# ============================================================

def outdir(name):
    path = ROOT / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def export(fig, group, stem):
    folder = outdir(group)

    jpg = folder / f"{stem}_600DPI.jpg"
    pdf = folder / f"{stem}.pdf"

    fig.savefig(
        jpg,
        dpi=DPI,
        facecolor="white",
        pil_kwargs={
            "quality": 91,
            "subsampling": 0
        }
    )

    fig.savefig(
        pdf,
        facecolor="white"
    )

    plt.close(fig)

    print("SAVED:", jpg, flush=True)


def short_species(value):
    return str(value).replace(
        "Citrobacter ", "C. "
    )


def format_p(value):
    if not np.isfinite(value):
        return "NA"
    if value < 0.0001:
        return f"{value:.2e}"
    return f"{value:.4f}"


def significance(q):
    if q < 0.0001:
        return "****"
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return "ns"


def apply_bh(df):
    df = df.copy()
    df["q_BH"] = np.nan

    if not df.empty:
        valid = df["P_raw"].notna()
        if valid.any():
            df.loc[valid, "q_BH"] = multipletests(
                df.loc[valid, "P_raw"],
                method="fdr_bh"
            )[1]

    return df


# ============================================================
# READ DATA
# ============================================================

def load_data():

    main = pd.read_excel(
        MASTER,
        sheet_name="FINAL_INTEGRATED_MASTER",
        usecols=[
            "Assembly_Accession",
            "Species",
            "Final_One_Health_Source",
            "FINAL_INCLUDE",
            "AMR_Unique_Gene_Count",
            "Genome_Length",
            "PADLOC_Defense_System_Count",
            "BioProject",
            "Final_Country"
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

    main = main.rename(columns={
        "Final_One_Health_Source": "Source",
        "AMR_Unique_Gene_Count": "AMR",
        "Genome_Length": "Genome_bp"
    })

    main["Species"] = (
        main["Species"]
        .fillna("Citrobacter sp.")
        .astype(str)
    )

    main["Source"] = (
        main["Source"]
        .astype(str)
        .str.strip()
    )

    if not main["Assembly_Accession"].is_unique:
        raise RuntimeError(
            "Duplicate assembly accessions."
        )

    if not main["Source"].isin(SOURCES).all():
        raise RuntimeError(
            "Unexpected source classification."
        )

    for column in ["AMR", "Genome_bp"]:
        main[column] = pd.to_numeric(
            main[column],
            errors="coerce"
        )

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
        padloc["Assembly_Accession"].isin(
            main["Assembly_Accession"]
        )
    ].copy()

    padloc["system"] = (
        padloc["system"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    # Deduplicate component genes to system instances.
    loci = (
        padloc[padloc["system"].ne("")]
        .drop_duplicates([
            "Assembly_Accession",
            "seqid",
            "system.number",
            "system"
        ])
        .copy()
    )

    counts_all = (
        loci.groupby("Assembly_Accession")
        .size()
    )

    calculated = (
        main["Assembly_Accession"]
        .map(counts_all)
        .fillna(0)
        .to_numpy()
    )

    recorded = pd.to_numeric(
        main["PADLOC_Defense_System_Count"],
        errors="raise"
    ).to_numpy()

    if not np.array_equal(calculated, recorded):
        raise RuntimeError(
            "PADLOC instance counts disagree with master."
        )

    # PDC predictions remain in audit data.
    non_pdc = loci[
        ~loci["system"].str.startswith(
            "PDC-", na=False
        )
    ].copy()

    defense_counts = (
        non_pdc.groupby("Assembly_Accession")
        .size()
    )

    main["Defense"] = (
        main["Assembly_Accession"]
        .map(defense_counts)
        .fillna(0)
        .astype(int)
    )

    main["PDC_Count"] = (
        main["PADLOC_Defense_System_Count"]
        - main["Defense"]
    )

    presence = non_pdc[
        ["Assembly_Accession", "system"]
    ].drop_duplicates()

    systems = (
        presence["system"]
        .value_counts()
        .head(TOP_SYSTEMS)
        .index.tolist()
    )

    for system in systems:

        accessions = set(
            presence.loc[
                presence["system"].eq(system),
                "Assembly_Accession"
            ]
        )

        main["SYS_" + system] = (
            main["Assembly_Accession"]
            .isin(accessions)
            .astype(int)
        )

    amr = pd.read_excel(
        MASTER,
        sheet_name="AMRFINDER_ALL_DETECTIONS",
        usecols=[
            "Assembly_Accession",
            "Type",
            "Element symbol"
        ]
    )

    amr = amr[
        amr["Type"]
        .astype(str)
        .str.upper()
        .eq("AMR")
        &
        amr["Assembly_Accession"].isin(
            main["Assembly_Accession"]
        )
    ].copy()

    symbols = (
        amr["Element symbol"]
        .fillna("")
        .astype(str)
    )

    for family, pattern in AMR_FAMILIES.items():

        positives = set(
            amr.loc[
                symbols.str.contains(
                    pattern,
                    regex=True,
                    case=False
                ),
                "Assembly_Accession"
            ]
        )

        main[family] = (
            main["Assembly_Accession"]
            .isin(positives)
            .astype(int)
        )

    main.to_csv(
        outdir("00_AUDIT")
        / "GENOME_LEVEL_MASTER_DERIVED.csv",
        index=False
    )

    return main, systems


# ============================================================
# FIGURE 3A
# ANNOTATED SPECIES PREVALENCE HEATMAP
# ============================================================

def figure_3a(main, systems):

    group = "FIGURE_3A_PREVALENCE_HEATMAP"

    species = (
        main["Species"]
        .value_counts()
        .index.tolist()
    )

    n_species = len(species)
    n_systems = len(systems)

    matrix = np.zeros((n_species, n_systems))
    positive_counts = np.zeros(
        (n_species, n_systems),
        dtype=int
    )

    sizes = (
        main["Species"]
        .value_counts()
        .reindex(species)
    )

    for i, sp in enumerate(species):

        subset = main[
            main["Species"].eq(sp)
        ]

        for j, system in enumerate(systems):

            k = int(
                subset["SYS_" + system].sum()
            )

            positive_counts[i, j] = k
            matrix[i, j] = 100*k/len(subset)

    pd.DataFrame(
        matrix,
        index=species,
        columns=systems
    ).to_csv(
        outdir(group)
        / "FIG3A_PREVALENCE_PERCENTAGES.csv"
    )

    pd.DataFrame(
        positive_counts,
        index=species,
        columns=systems
    ).to_csv(
        outdir(group)
        / "FIG3A_POSITIVE_GENOME_COUNTS.csv"
    )

    fig = plt.figure(figsize=(25, 16))

    ax = fig.add_axes([
        0.19, 0.24, 0.63, 0.64
    ])

    counts_ax = fig.add_axes([
        0.845, 0.24, 0.10, 0.64
    ])

    cmap = LinearSegmentedColormap.from_list(
        "antiphage",
        [
            "#F4F8F8",
            "#CCE8E3",
            "#7DC9BF",
            "#219992",
            "#0B557A",
            "#12304D"
        ]
    )

    image = ax.imshow(
        matrix,
        aspect="auto",
        cmap=cmap,
        vmin=0,
        vmax=100,
        interpolation="nearest"
    )

    # Exact percentages in every heatmap cell.
    for i in range(n_species):

        for j in range(n_systems):

            p = matrix[i, j]

            text_color = (
                "white" if p >= 57
                else "#172F3E"
            )

            ax.text(
                j,
                i,
                f"{p:.0f}%",
                ha="center",
                va="center",
                fontsize=9.5,
                fontweight="bold",
                color=text_color
            )

    ax.set_yticks(
        range(n_species)
    )

    ax.set_yticklabels(
        [short_species(s) for s in species],
        fontsize=12
    )

    ax.set_xticks(
        range(n_systems)
    )

    ax.set_xticklabels(
        systems,
        fontsize=11,
        rotation=48,
        ha="right"
    )

    ax.tick_params(
        axis="both",
        length=0,
        pad=9
    )

    ax.set_ylabel(
        "Citrobacter species",
        fontsize=14
    )

    # Independent axis: species labels remain visible.
    counts_ax.barh(
        np.arange(n_species),
        sizes.values,
        height=0.64,
        color="#4E7184"
    )

    counts_ax.set_ylim(
        n_species-0.5,
        -0.5
    )

    counts_ax.set_xlim(
        0,
        sizes.max()*1.30
    )

    counts_ax.set_yticks([])

    counts_ax.set_xlabel(
        "Genomes (n)",
        fontsize=11
    )

    for i, n in enumerate(sizes.values):

        counts_ax.text(
            n+sizes.max()*0.025,
            i,
            str(n),
            ha="left",
            va="center",
            fontsize=10
        )

    for spine in counts_ax.spines.values():
        spine.set_visible(False)

    cax = fig.add_axes([
        0.965, 0.35, 0.012, 0.39
    ])

    fig.colorbar(
        image,
        cax=cax,
        label="Prevalence (%)"
    )

    fig.text(
        0.06, 0.95,
        "A",
        fontsize=26,
        fontweight="bold"
    )

    fig.text(
        0.10, 0.95,
        "Species-specific predicted antiphage "
        "defense-system prevalence",
        fontsize=21,
        fontweight="bold"
    )

    fig.text(
        0.50, 0.065,
        "Cell values indicate the percentage of genomes "
        "with at least one corresponding system.",
        ha="center",
        fontsize=12
    )

    export(
        fig,
        group,
        "FIG3A_ALL_SPECIES_ANNOTATED_PREVALENCE"
    )


# ============================================================
# FIGURE 3B
# UNCHANGED INTEGRATED ONE HEALTH PIE-BUBBLE
# ============================================================

def figure_3b(main, systems):

    group = "FIGURE_3B_ONE_HEALTH_BUBBLE"

    species = (
        main["Species"]
        .value_counts()
        .index.tolist()
    )

    selected = systems[:BUBBLE_SYSTEMS]
    records = []

    for sp in species:

        subset = main[
            main["Species"].eq(sp)
        ]

        for system in selected:

            positives = subset[
                subset["SYS_" + system].eq(1)
            ]

            k = len(positives)

            row = {
                "Species": sp,
                "System": system,
                "N": len(subset),
                "Positive": k,
                "Percent": 100*k/len(subset)
            }

            for source in SOURCES:
                row[source] = int(
                    positives["Source"].eq(source).sum()
                )

            records.append(row)

    table = pd.DataFrame(records)

    table.to_csv(
        outdir(group)
        / "FIG3B_BUBBLE_DATA.csv",
        index=False
    )

    fig, ax = plt.subplots(figsize=(18, 19))

    fig.subplots_adjust(
        left=0.24,
        right=0.96,
        top=0.90,
        bottom=0.15
    )

    dx, dy = 1.40, 1.12

    for i, sp in enumerate(species):

        for j, system in enumerate(selected):

            row = table[
                table["Species"].eq(sp)
                &
                table["System"].eq(system)
            ].iloc[0]

            cx = j*dx
            cy = i*dy

            k = int(row["Positive"])
            percent = float(row["Percent"])

            if k == 0:
                ax.plot(
                    cx, cy,
                    marker=".",
                    color="#C4D0D7",
                    markersize=5
                )
                continue

            radius = max(
                0.055,
                0.39*np.sqrt(percent/100)
            )

            start = 90

            for source in SOURCES:

                count = int(row[source])

                if count == 0:
                    continue

                sweep = 360*count/k

                ax.add_patch(
                    Wedge(
                        (cx, cy),
                        radius,
                        start,
                        start+sweep,
                        facecolor=COLORS[source],
                        edgecolor="white",
                        linewidth=0.45
                    )
                )

                start += sweep

            ax.add_patch(
                Circle(
                    (cx, cy),
                    radius,
                    fill=False,
                    edgecolor="#334954",
                    linewidth=0.6
                )
            )

    ax.set_aspect("equal")

    ax.set_xlim(
        -0.65,
        (len(selected)-1)*dx+0.65
    )

    ax.set_ylim(
        (len(species)-1)*dy+0.7,
        -0.7
    )

    ax.set_yticks(
        np.arange(len(species))*dy
    )

    ax.set_yticklabels(
        [
            f"{short_species(sp)} "
            f"(n={(main.Species==sp).sum()})"
            for sp in species
        ],
        fontsize=11
    )

    ax.set_xticks(
        np.arange(len(selected))*dx
    )

    ax.set_xticklabels(
        selected,
        fontsize=11,
        rotation=35,
        ha="left"
    )

    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=10)

    for spine in ax.spines.values():
        spine.set_visible(False)

    fig.text(
        0.055, 0.97,
        "B",
        fontsize=26,
        fontweight="bold"
    )

    fig.text(
        0.095, 0.97,
        "Defense-system prevalence and One Health origin",
        fontsize=21,
        fontweight="bold"
    )

    fig.legend(
        handles=[
            Patch(
                facecolor=COLORS[source],
                label=source
            )
            for source in SOURCES
        ],
        loc="lower center",
        ncol=4,
        frameon=False,
        bbox_to_anchor=(0.58, 0.075),
        fontsize=13
    )

    export(
        fig,
        group,
        "FIG3B_INTEGRATED_ONE_HEALTH_PIE_BUBBLE"
    )


# ============================================================
# FIGURE 3C
# UNCHANGED DEFENSE BURDEN ANALYSIS
# ============================================================

def figure_3c(main):

    group = "FIGURE_3C_DEFENSE_BURDEN"

    species = (
        main["Species"]
        .value_counts()
        .index.tolist()
    )

    records = []

    for sp, subset in main.groupby("Species"):

        groups = {
            source: subset.loc[
                subset["Source"].eq(source),
                "Defense"
            ].to_numpy(float)
            for source in TEST_SOURCES
            if subset["Source"].eq(source).sum() >= MIN_N
        }

        for a, b in combinations(groups, 2):

            x = groups[a]
            y = groups[b]

            U, p = mannwhitneyu(
                x,
                y,
                alternative="two-sided",
                method="asymptotic"
            )

            records.append({
                "Species": sp,
                "Source_A": a,
                "Source_B": b,
                "N_A": len(x),
                "N_B": len(y),
                "P_raw": p,
                "Rank_Biserial": (
                    2*U/(len(x)*len(y))-1
                )
            })

    stats = apply_bh(
        pd.DataFrame(records)
    )

    stats.to_csv(
        outdir(group)
        / "FIG3C_BH_STATISTICS.csv",
        index=False
    )

    summary = (
        main.groupby(["Species", "Source"])["Defense"]
        .agg(
            N="size",
            Mean="mean",
            Median="median",
            Q1=lambda x: x.quantile(0.25),
            Q3=lambda x: x.quantile(0.75)
        )
        .reset_index()
    )

    summary.to_csv(
        outdir(group)
        / "FIG3C_MEDIAN_IQR.csv",
        index=False
    )

    fig, ax = plt.subplots(figsize=(16, 14))

    fig.subplots_adjust(
        left=0.28,
        right=0.96,
        top=0.88,
        bottom=0.15
    )

    offsets = {
        "Human": -0.30,
        "Animal": -0.10,
        "Environment": 0.10,
        "Food": 0.30
    }

    for i, sp in enumerate(species):

        for source in SOURCES:

            values = main.loc[
                main["Species"].eq(sp)
                &
                main["Source"].eq(source),
                "Defense"
            ].to_numpy(float)

            if len(values) == 0:
                continue

            q1, median, q3 = np.percentile(
                values,
                [25, 50, 75]
            )

            y = i+offsets[source]

            ax.plot(
                [q1, q3],
                [y, y],
                color=COLORS[source],
                linewidth=3.0
            )

            ax.scatter(
                median,
                y,
                s=55 if len(values)>=MIN_N else 35,
                facecolor=(
                    COLORS[source]
                    if len(values)>=MIN_N
                    else "white"
                ),
                edgecolor=COLORS[source],
                linewidth=1.2,
                zorder=3
            )

    ax.set_yticks(
        range(len(species))
    )

    ax.set_yticklabels(
        [
            f"{short_species(sp)} "
            f"(n={(main.Species==sp).sum()})"
            for sp in species
        ],
        fontsize=11
    )

    ax.set_ylim(len(species)-0.6, -0.6)
    ax.set_xlim(left=0)

    ax.set_xlabel(
        "Non-PDC defense-system instances per genome",
        fontsize=13
    )

    ax.tick_params(axis="y", length=0)

    ax.set_title(
        "C  Defense-system burden across One Health sources",
        loc="left",
        fontsize=20,
        fontweight="bold",
        pad=20
    )

    fig.legend(
        handles=[
            Patch(facecolor=COLORS[s], label=s)
            for s in SOURCES
        ],
        ncol=4,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.60, 0.085)
    )

    export(
        fig,
        group,
        "FIG3C_ALL_SPECIES_MEDIAN_IQR"
    )


# ============================================================
# FIGURE 3D
# COOCCURRENCE STATISTICS
# ============================================================

def calculate_cooccurrence(main, systems):

    records = []

    for sp, subset in main.groupby("Species"):

        n = len(subset)

        if n < MIN_N:
            continue

        for system in systems[:10]:

            x = subset[
                "SYS_" + system
            ].to_numpy(int)

            n_positive = int(x.sum())

            if min(n_positive, n-n_positive) < MIN_N:
                continue

            for family in AMR_FAMILIES:

                y = subset[
                    family
                ].to_numpy(int)

                m_positive = int(y.sum())

                if min(m_positive, n-m_positive) < MIN_N:
                    continue

                a = int(((x==1)&(y==1)).sum())
                b = int(((x==1)&(y==0)).sum())
                c = int(((x==0)&(y==1)).sum())
                d = int(((x==0)&(y==0)).sum())

                odds, p = fisher_exact(
                    [[a,b],[c,d]],
                    alternative="two-sided"
                )

                # Haldane–Anscombe correction gives
                # finite values for visual effect estimates.
                log_or = np.log2(
                    ((a+0.5)*(d+0.5))
                    /
                    ((b+0.5)*(c+0.5))
                )

                records.append({
                    "Species": sp,
                    "System": system,
                    "AMR_Family": family,
                    "N": n,
                    "Both": a,
                    "Defense_Only": b,
                    "AMR_Only": c,
                    "Neither": d,
                    "Odds_Ratio": odds,
                    "Log2_OR_Corrected": log_or,
                    "P_raw": p
                })

    if not records:
        return pd.DataFrame()

    return apply_bh(
        pd.DataFrame(records)
    )


# ============================================================
# FIGURE 3D
# STRUCTURED ELLIPTICAL COOCCURRENCE MATRIX
# ============================================================

def figure_3d(main, systems):

    group = "FIGURE_3D_ELLIPTICAL_COOCCURRENCE"

    data = calculate_cooccurrence(
        main,
        systems
    )

    data.to_csv(
        outdir(group)
        / "FIG3D_ALL_COOCCURRENCE_STATISTICS.csv",
        index=False
    )

    if data.empty:
        print("No eligible co-occurrence pairs.")
        return

    species_order = (
        main["Species"]
        .value_counts()
        .index.tolist()
    )

    represented = set(data["Species"])

    selected_species = [
        s for s in species_order
        if s in represented
    ][:6]

    families = list(AMR_FAMILIES)
    selected_systems = systems[:10]

    fig = plt.figure(
        figsize=(18, 4.1*len(selected_species)+2)
    )

    axes = fig.subplots(
        len(selected_species),
        1
    )

    axes = np.atleast_1d(axes)

    fig.subplots_adjust(
        left=0.25,
        right=0.87,
        top=0.92,
        bottom=0.09,
        hspace=0.58
    )

    cmap = plt.get_cmap("RdBu_r")

    norm = TwoSlopeNorm(
        vmin=-3,
        vcenter=0,
        vmax=3
    )

    for ax, sp in zip(
        axes,
        selected_species
    ):

        subset = data[
            data["Species"].eq(sp)
        ].set_index([
            "System",
            "AMR_Family"
        ])

        for yi, system in enumerate(
            selected_systems
        ):

            for xi, family in enumerate(
                families
            ):

                key = (system, family)

                if key not in subset.index:
                    continue

                row = subset.loc[key]

                effect = np.clip(
                    float(row["Log2_OR_Corrected"]),
                    -3, 3
                )

                width = (
                    0.27
                    + 0.43*abs(effect)/3
                )

                # Horizontal ellipses for easier
                # left-to-right comparison.
                ellipse = Ellipse(
                    (xi, yi),
                    width=width,
                    height=0.43,
                    facecolor=cmap(norm(effect)),
                    edgecolor="#304552",
                    linewidth=0.65,
                    alpha=0.97
                )

                ax.add_patch(ellipse)

                if row["q_BH"] < 0.05:

                    ax.text(
                        xi,
                        yi,
                        "*",
                        ha="center",
                        va="center",
                        fontsize=12,
                        fontweight="bold",
                        color=(
                            "white"
                            if abs(effect) > 1.5
                            else "#172A34"
                        )
                    )

        ax.set_xlim(
            -0.55,
            len(families)-0.45
        )

        ax.set_ylim(
            len(selected_systems)-0.55,
            -0.55
        )

        ax.set_yticks(
            range(len(selected_systems))
        )

        ax.set_yticklabels(
            selected_systems,
            fontsize=11
        )

        ax.set_xticks(
            range(len(families))
        )

        ax.set_xticklabels(
            families,
            fontsize=12,
            fontweight="bold"
        )

        ax.xaxis.tick_top()

        ax.tick_params(
            axis="both",
            length=0,
            pad=9
        )

        # Very light divisions clarify cells
        # without heavy framing.
        for boundary in np.arange(
            -0.5,
            len(families),
            1
        ):
            ax.axvline(
                boundary,
                color="#E5EDF1",
                linewidth=0.65,
                zorder=0
            )

        ax.set_title(
            f"{short_species(sp)} "
            f"(n={(main.Species==sp).sum()})",
            loc="left",
            fontsize=15,
            fontweight="bold",
            pad=17
        )

        for spine in ax.spines.values():
            spine.set_visible(False)

    fig.text(
        0.055,
        0.985,
        "D",
        fontsize=27,
        fontweight="bold"
    )

    fig.text(
        0.095,
        0.985,
        "Within-species defense–AMR co-occurrence",
        fontsize=21,
        fontweight="bold"
    )

    color_ax = fig.add_axes([
        0.905, 0.28, 0.016, 0.43
    ])

    smappable = plt.cm.ScalarMappable(
        norm=norm,
        cmap=cmap
    )

    fig.colorbar(
        smappable,
        cax=color_ax,
        label="Corrected log2 odds ratio"
    )

    fig.text(
        0.50,
        0.025,
        "Ellipse width = association magnitude; "
        "colour = direction; "
        "* = BH-adjusted p < 0.05; "
        "blank = insufficient observations.",
        ha="center",
        fontsize=11
    )

    export(
        fig,
        group,
        "FIG3D_ELLIPTICAL_COOCCURRENCE"
    )


# ============================================================
# REGRESSION ANALYSIS
# POISSON GLM WITH DEVIANCE-EXPLAINED PSEUDO R²
# ============================================================

def calculate_regression(main):

    records = []
    predictions = {}

    for sp, subset in main.groupby("Species"):

        g = subset.dropna(
            subset=[
                "AMR",
                "Defense",
                "Genome_bp"
            ]
        ).copy()

        g = g[
            g["Genome_bp"] > 0
        ]

        n = len(g)

        if n < MIN_N:
            continue

        if (
            g["AMR"].nunique() < 2
            or g["Defense"].nunique() < 2
        ):
            continue

        X = pd.DataFrame(
            {
                "AMR": g["AMR"].astype(float)
            },
            index=g.index
        )

        if n >= 25:

            # Use Human as reference when available.
            eligible = [
                source
                for source in SOURCES
                if g["Source"].eq(source).sum() >= MIN_N
            ]

            for source in eligible[1:]:

                X["Source_" + source] = (
                    g["Source"].eq(source)
                    .astype(float)
                )

        X = sm.add_constant(
            X,
            has_constant="add"
        )

        y = g["Defense"].astype(float)

        offset = np.log(
            g["Genome_bp"].astype(float)/1e6
        )

        try:

            model = sm.GLM(
                y,
                X,
                family=sm.families.Poisson(),
                offset=offset
            )

            result = model.fit(
                cov_type="HC3",
                maxiter=150
            )

            beta = float(
                result.params["AMR"]
            )

            se = float(
                result.bse["AMR"]
            )

            p = float(
                result.pvalues["AMR"]
            )

            # Deviance-explained pseudo R².
            # Uses intercept-only null deviance.
            null_dev = float(
                result.null_deviance
            )

            residual_dev = float(
                result.deviance
            )

            pseudo_r2 = (
                1-residual_dev/null_dev
                if null_dev > 0
                else np.nan
            )

            rr = np.exp(beta)

            lower = np.exp(
                beta-1.96*se
            )

            upper = np.exp(
                beta+1.96*se
            )

            records.append({
                "Species": sp,
                "N": n,
                "Beta": beta,
                "Rate_Ratio": rr,
                "RR_Lower95": lower,
                "RR_Upper95": upper,
                "P_raw": p,
                "R2_Deviance": pseudo_r2,
                "Residual_Deviance": residual_dev,
                "Null_Deviance": null_dev,
                "Pearson_Dispersion": (
                    result.pearson_chi2
                    / max(result.df_resid,1)
                )
            })

            xgrid = np.linspace(
                g["AMR"].min(),
                g["AMR"].max(),
                100
            )

            predX = pd.DataFrame(
                0.0,
                index=range(len(xgrid)),
                columns=X.columns
            )

            predX["const"] = 1.0
            predX["AMR"] = xgrid

            pred_offset = np.full(
                len(xgrid),
                np.log(
                    g["Genome_bp"].median()/1e6
                )
            )

            pred = result.get_prediction(
                predX,
                offset=pred_offset
            ).summary_frame()

            predictions[sp] = {
                "x": xgrid,
                "mean": pred["mean"].to_numpy(),
                "low": pred["mean_ci_lower"].to_numpy(),
                "high": pred["mean_ci_upper"].to_numpy()
            }

        except Exception as exc:

            print(
                "REGRESSION SKIPPED:",
                sp,
                str(exc),
                flush=True
            )

    if not records:
        return pd.DataFrame(), {}

    results = apply_bh(
        pd.DataFrame(records)
    )

    return results, predictions


# ============================================================
# FIGURE 3E
# LABELLED REGRESSION FOREST PLOT
# ============================================================

def figure_3e(main, regression):

    group = "FIGURE_3E_LABELLED_REGRESSION_FOREST"

    order = (
        main["Species"]
        .value_counts()
        .index.tolist()
    )

    data = (
        regression
        .set_index("Species")
        .reindex(order)
        .dropna(subset=["Rate_Ratio"])
        .reset_index()
    )

    fig, ax = plt.subplots(
        figsize=(18, 12)
    )

    fig.subplots_adjust(
        left=0.26,
        right=0.68,
        top=0.87,
        bottom=0.13
    )

    for i, row in enumerate(data.itertuples()):

        color = (
            "#008F84"
            if row.q_BH < 0.05
            else "#8495A1"
        )

        ax.plot(
            [row.RR_Lower95, row.RR_Upper95],
            [i, i],
            color=color,
            linewidth=2.6
        )

        ax.scatter(
            row.Rate_Ratio,
            i,
            s=72,
            color=color,
            edgecolor="white",
            linewidth=0.6,
            zorder=5
        )

    ax.axvline(
        1.0,
        linestyle="--",
        color="#60727D",
        linewidth=1.2
    )

    ax.set_xscale("log")

    ax.set_yticks(
        range(len(data))
    )

    ax.set_yticklabels(
        [
            f"{short_species(r.Species)} "
            f"(n={r.N})"
            for r in data.itertuples()
        ],
        fontsize=12
    )

    ax.set_ylim(
        len(data)-0.5,
        -0.6
    )

    ax.set_xlabel(
        "Rate ratio per additional AMR annotation (95% CI)",
        fontsize=13
    )

    # Annotation columns are outside the plotting axis,
    # avoiding intersections with confidence intervals.
    blend = blended_transform_factory(
        ax.transAxes,
        ax.transData
    )

    for i, row in enumerate(data.itertuples()):

        ax.text(
            1.04,
            i,
            f"{row.Rate_Ratio:.3f} "
            f"[{row.RR_Lower95:.3f}, "
            f"{row.RR_Upper95:.3f}]",
            transform=blend,
            ha="left",
            va="center",
            fontsize=10.5,
            clip_on=False
        )

        ax.text(
            1.55,
            i,
            format_p(row.q_BH),
            transform=blend,
            ha="left",
            va="center",
            fontsize=10.5,
            clip_on=False
        )

        ax.text(
            1.89,
            i,
            f"{row.R2_Deviance:.3f}",
            transform=blend,
            ha="left",
            va="center",
            fontsize=10.5,
            clip_on=False
        )

    ax.text(
        1.04, 1.035,
        "Rate ratio [95% CI]",
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold"
    )

    ax.text(
        1.55, 1.035,
        "BH q",
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold"
    )

    ax.text(
        1.89, 1.035,
        "R²dev",
        transform=ax.transAxes,
        fontsize=11,
        fontweight="bold"
    )

    fig.text(
        0.055,
        0.965,
        "E",
        fontsize=27,
        fontweight="bold"
    )

    fig.text(
        0.095,
        0.965,
        "Species-specific AMR–defense regression",
        fontsize=21,
        fontweight="bold"
    )

    fig.text(
        0.52,
        0.05,
        "Poisson GLM with genome-size offset; "
        "HC3 robust uncertainty; "
        "BH adjustment; "
        "R²dev = deviance-explained pseudo-R².",
        ha="center",
        fontsize=11
    )

    export(
        fig,
        group,
        "FIG3E_REGRESSION_FOREST_ANNOTATED"
    )


# ============================================================
# FIGURE 3F
# FITTED REGRESSION CURVES WITH R²dev AND BH q
# ============================================================

def figure_3f(main, regression, predictions):

    group = "FIGURE_3F_LABELLED_REGRESSION_CURVES"

    order = (
        main["Species"]
        .value_counts()
        .index.tolist()
    )

    selected = [
        species
        for species in order
        if species in predictions
    ][:5]

    line_colors = [
        "#008E79",
        "#C98905",
        "#278EC4",
        "#B5534C",
        "#4B6386"
    ]

    results = regression.set_index("Species")

    fig, ax = plt.subplots(
        figsize=(15, 10)
    )

    fig.subplots_adjust(
        left=0.13,
        right=0.95,
        top=0.88,
        bottom=0.25
    )

    for i, sp in enumerate(selected):

        pred = predictions[sp]
        row = results.loc[sp]

        color = line_colors[i]

        ax.plot(
            pred["x"],
            pred["mean"],
            color=color,
            linewidth=2.8,
            label=(
                f"{short_species(sp)} "
                f"(n={int(row.N)}, "
                f"R²dev={row.R2_Deviance:.3f}, "
                f"q={format_p(row.q_BH)})"
            )
        )

        ax.fill_between(
            pred["x"],
            pred["low"],
            pred["high"],
            color=color,
            alpha=0.13
        )

    ax.set_xlabel(
        "Distinct AMR gene-symbol annotations per genome",
        fontsize=13
    )

    ax.set_ylabel(
        "Fitted non-PDC defense-system instances per genome",
        fontsize=13
    )

    ax.set_title(
        "F  Species-specific fitted count regressions",
        loc="left",
        fontsize=21,
        fontweight="bold",
        pad=25
    )

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.14),
        ncol=2,
        frameon=False,
        fontsize=11
    )

    export(
        fig,
        group,
        "FIG3F_FITTED_CURVES_R2_AND_BH"
    )

    # Individual regression plot for every species.
    individual = group + "/INDIVIDUAL_SPECIES"

    for sp in regression["Species"]:

        subset = main[
            main["Species"].eq(sp)
        ].dropna(
            subset=["AMR", "Defense", "Genome_bp"]
        )

        pred = predictions[sp]
        row = results.loc[sp]

        fig, ax = plt.subplots(
            figsize=(11, 9)
        )

        fig.subplots_adjust(
            left=0.14,
            right=0.96,
            top=0.81,
            bottom=0.17
        )

        rng = np.random.default_rng(
            20261107
        )

        xraw = subset["AMR"].to_numpy(float)
        yraw = subset["Defense"].to_numpy(float)

        ax.scatter(
            xraw + rng.uniform(-0.16,0.16,len(xraw)),
            yraw + rng.uniform(-0.16,0.16,len(yraw)),
            s=16,
            alpha=0.27,
            color="#328F9A",
            edgecolors="none",
            rasterized=True
        )

        ax.plot(
            pred["x"],
            pred["mean"],
            color="#BA403C",
            linewidth=2.8
        )

        ax.fill_between(
            pred["x"],
            pred["low"],
            pred["high"],
            color="#BA403C",
            alpha=0.16
        )

        ax.set_title(
            short_species(sp),
            loc="left",
            fontsize=20,
            fontweight="bold",
            fontstyle="italic",
            pad=24
        )

        # Dedicated annotation row above the plotting area.
        fig.text(
            0.14,
            0.91,
            (
                f"n={int(row.N)}   |   "
                f"RR={row.Rate_Ratio:.3f} "
                f"[{row.RR_Lower95:.3f}, "
                f"{row.RR_Upper95:.3f}]   |   "
                f"BH q={format_p(row.q_BH)}   |   "
                f"R²dev={row.R2_Deviance:.3f}"
            ),
            fontsize=12,
            color="#344956"
        )

        ax.set_xlabel(
            "AMR annotations per genome"
        )

        ax.set_ylabel(
            "Predicted non-PDC defense systems per genome"
        )

        safe = re.sub(
            r"[^A-Za-z0-9]+",
            "_",
            sp
        )

        export(
            fig,
            individual,
            safe + "_REGRESSION_R2_BH"
        )


# ============================================================
# MAIN
# ============================================================

def main():

    ROOT.mkdir(
        parents=True,
        exist_ok=True
    )

    if not MASTER.exists():
        raise FileNotFoundError(
            f"Workbook not found: {MASTER}"
        )

    print("="*75)
    print("CITROBACTER — FIGURE 3 FINAL REVISED")
    print("="*75)

    main, systems = load_data()

    print(
        "Genomes:", len(main),
        "| Species:", main["Species"].nunique(),
        "| Median defense systems:", main["Defense"].median(),
        flush=True
    )

    print("\nCreating Figure 3A...")
    figure_3a(main, systems)

    print("\nCreating Figure 3B...")
    figure_3b(main, systems)

    print("\nCreating Figure 3C...")
    figure_3c(main)

    print("\nCreating Figure 3D...")
    figure_3d(main, systems)

    print("\nCalculating regression models...")
    regression, predictions = calculate_regression(main)

    if regression.empty:
        raise RuntimeError(
            "No eligible regression models."
        )

    regression.to_csv(
        outdir("00_AUDIT")
        / "FIG3E_F_POISSON_REGRESSION_FULL_STATISTICS.csv",
        index=False
    )

    print("\nCreating Figure 3E...")
    figure_3e(main, regression)

    print("\nCreating Figure 3F...")
    figure_3f(main, regression, predictions)

    print("\n" + "="*75)
    print("ALL FIGURES COMPLETED")
    print("Output:", ROOT)
    print("="*75)


if __name__ == "__main__":
    main()
