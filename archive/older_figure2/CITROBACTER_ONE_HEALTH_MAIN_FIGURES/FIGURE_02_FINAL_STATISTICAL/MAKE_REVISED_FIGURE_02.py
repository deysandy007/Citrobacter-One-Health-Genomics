
#!/usr/bin/env python3

from pathlib import Path
import re
import sys
import logging
from itertools import combinations

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgba
from scipy.stats import kruskal, mannwhitneyu


# ============================================================
# PATHS
# ============================================================

MASTER = Path(
    r"D:\Citrobacter\CITROBACTER_COMPACT_SUPPLEMENTARY"
    r"\Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

ROOT = Path(
    r"D:\Citrobacter\CITROBACTER_ONE_HEALTH_MAIN_FIGURES"
    r"\FIGURE_02_REVISED"
)

DPI = 600

SOURCES = ["Human", "Animal", "Environment", "Food"]

COLORS = {
    "Human": "#E69F00",
    "Animal": "#56B4E9",
    "Environment": "#009E73",
    "Food": "#7F858D"
}

FAMILIES = [
    "NDM", "KPC", "OXA-48-like", "VIM", "IMP",
    "CTX-M", "CMY", "DHA", "qnrB", "qnrS"
]

CARB = ["NDM", "KPC", "OXA-48-like", "VIM", "IMP"]

PATTERNS = {
    "NDM": r"^blaNDM(?:-|$)",
    "KPC": r"^blaKPC(?:-|$)",
    "OXA-48-like": (
        r"^blaOXA-(?:48|181|232|244|162|204|370|436|484)"
        r"(?:$|[^0-9])"
    ),
    "VIM": r"^blaVIM(?:-|$)",
    "IMP": r"^blaIMP(?:-|$)",
    "CTX-M": r"^blaCTX-M(?:-|$)",
    "CMY": r"^blaCMY(?:-|$)",
    "DHA": r"^blaDHA(?:-|$)",
    "qnrB": r"^qnrB(?:[-0-9]|$)",
    "qnrS": r"^qnrS(?:[-0-9]|$)"
}

TOP_SPECIES = 12
TOP_COUNTRIES = 18

PRIMARY_STAT_GROUPS = [
    "Human", "Environment", "Animal"
]


# ============================================================
# SETUP
# ============================================================

def setup():

    ROOT.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(
                ROOT / "FIGURE_02_REVISED_RUN.log",
                mode="w",
                encoding="utf-8"
            )
        ]
    )

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 13,
        "axes.labelsize": 14,
        "axes.titlesize": 19,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "savefig.facecolor": "white"
    })


def output_folder(name):

    folder = ROOT / name
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def save(fig, folder, name):

    output = folder / f"{name}_600DPI.jpg"

    fig.savefig(
        output,
        dpi=DPI,
        bbox_inches="tight",
        facecolor="white",
        pil_kwargs={
            "quality": 93,
            "subsampling": 0
        }
    )

    plt.close(fig)
    logging.info("SAVED: %s", output)


# ============================================================
# DATA LOADING
# ============================================================

def load_data():

    main_cols = [
        "Assembly_Accession",
        "Species",
        "Final_Country",
        "Final_One_Health_Source",
        "FINAL_INCLUDE",
        "AMR_Unique_Gene_Count"
    ]

    df = pd.read_excel(
        MASTER,
        sheet_name="FINAL_INTEGRATED_MASTER",
        usecols=main_cols
    )

    include = (
        df["FINAL_INCLUDE"]
        .astype(str)
        .str.lower()
        .str.strip()
        .isin(["true", "yes", "1"])
    )

    df = df.loc[include].copy()

    if df["Assembly_Accession"].duplicated().any():
        raise ValueError("Duplicate assembly accessions detected.")

    df["Source"] = (
        df["Final_One_Health_Source"]
        .astype(str)
        .str.strip()
    )

    if not df["Source"].isin(SOURCES).all():
        raise ValueError("Unexpected One Health source.")

    df["Species"] = df["Species"].fillna(
        "Citrobacter unassigned"
    )

    df["Country"] = (
        df["Final_Country"]
        .fillna("Unknown")
        .astype(str)
        .str.strip()
        .replace({
            "USA": "United States",
            "United States of America": "United States",
            "Czech Republic": "Czechia",
            "UK": "United Kingdom",
            "Russian Federation": "Russia"
        })
    )

    df["AMR_Count"] = pd.to_numeric(
        df["AMR_Unique_Gene_Count"],
        errors="coerce"
    )

    if df["AMR_Count"].isna().any():
        raise ValueError("Missing AMR burden measurements.")

    detections = pd.read_excel(
        MASTER,
        sheet_name="AMRFINDER_ALL_DETECTIONS",
        usecols=[
            "Assembly_Accession",
            "Element symbol",
            "Type"
        ]
    )

    detections = detections[
        detections["Type"]
        .astype(str)
        .str.upper()
        .eq("AMR")
    ].copy()

    detections = detections[
        detections["Assembly_Accession"].isin(
            df["Assembly_Accession"]
        )
    ]

    detections["symbol"] = (
        detections["Element symbol"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    for family in FAMILIES:

        pattern = PATTERNS[family]

        positive = set(
            detections.loc[
                detections["symbol"].str.contains(
                    pattern,
                    case=False,
                    regex=True
                ),
                "Assembly_Accession"
            ]
        )

        df[family] = (
            df["Assembly_Accession"]
            .isin(positive)
            .astype(int)
        )

    logging.info("Included genomes: %d", len(df))
    logging.info("Countries: %d", df["Country"].nunique())

    for source in SOURCES:
        logging.info(
            "%s: %d genomes",
            source,
            (df["Source"] == source).sum()
        )

    return df


# ============================================================
# FIGURE 2A
# SPECIES × AMR FAMILY PIE-BUBBLE MATRIX
# ============================================================

def figure_2a(df):

    folder = output_folder(
        "FIGURE_2A_SOURCE_INTEGRATED_PIE_BUBBLE"
    )

    species = (
        df["Species"]
        .value_counts()
        .head(TOP_SPECIES)
        .index.tolist()
    )

    rows = []

    for sp in species:

        sub = df[df["Species"] == sp]

        for family in FAMILIES:

            positive = sub[sub[family] == 1]

            n = len(sub)
            k = len(positive)

            row = {
                "Species": sp,
                "Gene_Family": family,
                "Total_Genomes": n,
                "Positive_Genomes": k,
                "Prevalence_Percent": 100*k/n
            }

            for source in SOURCES:
                row[source] = int(
                    (positive["Source"] == source).sum()
                )

            rows.append(row)

    data = pd.DataFrame(rows)

    data.to_csv(
        folder / "FIG2A_SOURCE_PIE_BUBBLE_DATA.csv",
        index=False
    )

    fig, ax = plt.subplots(
        figsize=(22, 15),
        facecolor="white"
    )

    # Matrix cells: species on Y, gene families on X.
    # Bubble area is proportional to within-species
    # prevalence. Pie sectors describe sources among
    # positive genomes.

    for i, sp in enumerate(species):

        for j, family in enumerate(FAMILIES):

            row = data[
                (data["Species"] == sp)
                & (data["Gene_Family"] == family)
            ].iloc[0]

            k = int(row["Positive_Genomes"])
            n = int(row["Total_Genomes"])
            p = float(row["Prevalence_Percent"])

            if k == 0:
                ax.plot(
                    j, i,
                    marker=".",
                    color="#D5DDE1",
                    markersize=5
                )
                continue

            # Area is proportional to prevalence.
            radius = 0.37 * np.sqrt(p/100)

            # Minimum visual radius for rare detections.
            radius = max(radius, 0.075)

            start_angle = 90

            for source in SOURCES:

                count = int(row[source])

                if count == 0:
                    continue

                sweep = 360 * count / k

                ax.add_patch(
                    Wedge(
                        (j, i),
                        radius,
                        start_angle,
                        start_angle + sweep,
                        facecolor=COLORS[source],
                        edgecolor="white",
                        linewidth=0.45,
                        zorder=3
                    )
                )

                start_angle += sweep

            ax.add_patch(
                Circle(
                    (j, i),
                    radius,
                    fill=False,
                    edgecolor="#203644",
                    linewidth=0.6,
                    zorder=4
                )
            )

            # Positive count and prevalence are recorded
            # as small cell annotations.
            ax.text(
                j,
                i + 0.37,
                f"{k} | {p:.0f}%",
                ha="center",
                va="center",
                fontsize=8.5,
                color="#263B49",
                fontweight="bold"
            )

    species_labels = []

    for sp in species:

        n = int(
            (df["Species"] == sp).sum()
        )

        short = sp.replace(
            "Citrobacter ", "C. "
        )

        species_labels.append(
            f"{short}  (n={n})"
        )

    ax.set_xticks(
        range(len(FAMILIES)),
        FAMILIES,
        fontsize=13,
        fontweight="bold"
    )

    ax.set_yticks(
        range(len(species)),
        species_labels,
        fontsize=12
    )

    ax.set_xlim(
        -0.6,
        len(FAMILIES)-0.4
    )

    ax.set_ylim(
        len(species)-0.5,
        -0.6
    )

    ax.set_aspect("equal")

    ax.set_xticks(
        np.arange(-0.5, len(FAMILIES), 1),
        minor=True
    )

    ax.set_yticks(
        np.arange(-0.5, len(species), 1),
        minor=True
    )

    ax.grid(
        which="minor",
        color="#E3E9ED",
        linewidth=0.8
    )

    ax.tick_params(
        which="minor",
        bottom=False,
        left=False
    )

    ax.set_title(
        "Species-specific resistance determinants and "
        "their One Health source composition",
        fontsize=21,
        fontweight="bold",
        loc="left",
        pad=28
    )

    ax.set_xlabel(
        "Clinically important AMR gene families",
        labelpad=18
    )

    handles = [
        Patch(
            facecolor=COLORS[s],
            label=s
        )
        for s in SOURCES
    ]

    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.085),
        ncol=4,
        frameon=False,
        fontsize=13
    )

    fig.text(
        0.5,
        0.055,
        "Pie sectors: source distribution among positive genomes. "
        "Bubble area: within-species detection prevalence. "
        "Cell annotation: positive genomes | prevalence (%).",
        ha="center",
        fontsize=12
    )

    fig.subplots_adjust(
        left=0.19,
        right=0.97,
        top=0.90,
        bottom=0.17
    )

    save(
        fig,
        folder,
        "FIG2A_SOURCE_INTEGRATED_PIE_BUBBLE"
    )


# ============================================================
# FIGURE 2C
# SOURCE-SPECIFIC COUNTRY CARBAPENEMASE PREVALENCE
# ============================================================

def figure_2c(df):

    base = output_folder(
        "FIGURE_2C_SOURCE_SPECIFIC_CARBAPENEMASE"
    )

    countries = (
        df["Country"]
        .value_counts()
        .head(TOP_COUNTRIES)
        .index.tolist()
    )

    rows = []

    for source in SOURCES:

        subsource = df[df["Source"] == source]

        for country in countries:

            sub = subsource[
                subsource["Country"] == country
            ]

            n = len(sub)

            for family in CARB:

                k = int(sub[family].sum())

                p = (
                    100*k/n if n else np.nan
                )

                rows.append({
                    "Source": source,
                    "Country": country,
                    "Family": family,
                    "Source_Country_Genomes": n,
                    "Positive_Genomes": k,
                    "Prevalence_Percent": p
                })

    results = pd.DataFrame(rows)

    results.to_csv(
        base / "FIG2C_ALL_SOURCE_COUNTRY_CARBAPENEMASE.csv",
        index=False
    )

    for source in SOURCES:

        folder = output_folder(
            "FIGURE_2C_SOURCE_SPECIFIC_CARBAPENEMASE"
            + "/" + source.upper()
        )

        sub = results[
            results["Source"] == source
        ].copy()

        fig, ax = plt.subplots(
            figsize=(18, 14),
            facecolor="white"
        )

        for i, country in enumerate(countries):

            for j, family in enumerate(CARB):

                row = sub[
                    (sub["Country"] == country)
                    & (sub["Family"] == family)
                ].iloc[0]

                n = int(
                    row["Source_Country_Genomes"]
                )

                k = int(
                    row["Positive_Genomes"]
                )

                if n == 0:

                    ax.text(
                        j, i,
                        "NA",
                        ha="center",
                        va="center",
                        fontsize=10,
                        color="#B1BCC2"
                    )

                    continue

                p = 100*k/n

                if k:

                    # Circle area proportional to prevalence
                    size = 85 + 1000*p/100

                    ax.scatter(
                        j - 0.17,
                        i,
                        s=size,
                        color=COLORS[source],
                        edgecolor="#263D49",
                        linewidth=0.7,
                        zorder=3
                    )

                else:

                    ax.scatter(
                        j - 0.17,
                        i,
                        s=25,
                        facecolors="none",
                        edgecolors="#CDD5DA",
                        linewidth=0.7
                    )

                ax.text(
                    j + 0.055,
                    i,
                    f"{p:.1f}%\n{k}/{n}",
                    ha="left",
                    va="center",
                    fontsize=10,
                    color="#202F39",
                    fontweight=(
                        "bold" if k else "normal"
                    ),
                    zorder=4
                )

        ax.set_xticks(
            range(len(CARB)),
            CARB,
            fontweight="bold",
            fontsize=14
        )

        ax.set_yticks(
            range(len(countries)),
            countries,
            fontsize=12
        )

        ax.set_xlim(
            -0.55,
            len(CARB)-0.45
        )

        ax.set_ylim(
            len(countries)-0.5,
            -0.65
        )

        ax.set_xticks(
            np.arange(-0.5, len(CARB), 1),
            minor=True
        )

        ax.set_yticks(
            np.arange(-0.5, len(countries), 1),
            minor=True
        )

        ax.grid(
            which="minor",
            color="#E2E9ED",
            linewidth=0.9
        )

        ax.tick_params(
            which="minor",
            bottom=False,
            left=False
        )

        ax.set_title(
            f"{source}-associated Citrobacter: "
            "country-level carbapenemase prevalence",
            loc="left",
            fontweight="bold",
            fontsize=20,
            pad=22
        )

        ax.set_xlabel(
            "Carbapenemase gene family",
            labelpad=14
        )

        fig.text(
            0.5,
            0.055,
            "Bubble area represents the within-country, "
            "within-source detection percentage. "
            "Numbers: prevalence (%) and positive/total genomes. "
            "NA = no genomes from that source and country.",
            ha="center",
            fontsize=11.5
        )

        fig.subplots_adjust(
            left=0.20,
            right=0.97,
            top=0.90,
            bottom=0.12
        )

        save(
            fig,
            folder,
            f"FIG2C_{source.upper()}_CARBAPENEMASE_PREVALENCE"
        )

    return results


# ============================================================
# FIGURE 2D
# AMR GENE SYMBOLS PER GENOME + STATISTICS
# ============================================================

def holm_adjust(pvalues):

    pvalues = np.asarray(
        pvalues,
        dtype=float
    )

    m = len(pvalues)

    order = np.argsort(pvalues)

    adjusted = np.zeros(m)

    current = 0.0

    for rank, index in enumerate(order):

        candidate = min(
            1.0,
            (m-rank) * pvalues[index]
        )

        current = max(
            current,
            candidate
        )

        adjusted[index] = current

    return adjusted


def significance(p):

    if p < 0.0001:
        return "****"

    if p < 0.001:
        return "***"

    if p < 0.01:
        return "**"

    if p < 0.05:
        return "*"

    return "ns"


def figure_2d(df):

    folder = output_folder(
        "FIGURE_2D_AMR_BURDEN_STATISTICS"
    )

    # Three primary groups, excluding the tiny Food
    # group from inferential comparisons.
    groups = PRIMARY_STAT_GROUPS

    data = {
        source: df.loc[
            df["Source"] == source,
            "AMR_Count"
        ].to_numpy(dtype=float)
        for source in SOURCES
    }

    # Omnibus nonparametric comparison.
    H, omnibus_p = kruskal(
        *(data[g] for g in groups)
    )

    pairs = list(
        combinations(groups, 2)
    )

    raw_p = []

    for a, b in pairs:

        _, p = mannwhitneyu(
            data[a],
            data[b],
            alternative="two-sided",
            method="asymptotic"
        )

        raw_p.append(p)

    adjusted = holm_adjust(raw_p)

    statistical_rows = []

    for (a, b), raw, adj in zip(
        pairs,
        raw_p,
        adjusted
    ):

        statistical_rows.append({
            "Group_A": a,
            "Group_B": b,
            "Raw_P": raw,
            "Holm_Adjusted_P": adj,
            "Significance": significance(adj)
        })

    stats = pd.DataFrame(
        statistical_rows
    )

    stats.to_csv(
        folder / "FIG2D_PAIRWISE_HOLM_STATISTICS.csv",
        index=False
    )

    summary = []

    for source in SOURCES:

        values = data[source]

        summary.append({
            "Source": source,
            "N": len(values),
            "Mean": np.mean(values),
            "Median": np.median(values),
            "Q1": np.percentile(values, 25),
            "Q3": np.percentile(values, 75),
            "SD": np.std(values, ddof=1),
            "Minimum": np.min(values),
            "Maximum": np.max(values)
        })

    pd.DataFrame(
        summary
    ).to_csv(
        folder / "FIG2D_AMR_BURDEN_SUMMARY.csv",
        index=False
    )

    # Save raw per-genome data.
    df[
        [
            "Assembly_Accession",
            "Species",
            "Country",
            "Source",
            "AMR_Count"
        ]
    ].to_csv(
        folder / "FIG2D_PER_GENOME_AMR_BURDEN.csv",
        index=False
    )

    fig, ax = plt.subplots(
        figsize=(15, 11),
        facecolor="white"
    )

    values = [
        data[source]
        for source in SOURCES
    ]

    positions = np.arange(
        len(SOURCES)
    )

    bp = ax.boxplot(
        values,
        positions=positions,
        widths=0.47,
        patch_artist=True,
        showfliers=False,
        medianprops={
            "color": "#152936",
            "linewidth": 2.5
        },
        whiskerprops={
            "color": "#526471",
            "linewidth": 1.5
        },
        capprops={
            "color": "#526471",
            "linewidth": 1.5
        }
    )

    rng = np.random.default_rng(
        20261107
    )

    for i, source in enumerate(SOURCES):

        patch = bp["boxes"][i]

        patch.set_facecolor(
            to_rgba(COLORS[source], 0.35)
        )

        patch.set_edgecolor(
            COLORS[source]
        )

        vals = data[source]

        # Plot all genomes with a reproducible jitter.
        jitter = rng.uniform(
            -0.17,
            0.17,
            len(vals)
        )

        ax.scatter(
            np.full(len(vals), i) + jitter,
            vals,
            s=13,
            color=COLORS[source],
            alpha=0.23,
            edgecolors="none",
            rasterized=True,
            zorder=2
        )

        med = np.median(vals)
        q1 = np.percentile(vals, 25)
        q3 = np.percentile(vals, 75)

        ax.text(
            i,
            -3.1,
            f"Median {med:.0f}\n"
            f"IQR {q1:.0f}-{q3:.0f}",
            ha="center",
            va="top",
            fontsize=12,
            fontweight="bold",
            clip_on=False
        )

    ax.set_xticks(
        positions,
        [
            f"{s}\n(n={len(data[s]):,})"
            for s in SOURCES
        ],
        fontsize=13,
        fontweight="bold"
    )

    ax.set_ylabel(
        "Distinct AMR gene symbols per genome",
        fontsize=15,
        fontweight="bold"
    )

    ax.set_title(
        "AMR gene annotation burden across "
        "One Health sources",
        loc="left",
        fontsize=21,
        fontweight="bold",
        pad=20
    )

    ax.set_xlim(
        -0.65,
        3.65
    )

    maximum = max(
        float(np.max(v))
        for v in values
    )

    base = maximum + 2
    step = 3.4

    # Brackets for three primary comparisons.
    for index, ((a, b), p) in enumerate(
        zip(pairs, adjusted)
    ):

        x1 = SOURCES.index(a)
        x2 = SOURCES.index(b)

        y = base + index*step

        ax.plot(
            [x1, x1, x2, x2],
            [y, y+0.6, y+0.6, y],
            color="#263B49",
            linewidth=1.25
        )

        p_string = (
            f"{p:.2e}"
            if p < 0.001
            else f"{p:.4f}"
        )

        ax.text(
            (x1+x2)/2,
            y+0.9,
            f"{significance(p)} | p={p_string}",
            ha="center",
            va="bottom",
            fontsize=11.5,
            fontweight="bold"
        )

    ax.set_ylim(
        -1,
        base + len(pairs)*step + 4
    )

    ax.grid(
        axis="y",
        alpha=0.15
    )

    ax.set_axisbelow(True)

    omnibus_string = (
        f"{omnibus_p:.2e}"
        if omnibus_p < 0.001
        else f"{omnibus_p:.4f}"
    )

    fig.text(
        0.5,
        0.06,
        (
            f"Kruskal-Wallis H={H:.3f}, p={omnibus_string}; "
            "pairwise two-sided Mann-Whitney tests with "
            "Holm correction. Food shown descriptively."
        ),
        ha="center",
        fontsize=12
    )

    fig.subplots_adjust(
        left=0.12,
        right=0.97,
        top=0.90,
        bottom=0.18
    )

    save(
        fig,
        folder,
        "FIG2D_AMR_GENES_PER_GENOME_STATISTICAL"
    )

    logging.info(
        "Kruskal-Wallis H=%.4f p=%.6g",
        H,
        omnibus_p
    )

    logging.info(
        "\n%s",
        stats.to_string(index=False)
    )


# ============================================================
# EXECUTION
# ============================================================

def main():

    setup()

    if not MASTER.exists():
        raise FileNotFoundError(
            str(MASTER)
        )

    logging.info("=" * 70)
    logging.info("CITROBACTER - REVISED FIGURE 2")
    logging.info("=" * 70)

    df = load_data()

    logging.info("Generating Figure 2A...")
    figure_2a(df)

    logging.info("Generating Figure 2C...")
    figure_2c(df)

    logging.info("Generating Figure 2D...")
    figure_2d(df)

    logging.info("=" * 70)
    logging.info("ALL REVISED FIGURE 2 OUTPUTS COMPLETED")
    logging.info("Output: %s", ROOT)
    logging.info("=" * 70)


if __name__ == "__main__":
    main()
