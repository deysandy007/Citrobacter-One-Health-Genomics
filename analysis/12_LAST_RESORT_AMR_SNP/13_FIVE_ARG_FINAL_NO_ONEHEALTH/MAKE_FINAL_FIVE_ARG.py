
#!/usr/bin/env python3

from pathlib import Path
import re
import math
import gc

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.colors import LinearSegmentedColormap
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator


# ============================================================
# CONFIGURATION
# ============================================================

MASTER = Path(
    r"D:\Citrobacter\12_LAST_RESORT_AMR_SNP"
    r"\09_FINAL_13_ARG_FIGURES"
    r"\Citrobacter_COMPLETE_2129_ARG_MASTER.xlsx"
)

OUT = Path(
    r"D:\Citrobacter\12_LAST_RESORT_AMR_SNP"
    r"\13_FIVE_ARG_FINAL_NO_ONEHEALTH"
)

FIGURES = OUT / "01_FIGURES"
TABLES = OUT / "02_TABLES"

for folder in (OUT, FIGURES, TABLES):
    folder.mkdir(parents=True, exist_ok=True)

DPI = 600

FAMILIES = [
    "IMP",
    "KPC",
    "OXA48",
    "NDM",
    "VIM"
]

DISPLAY = {
    "IMP": "IMP",
    "KPC": "KPC",
    "OXA48": "OXA-48-like",
    "NDM": "NDM",
    "VIM": "VIM"
}

LETTERS = {
    "IMP": "A",
    "KPC": "B",
    "OXA48": "C",
    "NDM": "D",
    "VIM": "E"
}

# Effective, publication-style gradient.
CMAP = LinearSegmentedColormap.from_list(
    "ARG_prevalence",
    [
        "#FFFFFF",
        "#E0F3F3",
        "#A1DADB",
        "#4CA9BD",
        "#19749A",
        "#063A69"
    ],
    N=256
)

CMAP.set_bad("#F2F2F2")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.spines.left": False,
    "axes.spines.bottom": False,
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})


# ============================================================
# HELPERS
# ============================================================

def clean_text(value):
    if pd.isna(value):
        return ""
    text = str(value).strip()
    if text.lower() in {
        "", "nan", "none", "null", "n/a", "na"
    }:
        return ""
    return text


def normalize_family(value):
    text = clean_text(value).upper()

    if text in {
        "OXA48", "OXA-48", "OXA_48",
        "OXA48LIKE", "OXA-48-LIKE"
    }:
        return "OXA48"

    return text


def valid_year(values):
    years = pd.to_numeric(
        values,
        errors="coerce"
    )

    return years.where(
        years.between(1900, 2026)
    )


def save_figure(fig, basename):

    pdf_file = FIGURES / (
        basename + ".pdf"
    )

    jpg_file = FIGURES / (
        basename + "_600DPI.jpg"
    )

    # Save the vector PDF first.
    fig.savefig(
        pdf_file,
        facecolor="white"
    )

    # The figure is bounded by 16 x 24 inches.
    # At 600 DPI, it stays below the JPEG limit.
    fig.savefig(
        jpg_file,
        dpi=DPI,
        facecolor="white",
        pil_kwargs={
            "quality": 89,
            "subsampling": 0
        }
    )

    plt.close(fig)
    gc.collect()

    print("  PDF:", pdf_file.name)
    print("  JPEG:", jpg_file.name)


# ============================================================
# READ EXACT EXCEL SHEETS
# ============================================================

def load_data():

    if not MASTER.exists():
        raise FileNotFoundError(MASTER)

    print("[1] Reading genome metadata")

    metadata = pd.read_excel(
        MASTER,
        sheet_name="COMPLETE_2129_GENOME_MASTER",
        usecols=[
            "Assembly_Accession",
            "Species",
            "Final_Collection_Year",
            "Collection_Year",
            "Final_Country",
            "Country",
            "FINAL_INCLUDE"
        ]
    )

    included = (
        metadata["FINAL_INCLUDE"]
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "yes"])
    )

    metadata = metadata.loc[
        included
    ].copy()

    metadata["Genome"] = (
        metadata["Assembly_Accession"]
        .astype(str)
        .str.strip()
    )

    metadata["Collection_Year_Used"] = (
        valid_year(
            metadata["Final_Collection_Year"]
        )
        .fillna(
            valid_year(
                metadata["Collection_Year"]
            )
        )
    )

    final_countries = (
        metadata["Final_Country"]
        .map(clean_text)
    )

    original_countries = (
        metadata["Country"]
        .map(clean_text)
    )

    metadata["Country_Used"] = [
        final or original or "Not reported"
        for final, original in zip(
            final_countries,
            original_countries
        )
    ]

    metadata = (
        metadata[
            [
                "Genome",
                "Species",
                "Collection_Year_Used",
                "Country_Used"
            ]
        ]
        .drop_duplicates("Genome")
    )

    print("[2] Reading amino acid substitutions")

    events = pd.read_excel(
        MASTER,
        sheet_name="ALL_ALIGNMENT_EVENTS"
    )

    events["Genome"] = (
        events["Genome"]
        .astype(str)
        .str.strip()
    )

    events["Family"] = (
        events["Family"]
        .map(normalize_family)
    )

    events["Gene_Allele"] = (
        events["Gene_Allele"]
        .map(clean_text)
    )

    events["Change"] = (
        events["Change"]
        .map(clean_text)
    )

    events = events[
        events["Family"].isin(FAMILIES)
        &
        events["Event"]
        .astype(str)
        .str.upper()
        .eq("SUBSTITUTION")
        &
        events["Change"].ne("")
    ].copy()

    # Drop duplicate metadata before merging.
    events = events.drop(
        columns=[
            "Species",
            "Country",
            "Collection_Year",
            "Final_Country",
            "Final_Collection_Year"
        ],
        errors="ignore"
    )

    data = events.merge(
        metadata,
        on="Genome",
        how="inner",
        validate="many_to_one"
    )

    # Count each genome once for each
    # family / allele / amino acid change.
    data = data.drop_duplicates([
        "Genome",
        "Family",
        "Gene_Allele",
        "Change"
    ])

    # Retain undated entries in the accession audit.
    data.to_csv(
        TABLES /
        "ALL_FIVE_ARG_ACCESSION_LEVEL_RECORDS.csv",
        index=False
    )

    dated = data[
        data["Collection_Year_Used"].notna()
    ].copy()

    dated["Year"] = (
        dated["Collection_Year_Used"]
        .astype(int)
    )

    print("Included genomes:", len(metadata))
    print("All substitution records:", len(data))
    print("Dated substitution records:", len(dated))
    print(
        "Undated substitution records:",
        len(data)-len(dated)
    )

    return data, dated


# ============================================================
# FIGURE FOR ONE ARG FAMILY
# ============================================================

def make_family_figure(all_data, dated, family):

    subset = dated[
        dated["Family"].eq(family)
    ].copy()

    if subset.empty:
        print(
            "No dated substitutions for",
            family
        )
        return

    print(
        "\nGenerating",
        family,
        flush=True
    )

    # --------------------------------------------------------
    # ALL ALLELE / CHANGE / COUNTRY COMBINATIONS
    # --------------------------------------------------------

    rows = (
        subset.groupby(
            [
                "Gene_Allele",
                "Change",
                "Country_Used"
            ]
        )
        .agg(
            Total_Genomes=("Genome", "nunique"),
            First_Year=("Year", "min")
        )
        .reset_index()
        .sort_values(
            [
                "Gene_Allele",
                "Change",
                "Country_Used"
            ]
        )
        .reset_index(drop=True)
    )

    row_keys = list(
        rows[
            [
                "Gene_Allele",
                "Change",
                "Country_Used"
            ]
        ].itertuples(
            index=False,
            name=None
        )
    )

    row_labels = [
        f"{allele}  |  {change}  |  {country}"
        for allele, change, country
        in row_keys
    ]

    # Use a continuous year axis.
    min_year = int(
        subset["Year"].min()
    )

    max_year = int(
        subset["Year"].max()
    )

    years = list(
        range(
            min_year,
            max_year+1
        )
    )

    year_to_column = {
        year: i
        for i, year in enumerate(years)
    }

    row_to_index = {
        key: i
        for i, key in enumerate(row_keys)
    }

    counts = (
        subset.groupby(
            [
                "Gene_Allele",
                "Change",
                "Country_Used",
                "Year"
            ]
        )["Genome"]
        .nunique()
        .reset_index(name="Genomes")
    )

    matrix = np.zeros(
        (
            len(rows),
            len(years)
        ),
        dtype=np.int32
    )

    for record in counts.itertuples(index=False):

        key = (
            record.Gene_Allele,
            record.Change,
            record.Country_Used
        )

        i = row_to_index[key]
        j = year_to_column[
            int(record.Year)
        ]

        matrix[i, j] = int(
            record.Genomes
        )

    # --------------------------------------------------------
    # SAVE EXACT COUNTS
    # --------------------------------------------------------

    counts.to_csv(
        TABLES /
        f"{family}_COUNTRY_YEAR_EXACT_COUNTS.csv",
        index=False
    )

    rows.to_csv(
        TABLES /
        f"{family}_ALL_SUBSTITUTION_COUNTRY_ROWS.csv",
        index=False
    )

    matrix_df = pd.DataFrame(
        matrix,
        index=row_labels,
        columns=years
    )

    matrix_df.to_csv(
        TABLES /
        f"{family}_COMPLETE_HEATMAP_MATRIX.csv"
    )

    # --------------------------------------------------------
    # FIGURE SIZE
    # --------------------------------------------------------

    nrows = len(row_labels)
    ncols = len(years)

    # Bounded dimensions prevent JPEG export errors.
    width = 16.0

    height = min(
        24.0,
        max(
            8.5,
            3.0 + nrows*0.22
        )
    )

    fig = plt.figure(
        figsize=(width, height),
        facecolor="white"
    )

    # Provide substantial space for long row names.
    ax = fig.add_axes([
        0.33,
        0.235,
        0.58,
        0.655
    ])

    vmax = max(
        1,
        int(matrix.max())
    )

    # White means no observation.
    im = ax.imshow(
        matrix,
        cmap=CMAP,
        norm=Normalize(
            vmin=0,
            vmax=vmax
        ),
        aspect="auto",
        interpolation="nearest"
    )

    # --------------------------------------------------------
    # ROW LABELS
    # --------------------------------------------------------

    label_font = (
        10 if nrows <= 20
        else 9 if nrows <= 45
        else 8 if nrows <= 95
        else 7
    )

    ax.set_yticks(
        np.arange(nrows)
    )

    ax.set_yticklabels(
        row_labels,
        fontsize=label_font
    )

    ax.set_xticks(
        np.arange(ncols)
    )

    ax.set_xticklabels(
        years,
        rotation=90,
        fontsize=9
    )

    ax.tick_params(
        axis="both",
        length=0
    )

    # --------------------------------------------------------
    # PRINT ACTUAL GENOME COUNTS
    # --------------------------------------------------------

    max_label_count = int(
        matrix.max()
    )

    annotation_font = (
        9 if nrows <= 20
        else 8 if nrows <= 45
        else 7 if nrows <= 95
        else 6
    )

    for i in range(nrows):

        for j in range(ncols):

            number = int(
                matrix[i, j]
            )

            if number == 0:
                continue

            text_color = (
                "white"
                if number >= vmax*0.50
                else "#153647"
            )

            ax.text(
                j,
                i,
                str(number),
                ha="center",
                va="center",
                fontsize=annotation_font,
                fontweight="bold",
                color=text_color
            )

    # Subtle cell borders.
    ax.set_xticks(
        np.arange(-0.5, ncols, 1),
        minor=True
    )

    ax.set_yticks(
        np.arange(-0.5, nrows, 1),
        minor=True
    )

    ax.grid(
        which="minor",
        color="#E6EDF0",
        linewidth=0.30
    )

    ax.tick_params(
        which="minor",
        bottom=False,
        left=False
    )

    # --------------------------------------------------------
    # FIGURE TITLE
    # --------------------------------------------------------

    family_name = DISPLAY[family]

    fig.text(
        0.055,
        0.963,
        f"{LETTERS[family]}. {family_name} amino acid "
        "substitutions",
        fontsize=20,
        fontweight="bold"
    )

    fig.text(
        0.055,
        0.929,
        "Country-specific distribution across "
        "genome collection years",
        fontsize=12,
        color="#506672"
    )

    # --------------------------------------------------------
    # COLOURBAR
    # --------------------------------------------------------

    cax = fig.add_axes([
        0.93,
        0.19,
        0.016,
        0.60
    ])

    colorbar = fig.colorbar(
        im,
        cax=cax
    )

    colorbar.set_label(
        "Number of distinct genomes",
        fontsize=11
    )

    colorbar.locator = MaxNLocator(
        integer=True,
        nbins=7
    )

    colorbar.update_ticks()

    # --------------------------------------------------------
    # SUMMARY BELOW PLOT
    # --------------------------------------------------------

    positive_genomes = (
        subset["Genome"].nunique()
    )

    n_changes = (
        subset[
            ["Gene_Allele", "Change"]
        ]
        .drop_duplicates()
        .shape[0]
    )

    countries = (
        subset["Country_Used"].nunique()
    )

    fig.text(
        0.50,
        0.065,
        (
            f"Positive genomes: {positive_genomes}   |   "
            f"Allele–substitution combinations: {n_changes}   |   "
            f"Countries: {countries}   |   "
            f"Collection years: {min_year}–{max_year}"
        ),
        fontsize=10.5,
        ha="center",
        fontweight="medium"
    )

    fig.text(
        0.50,
        0.039,
        "Each nonzero cell displays its exact genome count. "
        "Dates indicate sample collection, not mutation origin.",
        fontsize=9.5,
        ha="center",
        color="#526773"
    )

    # --------------------------------------------------------
    # EXPORT
    # --------------------------------------------------------

    basename = (
        f"FIG_{LETTERS[family]}_"
        f"{family}_COUNTRY_YEAR_"
        "NO_ONEHEALTH"
    )

    save_figure(
        fig,
        basename
    )

    print(
        "  Rows:", nrows,
        "| Years:", ncols,
        "| Genomes:", positive_genomes,
        flush=True
    )


# ============================================================
# MAIN
# ============================================================

def main():

    print("="*78)
    print(
        "CITROBACTER — FIVE ARG COUNTRY/YEAR HEATMAPS"
    )
    print(
        "NO ONE HEALTH CLASSIFICATION"
    )
    print("="*78)

    all_data, dated = load_data()

    for family in FAMILIES:

        make_family_figure(
            all_data,
            dated,
            family
        )

    print("="*78)
    print("ALL FIVE FIGURES COMPLETED")
    print("Figures:", FIGURES)
    print("Tables:", TABLES)
    print("="*78)


if __name__ == "__main__":
    main()
