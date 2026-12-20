
#!/usr/bin/env python3

from pathlib import Path
from urllib.request import Request, urlopen
import logging
import sys
import warnings

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, Patch
from matplotlib.ticker import MaxNLocator

import geopandas as gpd
import pycountry


# ============================================================
# CITROBACTER ONE HEALTH - FOUR MAIN FIGURES
# ============================================================

MASTER = Path(
    r"D:\Citrobacter\CITROBACTER_COMPACT_SUPPLEMENTARY"
    r"\Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

ROOT = Path(
    r"D:\Citrobacter\CITROBACTER_ONE_HEALTH_MAIN_FIGURES"
)

CACHE = ROOT / "00_MAP_BASEDATA"

DPI = 600

SOURCES = [
    "Human",
    "Animal",
    "Environment",
    "Food"
]

SOURCE_COLORS = {
    "Human": "#E69F00",
    "Animal": "#56B4E9",
    "Environment": "#009E73",
    "Food": "#7F868D"
}

COUNTRY_ALIASES = {
    "USA": "United States",
    "United States of America": "United States",
    "Czech Republic": "Czechia",
    "UK": "United Kingdom",
    "Russian Federation": "Russia",
    "Viet Nam": "Vietnam",
    "Republic of Korea": "South Korea"
}

ISO_ALIASES = {
    "Russia": "RUS",
    "South Korea": "KOR",
    "Taiwan": "TWN",
    "Hong Kong": "HKG",
    "New Caledonia": "NCL",
    "Tanzania": "TZA",
    "Czechia": "CZE"
}

TOP_COUNTRIES = 18
TOP_SPECIES = 12

MAP_URLS = [
    "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_admin_0_countries.geojson",
    "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_admin_0_countries.geojson"
]


# ============================================================
# GENERAL SETTINGS
# ============================================================

def setup():

    ROOT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(
                ROOT / "ALL_4_FIGURES_run.log",
                mode="w",
                encoding="utf-8"
            )
        ]
    )

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 13,
        "axes.titlesize": 18,
        "axes.labelsize": 14,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False
    })


def save_figure(fig, folder, basename):

    destination = ROOT / folder
    destination.mkdir(parents=True, exist_ok=True)

    output = destination / (
        basename + "_600DPI.jpg"
    )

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

    logging.info(
        "SAVED: %s (%.1f MB)",
        output,
        output.stat().st_size / 1e6
    )


# ============================================================
# LOAD AND CLEAN MASTER SHEET
# ============================================================

def load_master():

    columns = [
        "Assembly_Accession",
        "Species",
        "Final_Country",
        "Final_Collection_Year",
        "Final_One_Health_Source",
        "FINAL_INCLUDE"
    ]

    df = pd.read_excel(
        MASTER,
        sheet_name="FINAL_INTEGRATED_MASTER",
        usecols=columns
    )

    include = (
        df["FINAL_INCLUDE"]
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "yes", "1"])
    )

    df = df.loc[include].copy()

    if df["Assembly_Accession"].duplicated().any():
        raise ValueError(
            "Duplicate assembly accessions found."
        )

    df["Source"] = (
        df["Final_One_Health_Source"]
        .astype("string")
        .str.strip()
    )

    unexpected = sorted(
        set(df["Source"].dropna()) - set(SOURCES)
    )

    if unexpected:
        raise ValueError(
            f"Unexpected One Health categories: {unexpected}"
        )

    df["Country"] = (
        df["Final_Country"]
        .astype("string")
        .str.strip()
        .replace(COUNTRY_ALIASES)
    )

    df["Species"] = (
        df["Species"]
        .fillna("Unassigned Citrobacter")
        .astype(str)
        .str.strip()
    )

    df["Year"] = pd.to_numeric(
        df["Final_Collection_Year"],
        errors="coerce"
    )

    logging.info("=" * 65)
    logging.info("CITROBACTER ONE HEALTH DATA VALIDATION")
    logging.info("=" * 65)

    logging.info("Included genomes: %s", len(df))
    logging.info("Sources: %s", df.Source.value_counts().to_dict())
    logging.info("Countries: %s", df.Country.nunique())
    logging.info("Species labels: %s", df.Species.nunique())
    logging.info("Year range: %s-%s", df.Year.min(), df.Year.max())
    logging.info("Missing collection years: %s", df.Year.isna().sum())

    return df


# ============================================================
# COUNTRY STANDARDIZATION AND GEOGRAPHY
# ============================================================

def iso3(country):

    country = str(country)

    if country in ISO_ALIASES:
        return ISO_ALIASES[country]

    try:
        return pycountry.countries.lookup(country).alpha_3
    except LookupError:
        return None


def get_world_map():

    local = CACHE / "naturalearth_admin0.geojson"

    if not local.exists():

        errors = []

        for url in MAP_URLS:

            try:
                logging.info(
                    "Downloading Natural Earth map: %s", url
                )

                request = Request(
                    url,
                    headers={
                        "User-Agent": "Mozilla/5.0"
                    }
                )

                with urlopen(request, timeout=40) as response:
                    payload = response.read()

                if len(payload) < 100000:
                    raise RuntimeError("Map file unexpectedly small")

                local.write_bytes(payload)

                break

            except Exception as error:
                errors.append(str(error))

        if not local.exists():
            raise RuntimeError(
                "Natural Earth geography download failed. "
                "Check internet connection. "
                + "; ".join(errors)
            )

    try:
        world = gpd.read_file(local)
    except Exception as error:

        local.unlink(missing_ok=True)

        raise RuntimeError(
            "Cannot read map geography. Rerun the script."
        ) from error

    name_col = next(
        (
            x for x in [
                "ADMIN",
                "NAME",
                "name",
                "SOVEREIGNT"
            ]
            if x in world.columns
        ),
        None
    )

    code_col = next(
        (
            x for x in [
                "ADM0_A3",
                "ISO_A3",
                "SOV_A3",
                "iso_a3"
            ]
            if x in world.columns
        ),
        None
    )

    if name_col is None or code_col is None:
        raise ValueError(
            "Required Natural Earth geography columns missing."
        )

    world = world[
        [name_col, code_col, "geometry"]
    ].rename(
        columns={
            name_col: "Map_Name",
            code_col: "ISO3"
        }
    )

    world = world[
        world.geometry.notna()
        & ~world.Map_Name.astype(str).str.contains(
            "Antarctica",
            case=False
        )
    ].copy()

    world = world.to_crs("EPSG:4326")

    return world


def get_country_positions(df, world):

    lookup = {
        str(code): geom
        for code, geom in zip(
            world.ISO3,
            world.geometry
        )
    }

    rows = []

    for country in sorted(df.Country.dropna().unique()):

        code = iso3(country)

        geom = lookup.get(code)

        if geom is None:

            rows.append(
                (
                    country,
                    code,
                    np.nan,
                    np.nan,
                    "UNMATCHED"
                )
            )

            continue

        if geom.geom_type == "MultiPolygon":
            geom = max(
                geom.geoms,
                key=lambda polygon: polygon.area
            )

        point = geom.representative_point()

        rows.append(
            (
                country,
                code,
                float(point.x),
                float(point.y),
                "MATCHED"
            )
        )

    positions = pd.DataFrame(
        rows,
        columns=[
            "Country",
            "ISO3",
            "Longitude",
            "Latitude",
            "Map_Status"
        ]
    )

    special = {
        "Singapore": (103.8198, 1.3521),
        "Hong Kong": (114.1694, 22.3193),
        "New Caledonia": (165.6180, -20.9043),
        "Taiwan": (120.9605, 23.6978),
        "France": (2.2137, 46.2276),
        "Norway": (8.4689, 60.4720),
        "Turkey": (35.2433, 38.9637)
    }

    for name, coordinates in special.items():

        mask = (
            (positions["Country"] == name)
            & (positions["Map_Status"] == "UNMATCHED")
        )

        if mask.any():

            positions.loc[
                mask,
                ["Longitude", "Latitude", "Map_Status"]
            ] = [
                coordinates[0],
                coordinates[1],
                "REFERENCE_POINT"
            ]

    return positions


def draw_world_background(ax, world, extent=None):

    world.plot(
        ax=ax,
        facecolor="#F2F5F7",
        edgecolor="#BCC6CE",
        linewidth=0.4,
        zorder=1
    )

    ax.set_xlim(-175, 190)
    ax.set_ylim(-58, 83)

    if extent is not None:

        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])

    ax.set_aspect("auto")
    ax.set_axis_off()


def draw_pie_bubbles(
    ax,
    points,
    sizefactor=1,
    minradius=0.9,
    maxradius=8
):

    for _, row in points.sort_values("N").iterrows():

        x = row.Longitude
        y = row.Latitude

        if not np.isfinite(x) or not np.isfinite(y):
            continue

        radius = (
            0.72 + 0.33 * np.sqrt(row.N)
        ) * sizefactor

        radius = np.clip(
            radius,
            minradius,
            maxradius
        )

        angle = 90.0

        for source in SOURCES:

            count = row[source]

            if count <= 0:
                continue

            sweep = 360.0 * count / row.N

            wedge = Wedge(
                (x, y),
                radius,
                angle,
                angle + sweep,
                facecolor=SOURCE_COLORS[source],
                edgecolor="white",
                linewidth=0.22,
                alpha=0.95,
                zorder=6
            )

            ax.add_patch(wedge)

            angle += sweep

        ax.add_patch(
            Circle(
                (x, y),
                radius,
                fill=False,
                edgecolor="#263744",
                linewidth=0.38,
                zorder=7
            )
        )


# ============================================================
# FIGURE 1 - GLOBAL WORLD MAP
# ============================================================

def figure_1(df):

    folder = "FIGURE_01_WORLD_MAP"

    output_folder = ROOT / folder
    output_folder.mkdir(parents=True, exist_ok=True)

    world = get_world_map()

    positions = get_country_positions(df, world)

    counts = pd.crosstab(
        df.Country,
        df.Source
    ).reindex(
        columns=SOURCES,
        fill_value=0
    )

    counts["N"] = counts.sum(axis=1)

    points = counts.reset_index().merge(
        positions,
        on="Country",
        how="left"
    )

    points.to_csv(
        output_folder / "FIG01_country_map_audit.csv",
        index=False
    )

    missing = points.loc[
        ~points.Map_Status.isin(
            ["MATCHED", "REFERENCE_POINT"]
        ),
        "Country"
    ].tolist()

    if missing:

        logging.warning(
            "Unmatched map locations: %s",
            missing
        )

        raise RuntimeError(
            "Some countries could not be mapped. "
            "Check FIG01_country_map_audit.csv."
        )

    # ---------------------------
    # MAIN GLOBAL MAP
    # ---------------------------

    fig = plt.figure(
        figsize=(22, 11.8),
        facecolor="white"
    )

    ax = fig.add_axes(
        [0.035, 0.12, 0.94, 0.73]
    )

    draw_world_background(ax, world)

    draw_pie_bubbles(
        ax,
        points,
        sizefactor=0.85,
        maxradius=8.5
    )

    fig.text(
        0.04,
        0.94,
        "Global distribution of Citrobacter genomes across One Health sources",
        fontsize=23,
        fontweight="bold"
    )

    fig.text(
        0.04,
        0.895,
        (
            f"{len(df):,} genomes | "
            f"{df.Country.nunique()} countries | "
            "Pie sectors represent One Health source composition"
        ),
        fontsize=14,
        color="#46505A"
    )

    legend_handles = [
        Patch(
            facecolor=SOURCE_COLORS[source],
            label=source
        )
        for source in SOURCES
    ]

    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.47, 0.045),
        ncol=4,
        frameon=False,
        fontsize=15
    )

    ax.text(
        0.99,
        0.02,
        (
            "Bubble size approximately reflects genome count.\n"
            "Overlapping symbols may occur in densely sampled regions."
        ),
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=11,
        color="#46505A"
    )

    save_figure(
        fig,
        folder,
        "FIG01_Global_Map_OneHealth_Pie_Bubbles"
    )

    # ---------------------------
    # EUROPE DETAIL MAP
    # ---------------------------

    fig2, ax2 = plt.subplots(
        figsize=(17, 13)
    )

    draw_world_background(
        ax2,
        world,
        extent=(-13, 38, 34, 72)
    )

    europe = points[
        points.Longitude.between(-13, 38)
        & points.Latitude.between(34, 72)
    ]

    draw_pie_bubbles(
        ax2,
        europe,
        sizefactor=0.26,
        minradius=0.25,
        maxradius=2.0
    )

    ax2.set_title(
        "Geographic detail: European Citrobacter genome collection",
        loc="left",
        pad=18,
        fontsize=22,
        fontweight="bold"
    )

    fig2.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.04),
        ncol=4,
        frameon=False,
        fontsize=14
    )

    save_figure(
        fig2,
        folder,
        "FIG01_Supplementary_Europe_Inset"
    )


# ============================================================
# FIGURE 2 - COUNTRY-WISE ONE HEALTH COMPOSITION
# ============================================================

def figure_2(df):

    folder = "FIGURE_02_COUNTRY_SOURCE_COMPOSITION"

    output_folder = ROOT / folder
    output_folder.mkdir(parents=True, exist_ok=True)

    table = pd.crosstab(
        df.Country,
        df.Source
    ).reindex(
        columns=SOURCES,
        fill_value=0
    )

    table["Total"] = table.sum(axis=1)

    table = table.sort_values(
        "Total",
        ascending=False
    )

    table.to_csv(
        output_folder / "FIG02_country_by_source_counts.csv"
    )

    selected = table.head(TOP_COUNTRIES).iloc[::-1]

    # ---------------------------
    # ABSOLUTE COUNTS
    # ---------------------------

    fig, ax = plt.subplots(
        figsize=(17, 13)
    )

    left = np.zeros(len(selected))

    for source in SOURCES:

        values = selected[source].values

        ax.barh(
            np.arange(len(selected)),
            values,
            left=left,
            color=SOURCE_COLORS[source],
            height=0.74,
            edgecolor="white",
            linewidth=0.7,
            label=source
        )

        left += values

    max_count = selected.Total.max()

    for i, total in enumerate(selected.Total):

        ax.text(
            total + max_count * 0.016,
            i,
            f"{total:,}",
            va="center",
            fontweight="bold",
            fontsize=12
        )

    ax.set_yticks(
        np.arange(len(selected)),
        labels=selected.index,
        fontsize=13
    )

    ax.set_xlim(
        0,
        max_count * 1.13
    )

    ax.set_xlabel(
        "Number of publicly available genomes",
        fontweight="bold"
    )

    ax.set_title(
        "Country-level distribution of Citrobacter genomes by One Health source",
        loc="left",
        fontsize=21,
        pad=16,
        fontweight="bold"
    )

    ax.grid(
        axis="x",
        alpha=0.16
    )

    ax.set_axisbelow(True)

    ax.legend(
        loc="lower right",
        ncol=2,
        frameon=False,
        fontsize=13
    )

    fig.subplots_adjust(
        left=0.22,
        right=0.96,
        top=0.92,
        bottom=0.08
    )

    save_figure(
        fig,
        folder,
        "FIG02_Country_OneHealth_Stacked_Counts"
    )

    # ---------------------------
    # PERCENTAGE COMPOSITION
    # ---------------------------

    percentages = (
        selected[SOURCES]
        .div(selected.Total, axis=0)
        * 100
    )

    fig, ax = plt.subplots(
        figsize=(17, 13)
    )

    left = np.zeros(len(selected))

    for source in SOURCES:

        values = percentages[source].values

        ax.barh(
            np.arange(len(selected)),
            values,
            left=left,
            color=SOURCE_COLORS[source],
            height=0.74,
            edgecolor="white",
            linewidth=0.7,
            label=source
        )

        left += values

    labels = [
        f"{country} (n={int(count)})"
        for country, count in zip(
            selected.index,
            selected.Total
        )
    ]

    ax.set_yticks(
        np.arange(len(selected)),
        labels=labels,
        fontsize=12
    )

    ax.set_xlim(0, 100)

    ax.set_xlabel(
        "Share of genomes within each country (%)",
        fontweight="bold"
    )

    ax.set_title(
        "Country-level One Health source composition",
        loc="left",
        fontsize=21,
        pad=16,
        fontweight="bold"
    )

    ax.legend(
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.09),
        frameon=False
    )

    ax.grid(
        axis="x",
        alpha=0.18
    )

    ax.set_axisbelow(True)

    fig.subplots_adjust(
        left=0.26,
        right=0.97,
        top=0.92,
        bottom=0.13
    )

    save_figure(
        fig,
        folder,
        "FIG02_Alternative_Country_OneHealth_Percentages"
    )


# ============================================================
# FIGURE 3 - SPECIES DISTRIBUTION
# ============================================================

def figure_3(df):

    folder = "FIGURE_03_SPECIES_DISTRIBUTION"

    output_folder = ROOT / folder
    output_folder.mkdir(parents=True, exist_ok=True)

    selected_species = (
        df.Species.value_counts()
        .head(TOP_SPECIES)
        .index.tolist()
    )

    selected_countries = (
        df.Country.value_counts()
        .head(TOP_COUNTRIES)
        .index.tolist()
    )

    species_palette = plt.get_cmap("tab20").colors

    species_colors = {
        species: species_palette[i]
        for i, species in enumerate(selected_species)
    }

    table = pd.crosstab(
        df.Species,
        df.Country
    )

    matrix = table.reindex(
        index=selected_species,
        columns=selected_countries,
        fill_value=0
    )

    matrix.to_csv(
        output_folder / "FIG03_species_by_country_counts.csv"
    )

    # ---------------------------
    # SPECIES BY COUNTRY BUBBLES
    # ---------------------------

    fig, ax = plt.subplots(
        figsize=(21, 12.5)
    )

    max_count = max(
        1,
        int(matrix.values.max())
    )

    for species_index, species in enumerate(selected_species):

        values = matrix.loc[species].values.astype(float)

        selected_mask = values > 0

        if not np.any(selected_mask):
            continue

        x = np.arange(
            len(selected_countries)
        )[selected_mask]

        y = np.full(
            len(x),
            species_index
        )

        sizes = (
            60
            + 1550
            * np.sqrt(values[selected_mask] / max_count)
        )

        ax.scatter(
            x,
            y,
            s=sizes,
            c=[species_colors[species]],
            alpha=0.88,
            edgecolor="white",
            linewidth=0.65,
            zorder=3
        )

        for xpos, count in zip(
            x,
            values[selected_mask]
        ):

            if count >= 5:

                ax.text(
                    xpos,
                    species_index,
                    str(int(count)),
                    ha="center",
                    va="center",
                    fontsize=9,
                    fontweight="bold",
                    color="#20242A",
                    zorder=4
                )

    ax.set_xticks(
        range(len(selected_countries)),
        selected_countries,
        rotation=48,
        ha="right",
        fontsize=12
    )

    ax.set_yticks(
        range(len(selected_species)),
        selected_species,
        fontsize=12,
        fontstyle="italic"
    )

    ax.set_ylim(
        len(selected_species) - 0.7,
        -0.7
    )

    ax.set_xlim(
        -0.7,
        len(selected_countries) - 0.3
    )

    ax.set_axisbelow(True)

    ax.grid(
        color="#E4EAF0",
        linewidth=0.7
    )

    ax.set_title(
        "Geographical distribution of major Citrobacter species",
        loc="left",
        fontsize=22,
        pad=17,
        fontweight="bold"
    )

    ax.text(
        0,
        1.015,
        (
            "Bubble size indicates genome count; colours distinguish species. "
            "Counts shown where n >= 5."
        ),
        transform=ax.transAxes,
        fontsize=12,
        color="#46505A"
    )

    for value in [10, 100, 500]:

        ax.scatter(
            [],
            [],
            s=60 + 1550 * np.sqrt(value / max_count),
            c="#8794A1",
            alpha=0.6,
            edgecolor="white",
            label=f"{value} genomes"
        )

    ax.legend(
        title="Bubble size",
        loc="upper left",
        bbox_to_anchor=(1.005, 1.005),
        frameon=False,
        labelspacing=2,
        fontsize=12
    )

    fig.subplots_adjust(
        left=0.19,
        right=0.85,
        bottom=0.22,
        top=0.88
    )

    save_figure(
        fig,
        folder,
        "FIG03_Species_by_Country_Bubble_Matrix"
    )

    # ---------------------------
    # SPECIES BY SOURCE ALTERNATIVE
    # ---------------------------

    cross = pd.crosstab(
        df.Species,
        df.Source
    ).reindex(
        index=selected_species,
        columns=SOURCES,
        fill_value=0
    )

    cross.to_csv(
        output_folder / "FIG03_species_by_source_counts.csv"
    )

    fig, ax = plt.subplots(
        figsize=(15, 12)
    )

    y = np.arange(len(cross))

    left = np.zeros(len(cross))

    for source in SOURCES:

        values = cross[source].values

        ax.barh(
            y,
            values,
            left=left,
            color=SOURCE_COLORS[source],
            height=0.72,
            edgecolor="white",
            label=source
        )

        left += values

    ax.set_yticks(
        y,
        cross.index,
        fontsize=13,
        fontstyle="italic"
    )

    ax.invert_yaxis()

    ax.set_xlabel(
        "Number of genomes",
        fontweight="bold"
    )

    ax.set_title(
        "Major Citrobacter species across One Health sources",
        fontsize=21,
        loc="left",
        fontweight="bold",
        pad=18
    )

    ax.legend(
        frameon=False,
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.12)
    )

    ax.grid(
        axis="x",
        alpha=0.15
    )

    ax.set_axisbelow(True)

    fig.subplots_adjust(
        left=0.27,
        right=0.97,
        top=0.91,
        bottom=0.15
    )

    save_figure(
        fig,
        folder,
        "FIG03_Alternative_Species_by_Source"
    )


# ============================================================
# FIGURE 4 - TEMPORAL DISTRIBUTION
# ============================================================

def figure_4(df):

    folder = "FIGURE_04_TEMPORAL_TRENDS"

    output_folder = ROOT / folder
    output_folder.mkdir(parents=True, exist_ok=True)

    dated = df.dropna(
        subset=["Year"]
    ).copy()

    dated["Year"] = dated.Year.astype(int)

    if len(dated) == 0:
        raise ValueError(
            "No valid collection years found."
        )

    table = pd.crosstab(
        dated.Year,
        dated.Source
    ).reindex(
        columns=SOURCES,
        fill_value=0
    )

    years = np.arange(
        int(table.index.min()),
        int(table.index.max()) + 1
    )

    table = table.reindex(
        years,
        fill_value=0
    )

    table.index.name = "Collection_Year"

    table.to_csv(
        output_folder / "FIG04_year_source_counts.csv"
    )

    # ---------------------------
    # SOURCE-WISE TEMPORAL LINES
    # ---------------------------

    fig, ax = plt.subplots(
        figsize=(20, 10)
    )

    for source in SOURCES:

        ax.plot(
            years,
            table[source].values,
            color=SOURCE_COLORS[source],
            linewidth=3.2,
            marker="o",
            markersize=4.5,
            label=source
        )

    ax.set_title(
        "Temporal distribution of sampled Citrobacter genomes by One Health source",
        fontsize=22,
        fontweight="bold",
        loc="left",
        pad=20
    )

    ax.set_xlabel(
        "Year of sample collection",
        fontweight="bold"
    )

    ax.set_ylabel(
        "Number of available genomes",
        fontweight="bold"
    )

    ax.set_xlim(
        years.min(),
        years.max()
    )

    ax.grid(
        axis="y",
        alpha=0.17
    )

    ax.legend(
        frameon=False,
        ncol=4,
        fontsize=15,
        loc="upper left"
    )

    ax.xaxis.set_major_locator(
        MaxNLocator(
            nbins=12,
            integer=True
        )
    )

    fig.subplots_adjust(
        left=0.09,
        right=0.98,
        top=0.88,
        bottom=0.13
    )

    save_figure(
        fig,
        folder,
        "FIG04_Yearly_Source_Counts"
    )

    # ---------------------------
    # SPECIES-WISE TEMPORAL AREA PLOT
    # ---------------------------

    top_species = (
        df.Species.value_counts()
        .head(5)
        .index.tolist()
    )

    dated["Species_group"] = np.where(
        dated.Species.isin(top_species),
        dated.Species,
        "Other Citrobacter"
    )

    species_year = pd.crosstab(
        dated.Year,
        dated.Species_group
    ).reindex(
        years,
        fill_value=0
    )

    species_order = (
        top_species
        + ["Other Citrobacter"]
    )

    species_year = species_year.reindex(
        columns=species_order,
        fill_value=0
    )

    species_year.index.name = "Collection_Year"

    species_year.to_csv(
        output_folder / "FIG04_year_species_counts.csv"
    )

    fig, ax = plt.subplots(
        figsize=(20, 10)
    )

    palette = [
        "#0072B2",
        "#009E73",
        "#E69F00",
        "#D55E00",
        "#56B4E9",
        "#A4A4A4"
    ]

    ax.stackplot(
        years,
        [
            species_year[species].values
            for species in species_order
        ],
        labels=species_order,
        colors=palette,
        alpha=0.9
    )

    ax.set_title(
        "Temporal composition of major Citrobacter species",
        fontsize=22,
        fontweight="bold",
        loc="left",
        pad=20
    )

    ax.set_xlabel(
        "Year of sample collection",
        fontweight="bold"
    )

    ax.set_ylabel(
        "Number of available genomes",
        fontweight="bold"
    )

    ax.set_xlim(
        years.min(),
        years.max()
    )

    ax.grid(
        axis="y",
        alpha=0.15
    )

    ax.xaxis.set_major_locator(
        MaxNLocator(
            nbins=12,
            integer=True
        )
    )

    ax.legend(
        loc="upper left",
        frameon=False,
        ncol=2,
        fontsize=12
    )

    fig.subplots_adjust(
        left=0.09,
        right=0.98,
        top=0.88,
        bottom=0.13
    )

    save_figure(
        fig,
        folder,
        "FIG04_Alternative_Yearly_Species_Stackplot"
    )


# ============================================================
# MAIN EXECUTION
# ============================================================

def main():

    setup()

    logging.info("=" * 72)
    logging.info("CITROBACTER - ALL FOUR MAIN FIGURES")
    logging.info("=" * 72)

    logging.info("Input: %s", MASTER)
    logging.info("Output: %s", ROOT)

    if not MASTER.exists():
        raise FileNotFoundError(
            f"Master workbook not found: {MASTER}"
        )

    df = load_master()

    # Save independent data audit

    with pd.ExcelWriter(
        ROOT / "FIGURES_01_TO_04_DATA_AUDIT.xlsx"
    ) as writer:

        df[
            [
                "Assembly_Accession",
                "Country",
                "Species",
                "Source",
                "Year"
            ]
        ].to_excel(
            writer,
            sheet_name="Included_Genomes",
            index=False
        )

        df.Source.value_counts().rename(
            "Genomes"
        ).to_excel(
            writer,
            sheet_name="Sources"
        )

        df.Country.value_counts().rename(
            "Genomes"
        ).to_excel(
            writer,
            sheet_name="Countries"
        )

        df.Species.value_counts().rename(
            "Genomes"
        ).to_excel(
            writer,
            sheet_name="Species"
        )

    # Run all four figure sets

    logging.info("\nFIGURE 1: GLOBAL WORLD MAP")
    figure_1(df)

    logging.info("\nFIGURE 2: COUNTRY-SOURCE COMPOSITION")
    figure_2(df)

    logging.info("\nFIGURE 3: SPECIES DISTRIBUTION")
    figure_3(df)

    logging.info("\nFIGURE 4: TEMPORAL DISTRIBUTION")
    figure_4(df)

    logging.info("\n" + "=" * 72)
    logging.info("ALL FOUR FIGURE GROUPS COMPLETED")
    logging.info("=" * 72)

    logging.info(
        "Public genome counts represent sampling availability, "
        "not clinical incidence or population prevalence."
    )


if __name__ == "__main__":
    main()
