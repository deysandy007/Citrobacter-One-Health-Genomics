
#!/usr/bin/env python3

from pathlib import Path
from urllib.request import Request, urlopen
import warnings
import logging
import sys

import numpy as np
import pandas as pd
import geopandas as gpd
import pycountry
import country_converter as coco

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.colors import to_rgb, to_hex
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from adjustText import adjust_text

warnings.filterwarnings("ignore", category=FutureWarning)

# ============================================================
# PATHS
# ============================================================

MASTER = Path(
    r"D:\Citrobacter\CITROBACTER_COMPACT_SUPPLEMENTARY"
    r"\Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

ROOT = Path(
    r"D:\Citrobacter\CITROBACTER_ONE_HEALTH_MAIN_FIGURES"
    r"\FIGURE_01_CONTINENT_REDESIGN"
)

MAP_CACHE = ROOT / "NATURAL_EARTH_CACHE"

DPI = 600

# ============================================================
# COLOURS
# ============================================================

# Distinct continent hues
CONTINENT_COLORS = {
    "Africa": "#D58B32",
    "Asia": "#C34E5C",
    "Europe": "#3667AC",
    "North America": "#079E91",
    "South America": "#8064B0",
    "Oceania": "#AE6F35"
}

# Consistent source palette
SOURCE_COLORS = {
    "Human": "#E69F00",
    "Animal": "#56B4E9",
    "Environment": "#009E73",
    "Food": "#7F858D"
}

SOURCES = [
    "Human",
    "Animal",
    "Environment",
    "Food"
]

CONTINENTS = [
    "Africa",
    "Asia",
    "Europe",
    "North America",
    "South America",
    "Oceania"
]

COUNTRY_ALIASES = {
    "USA": "United States",
    "United States of America": "United States",
    "UK": "United Kingdom",
    "Czech Republic": "Czechia",
    "Russian Federation": "Russia",
    "Viet Nam": "Vietnam",
    "Republic of Korea": "South Korea",
    "Korea, Republic of": "South Korea"
}

ISO_OVERRIDES = {
    "Turkey": "TUR",
    "Taiwan": "TWN",
    "Hong Kong": "HKG",
    "South Korea": "KOR",
    "Russia": "RUS",
    "Czechia": "CZE",
    "Kosovo": "XKX"
}

# Label the 15 countries with the highest counts
TOP_COUNTRY_LABELS = 15

NATURAL_EARTH_URL = (
    "https://raw.githubusercontent.com/"
    "nvkelso/natural-earth-vector/master/geojson/"
    "ne_50m_admin_0_countries.geojson"
)

# ============================================================
# SETTINGS
# ============================================================

def setup():

    ROOT.mkdir(parents=True, exist_ok=True)
    MAP_CACHE.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(
                ROOT / "FIG01_CONTINENT_RUN.log",
                mode="w",
                encoding="utf-8"
            )
        ]
    )

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 13,
        "axes.titlesize": 19,
        "axes.labelsize": 14,
        "xtick.labelsize": 12,
        "ytick.labelsize": 12,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "savefig.facecolor": "white"
    })


def save(fig, filename):

    path = ROOT / filename

    fig.savefig(
        path,
        dpi=DPI,
        bbox_inches="tight",
        facecolor="white",
        pil_kwargs={
            "quality": 94,
            "subsampling": 0
        }
    )

    plt.close(fig)

    logging.info("SAVED: %s", path)


# ============================================================
# DATA PROCESSING
# ============================================================

def get_iso(name):

    if name in ISO_OVERRIDES:
        return ISO_OVERRIDES[name]

    try:
        return pycountry.countries.lookup(name).alpha_3
    except LookupError:
        return None


def load_data():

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

    included = (
        df["FINAL_INCLUDE"]
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "yes", "1"])
    )

    df = df.loc[included].copy()

    if df.Assembly_Accession.duplicated().any():
        raise RuntimeError(
            "Duplicate assembly accessions detected."
        )

    df["Country"] = (
        df.Final_Country
        .astype("string")
        .str.strip()
        .replace(COUNTRY_ALIASES)
    )

    df["Source"] = (
        df.Final_One_Health_Source
        .astype("string")
        .str.strip()
    )

    df["Species"] = (
        df.Species
        .fillna("Citrobacter unassigned")
        .astype(str)
    )

    if not df.Source.isin(SOURCES).all():
        raise RuntimeError(
            "Unexpected source categories present."
        )

    if df.Country.isna().any():
        raise RuntimeError(
            "Some genomes lack country information."
        )

    df["ISO3"] = df.Country.map(get_iso)

    if df.ISO3.isna().any():

        missing = sorted(
            df.loc[df.ISO3.isna(), "Country"].unique()
        )

        raise RuntimeError(
            f"Countries requiring ISO mapping: {missing}"
        )

    country_table = df[["Country", "ISO3"]].drop_duplicates().copy()
    continent_lookup = {code: continent for continent, codes in {'Africa': 'NGA ZAF GHA EGY KEN SLE TZA RWA SEN AGO', 'Asia': 'CHN BGD IND JPN MYS PHL TWN TUR ISR LBN THA PAK KOR SGP IRQ SAU KAZ JOR HKG GEO', 'Europe': 'DEU FRA POL GBR CZE ESP BEL CHE ITA IRL NLD BGR AUT PRT DNK UKR GRC SVK SRB SWE FIN HUN NOR RUS', 'North America': 'USA CAN MEX CRI', 'South America': 'BRA COL ARG CHL BOL PER ECU', 'Oceania': 'AUS NCL NZL'}.items() for code in codes.split()}
    country_table["Continent"] = country_table["ISO3"].map(continent_lookup)

    # Explicit corrections for ambiguous territories
    continent_overrides = {
        "TWN": "Asia",
        "HKG": "Asia",
        "XKX": "Europe"
    }

    for code, continent in continent_overrides.items():

        country_table.loc[
            country_table.ISO3 == code,
            "Continent"
        ] = continent

    unmapped = country_table[
        ~country_table.Continent.isin(CONTINENTS)
    ]

    if len(unmapped):

        raise RuntimeError(
            "Unresolved continent assignments:\n"
            + unmapped.to_string(index=False)
        )

    df = df.merge(
        country_table,
        on=["Country", "ISO3"],
        how="left",
        validate="many_to_one"
    )

    logging.info("Total included genomes: %d", len(df))
    logging.info("Countries: %d", df.Country.nunique())
    logging.info("Continents: %d", df.Continent.nunique())
    logging.info("Species labels: %d", df.Species.nunique())

    return df, country_table


# ============================================================
# NATURAL EARTH WORLD MAP
# ============================================================

def load_world():

    path = MAP_CACHE / "ne_50m_countries.geojson"

    if not path.exists():

        logging.info("Downloading Natural Earth boundaries...")

        request = Request(
            NATURAL_EARTH_URL,
            headers={"User-Agent": "Mozilla/5.0"}
        )

        with urlopen(request, timeout=90) as response:
            data = response.read()

        if len(data) < 100000:
            raise RuntimeError("Incomplete geography download.")

        path.write_bytes(data)

    world = gpd.read_file(path)

    if "CONTINENT" not in world.columns:
        raise RuntimeError(
            "Natural Earth CONTINENT field not available."
        )

    if "ADM0_A3" not in world.columns:
        raise RuntimeError(
            "Natural Earth ADM0_A3 field not available."
        )

    world = world[
        world.geometry.notna()
        & (world.CONTINENT != "Antarctica")
    ].copy()

    world = world.to_crs("EPSG:4326")

    world["ISO3"] = world["ADM0_A3"].astype(str)

    return world


# ============================================================
# COLOUR GRADIENT
# ============================================================

def blend_with_white(hex_color, amount):

    base = np.array(to_rgb(hex_color))

    white = np.ones(3)

    color = (
        white * (1 - amount)
        + base * amount
    )

    return to_hex(color)


def count_to_colour(continent, count, max_count):

    base = CONTINENT_COLORS[continent]

    if count <= 0:
        return blend_with_white(base, 0.10)

    intensity = np.log1p(count) / np.log1p(max_count)

    # Light-to-dark within each continent
    strength = 0.30 + 0.70 * intensity

    return blend_with_white(base, strength)


# ============================================================
# PANEL 1A: GLOBAL COUNTRY GRADIENT MAP
# ============================================================

def make_global_map(df, world):

    country_counts = (
        df.groupby(
            ["ISO3", "Country", "Continent"],
            as_index=False
        )
        .size()
        .rename(columns={"size": "Genomes"})
    )

    world = world.merge(
        country_counts[["ISO3", "Genomes"]],
        on="ISO3",
        how="left",
        validate="many_to_one"
    )

    world["Genomes"] = world.Genomes.fillna(0)

    max_count = int(country_counts.Genomes.max())

    world["Map_Color"] = world.apply(
        lambda r: count_to_colour(
            r.CONTINENT,
            r.Genomes,
            max_count
        )
        if r.CONTINENT in CONTINENTS
        else "#E9EDF1",
        axis=1
    )

    fig = plt.figure(figsize=(23, 14))

    ax = fig.add_axes(
        [0.035, 0.14, 0.93, 0.72]
    )

    # Background ocean
    ax.set_facecolor("#EDF5F9")

    world.plot(
        ax=ax,
        color=world.Map_Color,
        edgecolor="#AEB8C1",
        linewidth=0.34,
        zorder=2
    )

    ax.set_xlim(-172, 190)
    ax.set_ylim(-58, 84)
    ax.set_aspect("auto")
    ax.set_axis_off()

    # Continent labels
    labels = {
        "NORTH AMERICA": (-108, 57),
        "SOUTH AMERICA": (-61, -19),
        "EUROPE": (16, 57),
        "AFRICA": (17, 0),
        "ASIA": (92, 55),
        "OCEANIA": (138, -30)
    }

    for label, (x, y) in labels.items():

        ax.text(
            x,
            y,
            label,
            fontsize=15,
            fontweight="bold",
            color="#34404B",
            alpha=0.65,
            ha="center",
            zorder=4
        )

    # Representative points for top-country labels
    positions = []

    top = country_counts.sort_values(
        "Genomes",
        ascending=False
    ).head(TOP_COUNTRY_LABELS)

    # Fixed positions keep major labels readable
    offsets = {
        "CHN": (12, -12),
        "DEU": (23, 20),
        "USA": (-28, -24),
        "FRA": (-37, -26),
        "POL": (31, -16),
        "CZE": (28, -38),
        "GBR": (-37, 19),
        "CAN": (-28, 24),
        "BGD": (24, -22),
        "ESP": (-37, -22),
        "BEL": (-42, 1),
        "CHE": (-38, -40),
        "ITA": (19, -32),
        "AUS": (25, 20),
        "IND": (-30, -25)
    }

    for _, row in top.iterrows():

        selected = world[world.ISO3 == row.ISO3]

        if selected.empty:
            logging.warning(
                "Country not matched to Natural Earth: %s",
                row.Country
            )
            continue

        geom = selected.geometry.iloc[0]

        if geom.geom_type == "MultiPolygon":
            geom = max(
                geom.geoms,
                key=lambda g: g.area
            )

        point = geom.representative_point()

        x, y = point.x, point.y

        offset = offsets.get(
            row.ISO3,
            (12, 12)
        )

        ax.plot(
            x,
            y,
            "o",
            markersize=3.3,
            color="#172B3A",
            zorder=6
        )

        annotation = ax.annotate(
            f"{row.Country}\n(n={row.Genomes:,})",
            xy=(x, y),
            xytext=offset,
            textcoords="offset points",
            fontsize=9.5,
            fontweight="bold",
            color="#172B3A",
            ha="left" if offset[0] >= 0 else "right",
            va="center",
            arrowprops={
                "arrowstyle": "-",
                "color": "#596673",
                "lw": 0.65
            },
            zorder=8
        )

        positions.append(annotation)

    # Title outside the map
    fig.text(
        0.045,
        0.955,
        "Global geographical distribution of Citrobacter genomes",
        fontsize=24,
        fontweight="bold",
        color="#182B3A"
    )

    fig.text(
        0.045,
        0.915,
        (
            f"{len(df):,} genomes | "
            f"{df.Country.nunique()} countries | "
            "Countries shaded by genome availability"
        ),
        fontsize=14,
        color="#506070"
    )

    legend_handles = [
        Patch(
            facecolor=CONTINENT_COLORS[c],
            edgecolor="none",
            label=c
        )
        for c in CONTINENTS
    ]

    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.50, 0.075),
        ncol=6,
        frameon=False,
        fontsize=13
    )

    fig.text(
        0.5,
        0.035,
        (
            "Lighter shades indicate fewer available genomes; "
            "darker shades indicate larger genome collections "
            "within each continent."
        ),
        ha="center",
        fontsize=12,
        color="#506070"
    )

    save(
        fig,
        "FIG01A_Global_Continent_Gradient_Country_Labels_600DPI.jpg"
    )

    return country_counts


# ============================================================
# PANEL 1B: CONTINENT-WISE ONE HEALTH COMPOSITION
# ============================================================

def make_continent_composition(df):

    counts = pd.crosstab(
        df.Continent,
        df.Source
    ).reindex(
        index=CONTINENTS,
        columns=SOURCES,
        fill_value=0
    )

    counts["Total"] = counts.sum(axis=1)

    counts = counts[
        counts.Total > 0
    ].sort_values(
        "Total",
        ascending=True
    )

    pct = counts[SOURCES].div(
        counts.Total,
        axis=0
    ) * 100

    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(21, 11),
        gridspec_kw={
            "width_ratios": [1.35, 1.0],
            "wspace": 0.27
        }
    )

    y = np.arange(len(counts))

    # -----------------------------
    # Absolute genome counts
    # -----------------------------

    left = np.zeros(len(counts))

    for source in SOURCES:

        values = counts[source].values

        ax1.barh(
            y,
            values,
            left=left,
            color=SOURCE_COLORS[source],
            height=0.64,
            edgecolor="white",
            linewidth=0.8,
            label=source
        )

        left += values

    for i, total in enumerate(counts.Total):

        ax1.text(
            total + counts.Total.max() * 0.02,
            i,
            f"{total:,}",
            va="center",
            fontsize=13,
            fontweight="bold"
        )

    ax1.set_yticks(
        y,
        labels=counts.index,
        fontsize=14,
        fontweight="bold"
    )

    ax1.set_xlim(
        0,
        counts.Total.max() * 1.18
    )

    ax1.set_xlabel(
        "Number of genomes",
        fontweight="bold"
    )

    ax1.set_title(
        "A  Genome counts by continent",
        loc="left",
        fontweight="bold",
        pad=17
    )

    # -----------------------------
    # Percentage composition
    # -----------------------------

    left = np.zeros(len(counts))

    for source in SOURCES:

        values = pct[source].values

        ax2.barh(
            y,
            values,
            left=left,
            color=SOURCE_COLORS[source],
            height=0.64,
            edgecolor="white",
            linewidth=0.8
        )

        for i, value in enumerate(values):

            if value >= 9:

                ax2.text(
                    left[i] + value / 2,
                    i,
                    f"{value:.1f}%",
                    ha="center",
                    va="center",
                    fontsize=11,
                    fontweight="bold",
                    color="#20252A"
                )

        left += values

    ax2.set_yticks(
        y,
        labels=[""] * len(counts)
    )

    ax2.set_xlim(0, 100)

    ax2.set_xlabel(
        "Within-continent source composition (%)",
        fontweight="bold"
    )

    ax2.set_title(
        "B  One Health source proportions",
        loc="left",
        fontweight="bold",
        pad=17
    )

    for ax in [ax1, ax2]:
        ax.set_axisbelow(True)
        ax.grid(
            axis="x",
            alpha=0.13
        )
        ax.xaxis.set_major_locator(
            MaxNLocator(nbins=6)
        )

    fig.suptitle(
        "Continent-wise One Health composition of Citrobacter genomes",
        x=0.07,
        y=0.97,
        ha="left",
        fontsize=23,
        fontweight="bold"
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
        bbox_to_anchor=(0.5, 0.04),
        ncol=4,
        frameon=False,
        fontsize=15
    )

    fig.subplots_adjust(
        left=0.15,
        right=0.97,
        top=0.86,
        bottom=0.16
    )

    save(
        fig,
        "FIG01B_Continent_OneHealth_Counts_Percentages_600DPI.jpg"
    )

    return counts, pct


# ============================================================
# PANEL 1C: CONTINENT-WISE SPECIES HEATMAP
# ============================================================

def make_continent_species(df):

    top_species = (
        df.Species.value_counts()
        .head(15)
        .index.tolist()
    )

    matrix = pd.crosstab(
        df.Species,
        df.Continent
    ).reindex(
        index=top_species,
        columns=CONTINENTS,
        fill_value=0
    )

    matrix = matrix.loc[
        :,
        matrix.sum(axis=0) > 0
    ]

    values = np.log10(matrix.values + 1)

    fig, ax = plt.subplots(
        figsize=(16, 12)
    )

    image = ax.imshow(
        values,
        cmap="YlGnBu",
        aspect="auto"
    )

    ax.set_xticks(
        np.arange(matrix.shape[1]),
        labels=matrix.columns,
        fontsize=13,
        fontweight="bold"
    )

    ax.set_yticks(
        np.arange(matrix.shape[0]),
        labels=matrix.index,
        fontsize=12,
        fontstyle="italic"
    )

    for i in range(matrix.shape[0]):

        for j in range(matrix.shape[1]):

            number = int(matrix.iloc[i, j])

            colour = (
                "white"
                if values[i, j] >= 1.4
                else "#15202B"
            )

            ax.text(
                j,
                i,
                str(number),
                ha="center",
                va="center",
                fontsize=11,
                fontweight="bold",
                color=colour
            )

    cb = fig.colorbar(
        image,
        ax=ax,
        fraction=0.035,
        pad=0.025
    )

    cb.set_label(
        "log10(genome count + 1)",
        fontsize=13
    )

    ax.set_title(
        "Continental distribution of major Citrobacter species",
        loc="left",
        fontsize=22,
        fontweight="bold",
        pad=19
    )

    fig.subplots_adjust(
        left=0.26,
        right=0.91,
        bottom=0.13,
        top=0.89
    )

    save(
        fig,
        "FIG01C_Continent_Species_Heatmap_600DPI.jpg"
    )

    return matrix


# ============================================================
# DATA AUDIT
# ============================================================

def save_audit(
    df,
    countries,
    country_counts,
    continent_counts,
    continent_pct,
    species_matrix
):

    with pd.ExcelWriter(
        ROOT / "FIG01_CONTINENT_DATA_AUDIT.xlsx",
        engine="openpyxl"
    ) as writer:

        countries.to_excel(
            writer,
            sheet_name="Country_Continent_Mapping",
            index=False
        )

        country_counts.to_excel(
            writer,
            sheet_name="Country_Genome_Counts",
            index=False
        )

        continent_counts.to_excel(
            writer,
            sheet_name="Continent_Source_Counts"
        )

        continent_pct.to_excel(
            writer,
            sheet_name="Continent_Source_Percent"
        )

        species_matrix.to_excel(
            writer,
            sheet_name="Continent_Species_Counts"
        )

        df[
            [
                "Assembly_Accession",
                "Country",
                "ISO3",
                "Continent",
                "Species",
                "Source"
            ]
        ].to_excel(
            writer,
            sheet_name="Per_Genome_Audit",
            index=False
        )


# ============================================================
# MAIN
# ============================================================

def main():

    setup()

    logging.info("=" * 70)
    logging.info("CITROBACTER FIGURE 1 - CONTINENT REDESIGN")
    logging.info("=" * 70)

    if not MASTER.exists():

        raise FileNotFoundError(
            f"Master workbook not found: {MASTER}"
        )

    df, country_table = load_data()

    logging.info("Preparing world map...")

    world = load_world()

    logging.info("Producing Figure 1A...")
    country_counts = make_global_map(df, world)

    logging.info("Producing Figure 1B...")
    continent_counts, continent_pct = (
        make_continent_composition(df)
    )

    logging.info("Producing Figure 1C...")
    species_matrix = make_continent_species(df)

    logging.info("Saving audit workbook...")

    save_audit(
        df,
        country_table,
        country_counts,
        continent_counts,
        continent_pct,
        species_matrix
    )

    logging.info("=" * 70)
    logging.info("ALL CONTINENT FIGURES COMPLETED")
    logging.info("Output directory: %s", ROOT)
    logging.info("=" * 70)


if __name__ == "__main__":
    main()
