
#!/usr/bin/env python3

from pathlib import Path
from itertools import combinations
import re
import logging
import sys

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib.patches import Circle, Wedge, Patch
from scipy.stats import kruskal, mannwhitneyu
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
    r"\FIGURE_02_FINAL_STATISTICAL"
)

DPI = 600
MIN_N = 10

SOURCES = ["Human", "Animal", "Environment"]
ALL_SOURCES = SOURCES + ["Food"]

COLORS = {
    "Human": "#D99400",
    "Animal": "#309ECF",
    "Environment": "#008C76",
    "Food": "#858991"
}

FAMILIES = [
    "NDM", "KPC", "OXA-48-like", "VIM", "IMP",
    "CTX-M", "CMY", "DHA", "qnrB", "qnrS"
]

CARB = FAMILIES[:5]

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


# ============================================================
# OUTPUT / STYLE
# ============================================================

def folder(name):
    p = ROOT / name
    p.mkdir(parents=True, exist_ok=True)
    return p


def configure():

    ROOT.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(
                ROOT / "FIGURE_02_FINAL_RUN.log",
                mode="w",
                encoding="utf-8"
            )
        ],
        force=True
    )

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "axes.labelsize": 13,
        "axes.titlesize": 17,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "pdf.fonttype": 42,
        "figure.facecolor": "white",
        "savefig.facecolor": "white"
    })


def save(fig, directory, stem):

    jpg = directory / (stem + "_600DPI.jpg")
    pdf = directory / (stem + ".pdf")

    fig.savefig(
        jpg,
        dpi=DPI,
        facecolor="white",
        bbox_inches="tight",
        pil_kwargs={
            "quality": 93,
            "subsampling": 0
        }
    )

    fig.savefig(
        pdf,
        facecolor="white",
        bbox_inches="tight"
    )

    plt.close(fig)

    logging.info("SAVED: %s", jpg)


def short_species(name):
    return str(name).replace("Citrobacter ", "C. ")


def p_label(p):
    if p < 0.0001:
        return f"{p:.2e}"
    return f"{p:.4f}"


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


# ============================================================
# LOAD MASTER WORKBOOK
# ============================================================

def load():

    main = pd.read_excel(
        MASTER,
        sheet_name="FINAL_INTEGRATED_MASTER",
        usecols=[
            "Assembly_Accession",
            "Species",
            "Final_One_Health_Source",
            "FINAL_INCLUDE",
            "AMR_Unique_Gene_Count",
            "BioProject",
            "Final_Country"
        ]
    )

    included = (
        main["FINAL_INCLUDE"].astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "yes", "1"])
    )

    df = main.loc[included].copy()

    if df.Assembly_Accession.duplicated().any():
        raise ValueError("Duplicate assembly accessions.")

    df["Species"] = (
        df.Species.fillna("Citrobacter sp.")
        .astype(str)
    )

    df["Source"] = (
        df.Final_One_Health_Source
        .astype(str)
        .str.strip()
    )

    if not df.Source.isin(ALL_SOURCES).all():
        raise ValueError("Unexpected source category.")

    df["AMR_Count"] = pd.to_numeric(
        df.AMR_Unique_Gene_Count,
        errors="raise"
    )

    if df.AMR_Count.isna().any():
        raise ValueError("Missing AMR gene count.")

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
        detections.Type.astype(str)
        .str.upper().eq("AMR")
        &
        detections.Assembly_Accession.isin(
            df.Assembly_Accession
        )
    ].copy()

    detections["Gene"] = (
        detections["Element symbol"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    for family, pattern in PATTERNS.items():

        accessions = set(
            detections.loc[
                detections.Gene.str.contains(
                    pattern,
                    regex=True,
                    case=False
                ),
                "Assembly_Accession"
            ]
        )

        df[family] = (
            df.Assembly_Accession
            .isin(accessions)
            .astype(int)
        )

    logging.info("Included genomes: %d", len(df))

    return df


# ============================================================
# SPECIES ELIGIBILITY
# ============================================================

def eligible_species(df):

    counts = pd.crosstab(
        df.Species,
        df.Source
    ).reindex(
        columns=ALL_SOURCES,
        fill_value=0
    )

    counts["Eligible_Groups"] = (
        counts[SOURCES] >= MIN_N
    ).sum(axis=1)

    counts.to_csv(
        folder("00_DATA_AUDIT") /
        "SPECIES_SOURCE_COUNTS.csv"
    )

    selected = counts[
        counts.Eligible_Groups >= 2
    ].copy()

    selected["Total"] = (
        selected[ALL_SOURCES].sum(axis=1)
    )

    return selected.sort_values(
        "Total",
        ascending=False
    ).index.tolist()


# ============================================================
# FIGURE 2A — PIE-BUBBLE MATRIX
# ============================================================

def figure_2a(df):

    out = folder("FIGURE_2A_PIE_BUBBLE")

    species = (
        df.Species.value_counts()
        .head(12)
        .index.tolist()
    )

    records = []

    for sp in species:

        sub = df[df.Species == sp]
        n = len(sub)

        for family in FAMILIES:

            pos = sub[sub[family] == 1]
            k = len(pos)

            row = {
                "Species": sp,
                "Family": family,
                "N": n,
                "K": k,
                "Percent": 100*k/n
            }

            for source in ALL_SOURCES:
                row[source] = int(
                    pos.Source.eq(source).sum()
                )

            records.append(row)

    table = pd.DataFrame(records)

    table.to_csv(
        out / "FIG2A_COUNTS.csv",
        index=False
    )

    fig, ax = plt.subplots(figsize=(21, 17))

    dx, dy = 1.6, 1.4

    for i, sp in enumerate(species):

        for j, family in enumerate(FAMILIES):

            row = table[
                (table.Species == sp)
                & (table.Family == family)
            ].iloc[0]

            x, y = j*dx, i*dy

            k = int(row.K)
            pct = float(row.Percent)

            if k:

                radius = max(
                    0.055,
                    0.36*np.sqrt(pct/100)
                )

                start = 90

                for source in ALL_SOURCES:

                    count = int(row[source])

                    if count == 0:
                        continue

                    sweep = 360*count/k

                    ax.add_patch(
                        Wedge(
                            (x, y),
                            radius,
                            start,
                            start+sweep,
                            facecolor=COLORS[source],
                            edgecolor="white",
                            linewidth=0.4
                        )
                    )

                    start += sweep

                ax.add_patch(
                    Circle(
                        (x, y),
                        radius,
                        fill=False,
                        edgecolor="#233A46",
                        linewidth=0.7
                    )
                )

            else:
                ax.plot(
                    x, y,
                    marker=".",
                    color="#CFD6DA",
                    markersize=5
                )

            ax.text(
                x, y+0.47,
                f"{k}/{int(row.N)}",
                ha="center",
                fontsize=9
            )

            ax.text(
                x, y+0.70,
                f"{pct:.1f}%",
                ha="center",
                fontsize=9,
                fontweight="bold"
            )

    ax.set_aspect("equal")

    ax.set_xticks(
        np.arange(len(FAMILIES))*dx,
        FAMILIES,
        fontweight="bold"
    )

    ax.set_yticks(
        np.arange(len(species))*dy,
        [short_species(sp) for sp in species],
        fontstyle="italic"
    )

    ax.xaxis.tick_top()

    ax.set_xlim(
        -0.75,
        (len(FAMILIES)-1)*dx+0.75
    )

    ax.set_ylim(
        (len(species)-1)*dy+1,
        -0.75
    )

    ax.tick_params(
        axis="both",
        length=0,
        pad=12
    )

    for spine in ax.spines.values():
        spine.set_visible(False)

    ax.set_title(
        "A  Species-specific clinical AMR gene families",
        loc="left",
        fontweight="bold",
        fontsize=21,
        pad=25
    )

    fig.legend(
        handles=[
            Patch(
                facecolor=COLORS[s],
                label=s
            )
            for s in ALL_SOURCES
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.085),
        ncol=4,
        frameon=False,
        fontsize=13
    )

    fig.subplots_adjust(
        left=0.16,
        right=0.97,
        top=0.89,
        bottom=0.16
    )

    save(fig, out, "FIG2A_Pie_Bubble_Final")


# ============================================================
# FIGURE 2B — CARBAPENEMASE MATRIX
# ============================================================

def figure_2b(df, species):

    out = folder("FIGURE_2B_CARBAPENEMASE")

    rows = []

    for sp in species:

        for source in SOURCES:

            sub = df[
                (df.Species == sp)
                & (df.Source == source)
            ]

            n = len(sub)

            for family in CARB:

                k = int(sub[family].sum())

                rows.append({
                    "Species": sp,
                    "Source": source,
                    "Family": family,
                    "N": n,
                    "K": k,
                    "Percent": (
                        100*k/n if n else np.nan
                    )
                })

    table = pd.DataFrame(rows)

    table.to_csv(
        out / "FIG2B_COUNTS.csv",
        index=False
    )

    fig, ax = plt.subplots(figsize=(19, 16))

    yticks, labels = [], []

    row_y = 0.0

    for sp in species:

        for source in SOURCES:

            n = int(
                (
                    (df.Species == sp)
                    & (df.Source == source)
                ).sum()
            )

            yticks.append(row_y)

            labels.append(
                f"{short_species(sp)} | "
                f"{source} (n={n})"
            )

            for j, family in enumerate(CARB):

                row = table[
                    (table.Species == sp)
                    & (table.Source == source)
                    & (table.Family == family)
                ].iloc[0]

                x = j*1.65

                if n < MIN_N:

                    ax.text(
                        x, row_y,
                        "n<10",
                        ha="center",
                        fontsize=10,
                        color="#9BA6AC"
                    )

                elif row.K > 0:

                    ax.scatter(
                        x,
                        row_y,
                        s=90+1000*row.Percent/100,
                        color=COLORS[source],
                        edgecolor="#203A47",
                        linewidth=0.7
                    )

                    ax.text(
                        x,
                        row_y+0.34,
                        f"{int(row.K)}/{n}",
                        ha="center",
                        fontsize=9.2
                    )

                    ax.text(
                        x,
                        row_y+0.57,
                        f"{row.Percent:.1f}%",
                        ha="center",
                        fontsize=9.2,
                        fontweight="bold"
                    )

                else:

                    ax.plot(
                        x,
                        row_y,
                        marker=".",
                        color="#C5CDD2"
                    )

            row_y += 1.65

        row_y += 0.55

    ax.set_yticks(
        yticks,
        labels,
        fontsize=10.5
    )

    ax.set_xticks(
        np.arange(len(CARB))*1.65,
        CARB,
        fontweight="bold"
    )

    ax.xaxis.tick_top()

    ax.set_xlim(
        -0.8,
        (len(CARB)-1)*1.65+0.8
    )

    ax.set_ylim(
        row_y+0.2,
        -0.8
    )

    ax.tick_params(
        axis="both",
        length=0,
        pad=12
    )

    for spine in ax.spines.values():
        spine.set_visible(False)

    ax.set_title(
        "B  Carbapenemase detection by species and source",
        loc="left",
        fontsize=21,
        fontweight="bold",
        pad=25
    )

    fig.subplots_adjust(
        left=0.30,
        right=0.98,
        top=0.90,
        bottom=0.07
    )

    save(fig, out, "FIG2B_Carbapenemase_Final")


# ============================================================
# FIGURE 2C — STATISTICS
# ============================================================

def statistical_analysis(df, species):

    tests = []
    summaries = []

    for sp in species:

        sub = df[df.Species == sp]

        groups = {}

        for source in SOURCES:

            values = sub.loc[
                sub.Source == source,
                "AMR_Count"
            ].to_numpy(float)

            if len(values):

                summaries.append({
                    "Species": sp,
                    "Source": source,
                    "N": len(values),
                    "Mean": values.mean(),
                    "Median": np.median(values),
                    "Q1": np.quantile(values, 0.25),
                    "Q3": np.quantile(values, 0.75),
                    "SD": (
                        np.std(values, ddof=1)
                        if len(values)>1
                        else np.nan
                    )
                })

            if len(values) >= MIN_N:
                groups[source] = values

        if len(groups) == 3:
            H, p_kw = kruskal(*groups.values())
        else:
            H, p_kw = np.nan, np.nan

        for first, second in combinations(
            groups.keys(), 2
        ):

            x = groups[first]
            y = groups[second]

            U, p = mannwhitneyu(
                x,
                y,
                alternative="two-sided",
                method="asymptotic"
            )

            effect = (
                2*U/(len(x)*len(y))-1
            )

            tests.append({
                "Species": sp,
                "Group_A": first,
                "Group_B": second,
                "N_A": len(x),
                "N_B": len(y),
                "U": U,
                "P_raw": p,
                "Rank_Biserial": effect,
                "Kruskal_H": H,
                "Kruskal_P": p_kw
            })

    stats = pd.DataFrame(tests)

    if stats.empty:
        raise RuntimeError(
            "No eligible statistical comparisons."
        )

    # BH adjustment across all eligible comparisons.
    stats["P_BH"] = multipletests(
        stats.P_raw,
        method="fdr_bh"
    )[1]

    stats["Significance"] = (
        stats.P_BH.apply(significance)
    )

    return stats, pd.DataFrame(summaries)


# ============================================================
# VIOLIN WITH EXACT ADJUSTED P VALUES
# ============================================================

def draw_violin(ax, df, species, stats):

    sub = df[df.Species == species]

    available = [
        s for s in SOURCES
        if sub.Source.eq(s).sum() >= MIN_N
    ]

    datasets = [
        sub.loc[
            sub.Source == s,
            "AMR_Count"
        ].to_numpy(float)
        for s in available
    ]

    x_positions = np.arange(
        1, len(available)+1
    )

    violins = ax.violinplot(
        datasets,
        positions=x_positions,
        widths=0.68,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        bw_method=0.28
    )

    rng = np.random.default_rng(20261107)

    for body, x, source, values in zip(
        violins["bodies"],
        x_positions,
        available,
        datasets
    ):

        body.set_facecolor(COLORS[source])
        body.set_alpha(0.76)
        body.set_edgecolor(COLORS[source])
        body.set_linewidth(1.4)

        # Individual genomes, faint but visible.
        jitter = rng.uniform(
            -0.18,
            0.18,
            len(values)
        )

        ax.scatter(
            x+jitter,
            values,
            s=8,
            alpha=0.12,
            color=COLORS[source],
            edgecolors="none",
            rasterized=True
        )

        median = np.median(values)
        q1 = np.quantile(values, 0.25)
        q3 = np.quantile(values, 0.75)

        # IQR interval
        ax.plot(
            [x, x],
            [q1, q3],
            color="#152D3B",
            linewidth=3.5,
            solid_capstyle="round",
            zorder=5
        )

        # Median marker
        ax.plot(
            [x-0.15, x+0.15],
            [median, median],
            color="#152D3B",
            linewidth=2.5,
            zorder=6
        )

        ax.scatter(
            x,
            median,
            s=24,
            facecolor="white",
            edgecolor="#152D3B",
            zorder=7
        )

    # ========================================================
    # EXACT BH-ADJUSTED P VALUES
    # ========================================================

    relevant = stats[
        stats.Species == species
    ].copy()

    entries = []

    for _, row in relevant.iterrows():

        a = available.index(row.Group_A)+1
        b = available.index(row.Group_B)+1

        entries.append(
            (
                abs(b-a),
                a,
                b,
                row
            )
        )

    entries.sort(
        key=lambda item: (item[0], item[1])
    )

    maximum = max(
        float(v.max()) for v in datasets
    )

    minimum = min(
        float(v.min()) for v in datasets
    )

    spread = max(
        6,
        maximum-minimum
    )

    step = max(
        2.2,
        spread*0.14
    )

    start = maximum + step*0.65

    for index, (_, a, b, row) in enumerate(entries):

        y = start + index*step

        colour = (
            "#B33E45"
            if row.P_BH < 0.05
            else "#647482"
        )

        ax.plot(
            [a, a, b, b],
            [
                y,
                y+step*0.13,
                y+step*0.13,
                y
            ],
            color=colour,
            linewidth=1.3,
            clip_on=False
        )

        q_text = p_label(row.P_BH)

        ax.text(
            (a+b)/2,
            y+step*0.22,
            f"q={q_text}  {row.Significance}",
            ha="center",
            va="bottom",
            fontsize=10.3,
            fontweight="bold",
            color=colour
        )

    top = (
        start
        + len(entries)*step
        + step*0.7
    )

    ax.set_ylim(
        min(0, minimum-0.6),
        top
    )

    ax.set_xlim(
        0.45,
        len(available)+0.55
    )

    # ========================================================
    # SAMPLE SIZE + MEDIAN + IQR UNDER EACH SOURCE
    # ========================================================

    ticklabels = []

    for source, values in zip(
        available,
        datasets
    ):

        median = np.median(values)
        q1 = np.quantile(values, 0.25)
        q3 = np.quantile(values, 0.75)

        ticklabels.append(
            f"{source} (n={len(values):,})\n"
            f"Median {median:g} "
            f"[{q1:g}-{q3:g}]"
        )

    ax.set_xticks(
        x_positions,
        ticklabels,
        fontsize=10.5
    )

    ax.set_ylabel(
        "Distinct AMR gene symbols per genome",
        fontsize=12
    )

    ax.set_title(
        short_species(species),
        loc="left",
        fontsize=17,
        fontstyle="italic",
        fontweight="bold",
        pad=17
    )

    ax.tick_params(
        axis="x",
        length=0,
        pad=14
    )

    ax.tick_params(
        axis="y",
        length=4,
        pad=7
    )

    ax.grid(False)

    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


# ============================================================
# FIGURE 2C — COMBINED AND INDIVIDUAL
# ============================================================

def figure_2c(df, species):

    out = folder("FIGURE_2C_FINAL_VIOLIN_STATISTICS")

    stats, summary = statistical_analysis(
        df, species
    )

    stats.to_csv(
        out / "FIG2C_BH_ADJUSTED_P_VALUES.csv",
        index=False
    )

    summary.to_csv(
        out / "FIG2C_MEAN_MEDIAN_IQR.csv",
        index=False
    )

    df[
        [
            "Assembly_Accession",
            "Species",
            "Source",
            "BioProject",
            "Final_Country",
            "AMR_Count"
        ]
    ].to_csv(
        out / "FIG2C_RAW_GENOME_VALUES.csv",
        index=False
    )

    logging.info(
        "Pairwise statistics:\n%s",
        stats.to_string(index=False)
    )

    # ========================================================
    # COMBINED FIGURE
    # ========================================================

    nrows = int(
        np.ceil(len(species)/2)
    )

    fig, axes = plt.subplots(
        nrows,
        2,
        figsize=(24, 10*nrows),
        facecolor="white"
    )

    axes = np.asarray(axes).ravel()

    for ax, sp in zip(
        axes,
        species
    ):

        draw_violin(
            ax,
            df,
            sp,
            stats
        )

    for ax in axes[len(species):]:
        ax.axis("off")

    fig.suptitle(
        "C  Species-stratified AMR annotation burden "
        "across One Health sources",
        x=0.065,
        y=0.99,
        ha="left",
        fontsize=23,
        fontweight="bold"
    )

    fig.text(
        0.5,
        0.018,
        "Median [Q1-Q3] shown below each group. "
        "Two-sided Mann-Whitney U tests; "
        "BH correction across all eligible comparisons. "
        "q = BH-adjusted p-value.",
        ha="center",
        fontsize=11
    )

    fig.subplots_adjust(
        left=0.10,
        right=0.98,
        top=0.93,
        bottom=0.08,
        wspace=0.30,
        hspace=0.60
    )

    save(
        fig,
        out,
        "FIG2C_Combined_Violin_Exact_BH"
    )

    # ========================================================
    # INDIVIDUAL SPECIES FIGURES
    # ========================================================

    individual = out / "INDIVIDUAL_SPECIES"
    individual.mkdir(exist_ok=True)

    for sp in species:

        fig, ax = plt.subplots(
            figsize=(12, 10),
            facecolor="white"
        )

        draw_violin(
            ax,
            df,
            sp,
            stats
        )

        fig.text(
            0.5,
            0.025,
            "Median [Q1-Q3]. "
            "Two-sided Mann-Whitney U; BH-adjusted q.",
            ha="center",
            fontsize=10.5
        )

        fig.subplots_adjust(
            left=0.15,
            right=0.97,
            top=0.90,
            bottom=0.18
        )

        safe = re.sub(
            r"[^A-Za-z0-9]+",
            "_",
            sp
        )

        save(
            fig,
            individual,
            f"FIG2C_{safe}_Violin_Exact_BH"
        )


# ============================================================
# MAIN
# ============================================================

def main():

    configure()

    if not MASTER.exists():
        raise FileNotFoundError(str(MASTER))

    logging.info("="*70)
    logging.info("CITROBACTER FIGURE 2 FINAL STATISTICAL")
    logging.info("="*70)

    df = load()

    species = eligible_species(df)

    logging.info(
        "Statistically eligible species: %s",
        species
    )

    logging.info("Generating Figure 2A...")
    figure_2a(df)

    logging.info("Generating Figure 2B...")
    figure_2b(df, species)

    logging.info("Generating Figure 2C...")
    figure_2c(df, species)

    logging.info("ALL PANELS COMPLETED")
    logging.info("Output: %s", ROOT)


if __name__ == "__main__":
    main()
