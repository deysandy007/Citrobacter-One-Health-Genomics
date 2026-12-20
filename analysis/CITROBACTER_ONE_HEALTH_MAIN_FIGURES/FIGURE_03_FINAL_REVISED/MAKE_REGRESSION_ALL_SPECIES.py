
#!/usr/bin/env python3

from pathlib import Path
import re
import warnings

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests


# ============================================================
# PATHS AND CONFIGURATION
# ============================================================

MASTER = Path(
    r"D:\Citrobacter\CITROBACTER_COMPACT_SUPPLEMENTARY"
    r"\Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

OUT = Path(
    r"D:\Citrobacter\CITROBACTER_ONE_HEALTH_MAIN_FIGURES"
    r"\FIGURE_03_REGRESSION_PUBLICATION_FINAL"
)

MIN_N = 10
DPI = 600

COLORS = [
    "#007F79", "#D18A00", "#267EB0",
    "#C45237", "#537C98", "#4E9466",
    "#BC7030", "#278E9B", "#A14D41",
    "#537B45", "#356B91", "#A27B35"
]

DARK = "#203744"
GREY = "#84949E"
RED = "#B3383E"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12,
    "axes.labelsize": 12,
    "axes.titlesize": 15,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "pdf.fonttype": 42,
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})


# ============================================================
# GENERAL UTILITIES
# ============================================================

def folder(name):
    p = OUT / name
    p.mkdir(parents=True, exist_ok=True)
    return p


def save(fig, name, subfolder):

    dest = folder(subfolder)

    jpg = dest / (name + "_600DPI.jpg")
    pdf = dest / (name + ".pdf")

    fig.savefig(
        jpg,
        dpi=DPI,
        facecolor="white",
        pil_kwargs={
            "quality": 92,
            "subsampling": 0
        }
    )

    fig.savefig(
        pdf,
        facecolor="white"
    )

    plt.close(fig)

    print("SAVED:", jpg, flush=True)


def species_label(name):
    return str(name).replace(
        "Citrobacter ", "C. "
    )


def safe_name(name):
    return re.sub(
        r"[^A-Za-z0-9]+",
        "_",
        str(name)
    )


def fmt_p(p):

    if not np.isfinite(p):
        return "NA"

    if p < 0.0001:
        return f"{p:.2e}"

    return f"{p:.4f}"


def sig(q):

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
# LOAD DATA AND RECONSTRUCT PADLOC SYSTEM COUNTS
# ============================================================

def load_data():

    df = pd.read_excel(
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
            "BioProject"
        ]
    )

    included = (
        df["FINAL_INCLUDE"]
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "yes", "1"])
    )

    df = df.loc[included].copy()

    df = df.rename(columns={
        "Final_One_Health_Source": "Source",
        "AMR_Unique_Gene_Count": "AMR",
        "Genome_Length": "Genome_bp"
    })

    df["Species"] = (
        df["Species"]
        .fillna("Citrobacter sp.")
        .astype(str)
    )

    df["Source"] = (
        df["Source"]
        .fillna("Unknown")
        .astype(str)
        .str.strip()
    )

    df["AMR"] = pd.to_numeric(
        df["AMR"],
        errors="coerce"
    )

    df["Genome_bp"] = pd.to_numeric(
        df["Genome_bp"],
        errors="coerce"
    )

    if df["Assembly_Accession"].duplicated().any():
        raise RuntimeError(
            "Duplicate assembly accessions."
        )

    pad = pd.read_excel(
        MASTER,
        sheet_name="PADLOC_ALL_DETECTIONS",
        usecols=[
            "Assembly_Accession",
            "seqid",
            "system.number",
            "system"
        ]
    )

    pad = pad[
        pad["Assembly_Accession"].isin(
            df["Assembly_Accession"]
        )
    ].copy()

    pad["system"] = (
        pad["system"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    # One system can contain several component genes.
    loci = (
        pad[pad["system"].ne("")]
        .drop_duplicates([
            "Assembly_Accession",
            "seqid",
            "system.number",
            "system"
        ])
    )

    all_counts = (
        loci.groupby("Assembly_Accession")
        .size()
    )

    reconstructed = (
        df["Assembly_Accession"]
        .map(all_counts)
        .fillna(0)
        .to_numpy()
    )

    recorded = pd.to_numeric(
        df["PADLOC_Defense_System_Count"],
        errors="raise"
    ).to_numpy()

    if not np.array_equal(
        reconstructed,
        recorded
    ):
        raise RuntimeError(
            "PADLOC reconstructed counts disagree "
            "with the workbook."
        )

    # Primary analysis excludes candidate PDC families.
    non_pdc = loci[
        ~loci["system"].str.startswith(
            "PDC-", na=False
        )
    ]

    defense_counts = (
        non_pdc.groupby("Assembly_Accession")
        .size()
    )

    df["Defense"] = (
        df["Assembly_Accession"]
        .map(defense_counts)
        .fillna(0)
        .astype(int)
    )

    df["PDC"] = (
        df["PADLOC_Defense_System_Count"]
        - df["Defense"]
    )

    print("Total included genomes:", len(df))
    print("Species labels:", df["Species"].nunique())

    return df


# ============================================================
# FIT POISSON REGRESSIONS
# ============================================================

def run_regressions(df):

    results = []
    predictions = {}
    model_inputs = {}

    species_order = (
        df["Species"]
        .value_counts()
        .index.tolist()
    )

    for species in species_order:

        subset = df[
            df["Species"].eq(species)
        ].dropna(
            subset=[
                "AMR",
                "Defense",
                "Genome_bp"
            ]
        ).copy()

        subset = subset[
            subset["Genome_bp"] > 0
        ]

        n = len(subset)

        if n < MIN_N:
            continue

        if (
            subset["AMR"].nunique() < 2
            or subset["Defense"].nunique() < 2
        ):
            print(
                "Insufficient variation:",
                species
            )
            continue

        # ----------------------------------------------------
        # MODEL DESIGN
        # ----------------------------------------------------

        X = pd.DataFrame(
            {
                "AMR": subset["AMR"].astype(float)
            },
            index=subset.index
        )

        # Include available source covariates
        # in adequately sized models.
        if n >= 25:

            source_counts = (
                subset["Source"].value_counts()
            )

            eligible = [
                source
                for source in [
                    "Human",
                    "Animal",
                    "Environment",
                    "Food"
                ]
                if source_counts.get(source, 0) >= MIN_N
            ]

            if len(eligible) >= 2:

                # Choose the largest source as reference.
                reference = max(
                    eligible,
                    key=lambda s: source_counts[s]
                )

                for source in eligible:

                    if source == reference:
                        continue

                    X["Source_" + source] = (
                        subset["Source"].eq(source)
                        .astype(float)
                    )

        X = sm.add_constant(
            X,
            has_constant="add"
        )

        y = subset["Defense"].astype(float)

        # Number of defense systems per megabase,
        # retaining an integer count response.
        offset = np.log(
            subset["Genome_bp"].astype(float)/1e6
        )

        try:

            model = sm.GLM(
                y,
                X,
                family=sm.families.Poisson(),
                offset=offset
            )

            fit = model.fit(
                cov_type="HC3",
                maxiter=200
            )

            beta = float(fit.params["AMR"])
            se = float(fit.bse["AMR"])
            p = float(fit.pvalues["AMR"])

            rr = float(np.exp(beta))

            ci_low = float(
                np.exp(beta-1.96*se)
            )

            ci_high = float(
                np.exp(beta+1.96*se)
            )

            # Model deviance explained.
            # This is a pseudo-R2, NOT ordinary R2.
            null_dev = float(fit.null_deviance)
            residual_dev = float(fit.deviance)

            r2_dev = (
                1-residual_dev/null_dev
                if null_dev > 0
                else np.nan
            )

            dispersion = float(
                fit.pearson_chi2 /
                max(fit.df_resid, 1)
            )

            results.append({
                "Species": species,
                "N": n,
                "AMR_Beta": beta,
                "AMR_SE_HC3": se,
                "Rate_Ratio": rr,
                "RR_Lower95": ci_low,
                "RR_Upper95": ci_high,
                "P_raw": p,
                "R2_Deviance": r2_dev,
                "Residual_Deviance": residual_dev,
                "Null_Deviance": null_dev,
                "Pearson_Dispersion": dispersion,
                "Source_Covariates": (
                    ", ".join(
                        c for c in X.columns
                        if c.startswith("Source_")
                    )
                    or "None"
                )
            })

            # ------------------------------------------------
            # FITTED CURVES
            # ------------------------------------------------

            x_values = np.linspace(
                subset["AMR"].min(),
                subset["AMR"].max(),
                120
            )

            prediction_X = pd.DataFrame(
                0.0,
                index=range(len(x_values)),
                columns=X.columns
            )

            prediction_X["const"] = 1.0
            prediction_X["AMR"] = x_values

            median_genome_bp = float(
                subset["Genome_bp"].median()
            )

            pred_offset = np.full(
                len(x_values),
                np.log(median_genome_bp/1e6)
            )

            frame = fit.get_prediction(
                prediction_X,
                offset=pred_offset
            ).summary_frame(alpha=0.05)

            predictions[species] = {
                "x": x_values,
                "mean": frame["mean"].to_numpy(),
                "lower": frame["mean_ci_lower"].to_numpy(),
                "upper": frame["mean_ci_upper"].to_numpy(),
                "median_genome_bp": median_genome_bp
            }

            model_inputs[species] = subset.copy()

            print(
                "FITTED:",
                species,
                "| n =", n,
                "| RR =", round(rr, 4),
                "| p =", p,
                flush=True
            )

        except Exception as exc:

            print(
                "MODEL FAILED:",
                species,
                str(exc),
                flush=True
            )

    stats = pd.DataFrame(results)

    if stats.empty:
        raise RuntimeError(
            "No regression models were fitted."
        )

    stats["P_BH"] = multipletests(
        stats["P_raw"],
        method="fdr_bh"
    )[1]

    stats["Significance"] = (
        stats["P_BH"].map(sig)
    )

    stats.to_csv(
        folder("00_REGRESSION_STATISTICS")
        / "ALL_SPECIES_POISSON_REGRESSION.csv",
        index=False
    )

    return stats, predictions, model_inputs


# ============================================================
# FIGURE 3E — FOREST PLOT
# ============================================================

def make_forest(stats):

    data = stats.copy()

    n = len(data)
    positions = np.arange(n)

    fig = plt.figure(
        figsize=(18, max(10, n*0.80+3)),
        facecolor="white"
    )

    # Three separate axes: species names, forest,
    # numerical statistics. No shared tick removal.
    ax = fig.add_axes([
        0.28, 0.15, 0.31, 0.72
    ])

    right = fig.add_axes([
        0.61, 0.15, 0.36, 0.72
    ])

    right.set_xlim(0, 1)
    right.set_ylim(n-0.5, -0.5)
    right.axis("off")

    for i, row in enumerate(data.itertuples()):

        color = (
            "#008B83"
            if row.P_BH < 0.05
            else GREY
        )

        ax.plot(
            [row.RR_Lower95, row.RR_Upper95],
            [i, i],
            color=color,
            linewidth=2.7,
            solid_capstyle="round"
        )

        ax.scatter(
            row.Rate_Ratio,
            i,
            s=83,
            color=color,
            edgecolor="white",
            linewidth=0.7,
            zorder=5
        )

        # Numerical annotation columns.
        right.text(
            0.02,
            i,
            f"{row.Rate_Ratio:.3f} "
            f"[{row.RR_Lower95:.3f},"
            f" {row.RR_Upper95:.3f}]",
            ha="left",
            va="center",
            fontsize=10
        )

        right.text(
            0.56,
            i,
            fmt_p(row.P_BH),
            ha="left",
            va="center",
            fontsize=10,
            color=(
                RED if row.P_BH < 0.05
                else DARK
            )
        )

        right.text(
            0.85,
            i,
            f"{row.R2_Deviance:.3f}",
            ha="left",
            va="center",
            fontsize=10
        )

    ax.axvline(
        1,
        linestyle="--",
        linewidth=1,
        color="#70808A"
    )

    ax.set_xscale("log")

    low = float(data["RR_Lower95"].min())
    high = float(data["RR_Upper95"].max())

    margin = max(
        abs(np.log(low)),
        abs(np.log(high)),
        0.03
    ) * 1.2

    ax.set_xlim(
        np.exp(-margin),
        np.exp(margin)
    )

    ax.set_ylim(n-0.5, -0.5)

    ax.set_yticks(
        positions
    )

    ax.set_yticklabels(
        [
            f"{species_label(row.Species)} "
            f"(n={row.N})"
            for row in data.itertuples()
        ],
        fontsize=11
    )

    ax.tick_params(
        axis="y",
        length=0,
        pad=10
    )

    ax.set_xlabel(
        "Rate ratio per additional AMR annotation",
        fontsize=12,
        labelpad=12
    )

    ax.xaxis.set_major_locator(
        MaxNLocator(nbins=5)
    )

    # Label the separate numeric columns.
    right.text(
        0.02, 1.025,
        "RR [95% CI]",
        transform=right.transAxes,
        fontsize=11,
        fontweight="bold"
    )

    right.text(
        0.56, 1.025,
        "BH q",
        transform=right.transAxes,
        fontsize=11,
        fontweight="bold"
    )

    right.text(
        0.85, 1.025,
        "R²dev",
        transform=right.transAxes,
        fontsize=11,
        fontweight="bold"
    )

    fig.text(
        0.05,
        0.95,
        "E",
        fontsize=25,
        fontweight="bold"
    )

    fig.text(
        0.085,
        0.95,
        "Species-specific AMR–antiphage defense regression",
        fontsize=19,
        fontweight="bold"
    )

    fig.text(
        0.5,
        0.045,
        "Poisson GLM with genome-length offset; "
        "95% HC3 confidence intervals; "
        "Benjamini–Hochberg adjustment.",
        ha="center",
        fontsize=10.5
    )

    save(
        fig,
        "FIG3E_ALL_SPECIES_REGRESSION_FOREST",
        "FIGURE_3E_FOREST"
    )


# ============================================================
# ONE REGRESSION SUBPLOT
# ============================================================

def draw_regression(
    ax,
    species,
    data,
    predictions,
    result,
    color,
    compact=False
):

    x = data["AMR"].to_numpy(float)
    y = data["Defense"].to_numpy(float)

    # Reproducible visual jitter only.
    # Original unjittered data were used for modeling.
    rng = np.random.default_rng(20261107)

    xj = x + rng.uniform(
        -0.16, 0.16, len(x)
    )

    yj = y + rng.uniform(
        -0.16, 0.16, len(y)
    )

    ax.scatter(
        xj, yj,
        s=11 if compact else 20,
        color=color,
        alpha=0.26,
        edgecolors="none",
        rasterized=True
    )

    ax.fill_between(
        predictions["x"],
        predictions["lower"],
        predictions["upper"],
        color=color,
        alpha=0.19
    )

    ax.plot(
        predictions["x"],
        predictions["mean"],
        color=color,
        linewidth=2.5 if compact else 3
    )

    ax.set_xlim(left=max(0, x.min()-1))

    ax.set_ylim(
        bottom=max(0, y.min()-2)
    )

    ax.grid(False)

    ax.tick_params(
        labelsize=9 if compact else 11
    )

    ax.xaxis.set_major_locator(
        MaxNLocator(nbins=5, integer=True)
    )

    ax.yaxis.set_major_locator(
        MaxNLocator(nbins=5, integer=True)
    )

    ax.set_title(
        species_label(species),
        loc="left",
        fontsize=12 if compact else 19,
        fontweight="bold",
        fontstyle="italic",
        pad=10 if compact else 15
    )

    label_text = (
        f"n={int(result.N)}   "
        f"RR={result.Rate_Ratio:.3f}\n"
        f"q={fmt_p(result.P_BH)}   "
        f"R²dev={result.R2_Deviance:.3f}"
    )

    # Statistics occupy a fixed annotation area
    # above the fitted data, avoiding point overlap.
    ax.text(
        0.98,
        0.98,
        label_text,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8.8 if compact else 11,
        color=(
            RED if result.P_BH < 0.05
            else DARK
        ),
        bbox={
            "boxstyle": "round,pad=0.4",
            "facecolor": "white",
            "edgecolor": "none",
            "alpha": 0.94
        }
    )


# ============================================================
# FIGURE 3F — ALL 12 SPECIES SMALL MULTIPLES
# ============================================================

def make_all_regressions(
    stats,
    predictions,
    model_inputs
):

    n = len(stats)

    ncols = 3
    nrows = int(np.ceil(n/ncols))

    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(21, 6.1*nrows),
        facecolor="white"
    )

    axes = np.asarray(axes).ravel()

    for i, row in enumerate(stats.itertuples()):

        species = row.Species
        color = COLORS[i % len(COLORS)]

        draw_regression(
            axes[i],
            species,
            model_inputs[species],
            predictions[species],
            row,
            color,
            compact=True
        )

        axes[i].set_xlabel(
            "AMR annotations / genome",
            fontsize=10
        )

        axes[i].set_ylabel(
            "Predicted defense systems",
            fontsize=10
        )

    for ax in axes[n:]:
        ax.axis("off")

    fig.suptitle(
        "F  Species-specific fitted AMR–defense regression models",
        fontsize=22,
        fontweight="bold",
        x=0.06,
        y=0.99,
        ha="left"
    )

    fig.text(
        0.5,
        0.022,
        "Points: individual genomes (jittered for visibility); "
        "solid curves: fitted Poisson means; "
        "bands: 95% confidence intervals. "
        "q: BH-adjusted p-value; "
        "R²dev: deviance-explained pseudo-R².",
        ha="center",
        fontsize=11
    )

    fig.subplots_adjust(
        left=0.075,
        right=0.985,
        top=0.945,
        bottom=0.075,
        wspace=0.30,
        hspace=0.40
    )

    save(
        fig,
        "FIG3F_ALL_12_SPECIES_REGRESSION",
        "FIGURE_3F_ALL_SPECIES_4x3"
    )


# ============================================================
# SEPARATE FULL-SIZE REGRESSION PER SPECIES
# ============================================================

def make_individual_regressions(
    stats,
    predictions,
    model_inputs
):

    for i, row in enumerate(stats.itertuples()):

        species = row.Species
        color = COLORS[i % len(COLORS)]

        fig, ax = plt.subplots(
            figsize=(11.5, 9)
        )

        draw_regression(
            ax,
            species,
            model_inputs[species],
            predictions[species],
            row,
            color,
            compact=False
        )

        ax.set_xlabel(
            "Distinct AMR gene-symbol annotations per genome",
            fontsize=13
        )

        ax.set_ylabel(
            "Predicted non-PDC defense-system instances",
            fontsize=13
        )

        fig.text(
            0.5,
            0.04,
            "Poisson GLM, genome-length offset; "
            "95% confidence band; "
            "BH-adjusted p-value.",
            ha="center",
            fontsize=11
        )

        fig.subplots_adjust(
            left=0.14,
            right=0.96,
            top=0.91,
            bottom=0.16
        )

        save(
            fig,
            "FIG3F_INDIVIDUAL_SPECIES",
            "FIG3F_" + safe_name(species)
        )


# ============================================================
# MAIN
# ============================================================

def main():

    OUT.mkdir(parents=True, exist_ok=True)

    if not MASTER.exists():
        raise FileNotFoundError(
            f"Master workbook missing: {MASTER}"
        )

    print("="*70)
    print("CITROBACTER — COMPLETE REGRESSION REANALYSIS")
    print("="*70)

    df = load_data()

    stats, predictions, model_inputs = run_regressions(df)

    print("\nEligible species fitted:", len(stats))
    print(
        "BH-significant:",
        int((stats["P_BH"] < 0.05).sum())
    )

    print("\nFull model statistics:")
    print(
        stats[
            [
                "Species",
                "N",
                "Rate_Ratio",
                "P_BH",
                "R2_Deviance"
            ]
        ].to_string(index=False)
    )

    print("\nCreating Figure 3E...")
    make_forest(stats)

    print("\nCreating Figure 3F...")
    make_all_regressions(
        stats,
        predictions,
        model_inputs
    )

    print("\nCreating individual species regressions...")
    make_individual_regressions(
        stats,
        predictions,
        model_inputs
    )

    print("\n" + "="*70)
    print("ALL REGRESSION FIGURES GENERATED")
    print("Output:", OUT)
    print("="*70)


if __name__ == "__main__":
    main()
