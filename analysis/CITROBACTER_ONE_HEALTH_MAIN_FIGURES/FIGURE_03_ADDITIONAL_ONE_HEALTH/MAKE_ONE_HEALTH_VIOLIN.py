
from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

MASTER = Path(
    r"D:\Citrobacter\CITROBACTER_COMPACT_SUPPLEMENTARY"
    r"\Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

OUT = Path(
    r"D:\Citrobacter\CITROBACTER_ONE_HEALTH_MAIN_FIGURES"
    r"\FIGURE_03_ADDITIONAL_ONE_HEALTH"
)
OUT.mkdir(parents=True, exist_ok=True)

MIN_N = 10
SOURCES = ["Human", "Animal", "Environment"]

COLORS = {
    "Human": "#D99806",
    "Animal": "#289BCE",
    "Environment": "#008F78"
}

# Read included genomes
df = pd.read_excel(
    MASTER,
    sheet_name="FINAL_INTEGRATED_MASTER",
    usecols=[
        "Assembly_Accession",
        "Species",
        "Final_One_Health_Source",
        "FINAL_INCLUDE",
        "PADLOC_Defense_System_Count"
    ]
)

df = df[
    df["FINAL_INCLUDE"].astype(str)
    .str.strip().str.lower()
    .isin(["true", "1", "yes"])
].copy()

df["Source"] = df["Final_One_Health_Source"]

# Reconstruct predicted defense-system instances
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
    pad["Assembly_Accession"].isin(df["Assembly_Accession"])
].copy()

pad["system"] = pad["system"].fillna("").astype(str).str.strip()

loci = (
    pad[pad["system"].ne("")]
    .drop_duplicates([
        "Assembly_Accession",
        "seqid",
        "system.number",
        "system"
    ])
)

all_counts = loci.groupby("Assembly_Accession").size()

expected = pd.to_numeric(
    df["PADLOC_Defense_System_Count"]
)

observed = (
    df["Assembly_Accession"]
    .map(all_counts).fillna(0)
)

if not np.array_equal(
    observed.to_numpy(),
    expected.to_numpy()
):
    raise RuntimeError("PADLOC count audit failed.")

# Primary figure: non-PDC systems
non_pdc = (
    loci[
        ~loci["system"].str.startswith("PDC-", na=False)
    ]
    .groupby("Assembly_Accession")
    .size()
)

df["Defense"] = (
    df["Assembly_Accession"]
    .map(non_pdc).fillna(0).astype(int)
)

ct = pd.crosstab(
    df["Species"], df["Source"]
).reindex(columns=SOURCES, fill_value=0)

species = ct[
    (ct >= MIN_N).sum(axis=1) >= 2
].index.tolist()

species.sort(
    key=lambda s: -(df["Species"] == s).sum()
)

# Statistics
results = []
summaries = []

for sp in species:
    sub = df[df["Species"] == sp]

    groups = {
        s: sub.loc[sub["Source"] == s, "Defense"].to_numpy()
        for s in SOURCES
        if (sub["Source"] == s).sum() >= MIN_N
    }

    for s, values in groups.items():
        summaries.append({
            "Species": sp,
            "Source": s,
            "N": len(values),
            "Mean": np.mean(values),
            "Median": np.median(values),
            "Q1": np.percentile(values, 25),
            "Q3": np.percentile(values, 75)
        })

    for a, b in combinations(groups, 2):
        U, p = mannwhitneyu(
            groups[a], groups[b],
            alternative="two-sided",
            method="asymptotic"
        )
        results.append({
            "Species": sp,
            "A": a,
            "B": b,
            "P": p,
            "U": U,
            "Rank_biserial":
                2 * U / (len(groups[a]) * len(groups[b])) - 1
        })

stats = pd.DataFrame(results)
stats["q_BH"] = multipletests(
    stats["P"], method="fdr_bh"
)[1]

stats.to_csv(
    OUT / "FIG3_ONE_HEALTH_BH_STATISTICS.csv",
    index=False
)
pd.DataFrame(summaries).to_csv(
    OUT / "FIG3_ONE_HEALTH_MEDIAN_IQR.csv",
    index=False
)

# Figure style
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "pdf.fonttype": 42
})

fig = plt.figure(figsize=(18, 20), facecolor="white")
gs = fig.add_gridspec(
    3, 2,
    left=0.075,
    right=0.97,
    top=0.91,
    bottom=0.075,
    hspace=0.43,
    wspace=0.27
)

for index, sp in enumerate(species):

    ax = fig.add_subplot(
        gs[index // 2, index % 2]
    )

    sub = df[df["Species"] == sp]

    available = [
        s for s in SOURCES
        if (sub["Source"] == s).sum() >= MIN_N
    ]

    data = [
        sub.loc[sub["Source"] == s, "Defense"].to_numpy()
        for s in available
    ]

    positions = np.arange(1, len(available) + 1)

    violin = ax.violinplot(
        data,
        positions=positions,
        widths=0.65,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        bw_method=0.28
    )

    rng = np.random.default_rng(100 + index)

    for j, (body, source, values) in enumerate(
        zip(violin["bodies"], available, data)
    ):

        body.set_facecolor(COLORS[source])
        body.set_edgecolor(COLORS[source])
        body.set_alpha(0.73)
        body.set_linewidth(1.4)

        x = positions[j]

        ax.scatter(
            x + rng.uniform(-0.19, 0.19, len(values)),
            values,
            s=7,
            alpha=0.14,
            color=COLORS[source],
            edgecolors="none",
            rasterized=True
        )

        q1, median, q3 = np.percentile(
            values, [25, 50, 75]
        )

        ax.plot(
            [x, x], [q1, q3],
            color="#1C3440",
            linewidth=3.6,
            zorder=5
        )
        ax.plot(
            [x-0.14, x+0.14],
            [median, median],
            color="#1C3440",
            linewidth=2.4,
            zorder=6
        )
        ax.scatter(
            [x], [median],
            s=23,
            facecolors="white",
            edgecolors="#1C3440",
            zorder=7
        )

    relevant = stats[stats["Species"] == sp]

    ymax = max(max(v) for v in data)
    ymin = min(min(v) for v in data)
    step = max(1.7, (ymax-ymin)*0.13)

    brackets = []

    for _, r in relevant.iterrows():
        a = available.index(r["A"]) + 1
        b = available.index(r["B"]) + 1
        brackets.append((abs(a-b), a, b, r))

    brackets.sort(key=lambda t: (t[0], t[1]))

    for i, (_, a, b, r) in enumerate(brackets):

        y = ymax + step*(0.85+i*1.35)

        significant = r["q_BH"] < 0.05
        color = "#B23B42" if significant else "#637582"

        ax.plot(
            [a,a,b,b],
            [y,y+step*0.12,y+step*0.12,y],
            color=color,
            linewidth=1.15,
            clip_on=False
        )

        q = r["q_BH"]
        qtext = f"{q:.1e}" if q < 0.0001 else f"{q:.3f}"

        ax.text(
            (a+b)/2,
            y+step*0.19,
            f"q={qtext} " + ("*" if significant else "ns"),
            ha="center",
            va="bottom",
            fontsize=9.3,
            fontweight="bold",
            color=color
        )

    ax.set_ylim(
        max(0, ymin-1),
        ymax+step*(0.85+len(brackets)*1.35+0.8)
    )
    ax.set_xlim(0.52, len(available)+0.48)

    ticklabels = [
        f"{source} (n={len(values)})\n"
        f"Median {np.median(values):g} "
        f"[{np.percentile(values,25):g}–"
        f"{np.percentile(values,75):g}]"
        for source, values in zip(available, data)
    ]

    ax.set_xticks(
        positions, ticklabels, fontsize=9.2
    )
    ax.tick_params(axis="x", length=0, pad=10)
    ax.tick_params(axis="y", length=3)

    ax.set_title(
        sp.replace("Citrobacter ", "C. "),
        loc="left",
        fontweight="bold",
        fontstyle="italic",
        fontsize=15,
        pad=12
    )
    ax.set_ylabel(
        "Predicted defense systems per genome",
        fontsize=10.5
    )

# Minimal statistical key in the empty sixth panel
ax = fig.add_subplot(gs[2, 1])
ax.axis("off")

ax.text(
    0.05, 0.85,
    "STATISTICAL KEY",
    fontweight="bold",
    fontsize=13,
    transform=ax.transAxes
)
ax.text(
    0.05, 0.69,
    "Two-sided Mann–Whitney U tests",
    fontsize=11,
    transform=ax.transAxes
)
ax.text(
    0.05, 0.55,
    "BH correction across 11 comparisons",
    fontsize=11,
    transform=ax.transAxes
)
ax.text(
    0.05, 0.41,
    "* q < 0.05     ns = not significant",
    fontsize=11,
    transform=ax.transAxes
)
ax.text(
    0.05, 0.27,
    "Dark interval: Q1–Q3; white dot: median",
    fontsize=11,
    transform=ax.transAxes
)

fig.text(
    0.075, 0.965,
    "One Health differences in predicted antiphage defense-system burden",
    fontsize=20,
    fontweight="bold"
)

fig.text(
    0.075, 0.94,
    "Species-stratified | n ≥ 10 per tested source | Non-PDC PADLOC system instances",
    fontsize=11,
    color="#506471"
)

fig.savefig(
    OUT / "FIG3_ONE_HEALTH_DEFENSE_VIOLINS_600DPI.jpg",
    dpi=600,
    facecolor="white",
    pil_kwargs={"quality": 93, "subsampling": 0}
)

fig.savefig(
    OUT / "FIG3_ONE_HEALTH_DEFENSE_VIOLINS.pdf",
    facecolor="white"
)

plt.close(fig)

print("FIGURE COMPLETED")
print("Output:", OUT)
print(stats.to_string(index=False))
