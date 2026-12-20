#!/usr/bin/env python3

from pathlib import Path
import re
import colorsys
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize, to_rgba
from Bio import Phylo
from PIL import Image
from reportlab.pdfgen import canvas
from reportlab.lib.colors import Color
from reportlab.lib.utils import simpleSplit

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")
OUT = ROOT / "11_GENOME_LEVEL_PHYLOGENETIC_TREE"
OUT.mkdir(parents=True, exist_ok=True)

TREE_FILE = ROOT / "05_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk"

MASTER_FILE = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

JPG = OUT / "Citrobacter_FINAL_2129_TREE_600DPI.jpg"
PDF = OUT / "Citrobacter_FINAL_2129_TREE.pdf"

DPI = 600
WIDTH = 16
HEIGHT = 12
MAX_BYTES = 25 * 1024 * 1024
JPG_TARGET = 23 * 1024 * 1024

ID_RE = re.compile(r"GC[AF]_\d+\.\d+", re.I)

def accession(v):
    m = ID_RE.search(str(v))
    if not m:
        raise ValueError(f"Invalid accession: {v}")
    return m.group(0).upper()

def norm(v):
    return re.sub(r"[^a-z0-9]", "", str(v).lower())

def column(df, alternatives):
    lookup = {norm(x): x for x in df.columns}
    for x in alternatives:
        if norm(x) in lookup:
            return lookup[norm(x)]
    return None

def categorical(s):
    x = s.fillna("Missing").astype(str).str.strip()
    missing = {
        "", "nan", "none", "missing", "unknown",
        "na", "n/a", "not available", "not provided"
    }
    return x.map(lambda a: "Missing" if a.lower() in missing else a)

def numeric(s):
    return pd.to_numeric(
        s.astype(str).str.replace(",", "", regex=False),
        errors="coerce"
    )

def unique_colour(i):
    h = (i * 0.61803398875) % 1
    l = [0.43, 0.64, 0.51, 0.73][i % 4]
    s = [0.72, 0.83, 0.65][i % 3]
    return (*colorsys.hls_to_rgb(h, l, s), 1.0)

def pdfcolour(c):
    a = to_rgba(c)
    return Color(a[0], a[1], a[2])

DEFINITIONS = [
    ("Species", "cat",
     ["Species", "Species_Name"]),

    ("One Health source", "cat",
     ["One_Health_Source", "OneHealth_Source",
      "One_Health_Category", "OneHealth_Category",
      "Source_Category", "Source_Group",
      "Host_Category", "Host_Group", "One_Health"]),

    ("Isolation source", "cat",
     ["Isolation_Source", "Isolate_Source",
      "Isolation_Source_Normalized", "Sample_Source",
      "Sample_Type", "Source_Detail"]),

    ("Country", "country",
     ["Collection_Country", "Country", "Country_of_Origin",
      "Isolation_Country", "Geo_Loc_Name_Country"]),

    ("Collection year", "num",
     ["Collection_Year", "Isolation_Year",
      "Year_Collected", "Sample_Collection_Year"]),

    ("Genome size (Mb)", "num",
     ["Genome_Size_Mb", "Genome_Size_bp", "Genome_Size",
      "Genome_Length", "Total_Length", "Assembly_Length"]),

    ("GC content (%)", "num",
     ["GC_Content", "GC_Percent",
      "GC_Content_Percent", "GC_pct"]),

    ("Contig count", "num",
     ["Contig_Count", "Number_of_Contigs",
      "Num_Contigs", "N_Contigs", "Contigs"]),

    ("N50 (bp)", "num",
     ["N50", "Contig_N50", "N50_bp", "Assembly_N50"]),

    ("Completeness (%)", "num",
     ["CheckM_Completeness", "CheckM2_Completeness",
      "Completeness", "Completeness_Percent"]),

    ("Contamination (%)", "num",
     ["CheckM_Contamination", "CheckM2_Contamination",
      "Contamination", "Contamination_Percent"]),

    ("cgMLST recovery (%)", "num",
     ["cgMLST_Recovery_Percent"])
]

print("=" * 70)
print("CITROBACTER FINAL GENOME-LEVEL PHYLOGENETIC TREE")
print("=" * 70)

print("\n[1] Reading existing tree and master")

df = pd.read_excel(
    MASTER_FILE,
    sheet_name="FINAL_INTEGRATED_MASTER"
)

id_col = column(df, ["Assembly_Accession"])

if id_col is None:
    raise RuntimeError("Assembly_Accession column missing")

df["_ID"] = df[id_col].map(accession)

if len(df) != 2129 or df["_ID"].duplicated().any():
    raise RuntimeError("Expected 2129 unique master genomes")

df = df.set_index("_ID")

tree = Phylo.read(str(TREE_FILE), "newick")
tips = tree.get_terminals()
ids = [accession(t.name) for t in tips]

if len(ids) != 2129 or len(set(ids)) != 2129:
    raise RuntimeError("Expected 2129 unique tree tips")

if set(ids) != set(df.index):
    raise RuntimeError("Tree/master accession mismatch")

df = df.loc[ids]

print("Matched genomes:", len(df))

print("\n[2] Detecting genomic metadata")

tracks = []

for name, kind, alternatives in DEFINITIONS:

    col = column(df, alternatives)

    if col is None:
        print("SKIPPED:", name, "(column unavailable)")
        continue

    vals = numeric(df[col]) if kind == "num" else categorical(df[col])

    if kind == "num" and vals.notna().sum() == 0:
        print("SKIPPED:", name, "(no numeric values)")
        continue

    if kind != "num" and (vals != "Missing").sum() == 0:
        print("SKIPPED:", name, "(no known values)")
        continue

    tracks.append({
        "number": len(tracks) + 1,
        "name": name,
        "kind": kind,
        "column": col,
        "values": vals
    })

    print(f'{len(tracks):2}. {name} <- {col}')

if not tracks or tracks[0]["name"] != "Species":
    raise RuntimeError("Species not found")

if not any(t["name"] == "Country" for t in tracks):
    raise RuntimeError("Country metadata not found")

n = len(df)
m = len(tracks)

print("\n[3] Assigning colours")

matrix = np.ones((n, m, 4), dtype=np.float32)
MISSING = to_rgba("#E5E7EB")
OTHER = to_rgba("#B9BEC6")

numeric_cmaps = [
    "viridis", "plasma", "cividis",
    "YlGnBu", "magma", "BuGn",
    "YlOrBr", "PuBu"
]
ni = 0

for j, t in enumerate(tracks):

    name = t["name"]

    if t["kind"] in ("cat", "country"):

        values = categorical(t["values"])
        counts = values.value_counts()
        categories = sorted(set(values) - {"Missing"})

        if name == "Species":
            cmap = plt.get_cmap("tab20", max(20, len(categories)))
            mapping = {
                c: cmap(i)
                for i, c in enumerate(categories)
            }

        elif name == "One Health source":
            fixed = {
                "human": "#E69F00",
                "animal": "#56B4E9",
                "environment": "#009E73"
            }
            mapping = {
                c: to_rgba(fixed[c.lower()])
                if c.lower() in fixed
                else unique_colour(i)
                for i, c in enumerate(categories)
            }

        elif name == "Country":
            # ALL COUNTRIES: no grouping, no truncation.
            mapping = {
                c: unique_colour(i)
                for i, c in enumerate(categories)
            }

        else:
            # Isolation-source display: frequent groups and Other.
            selected = list(
                counts.drop("Missing", errors="ignore")
                .head(12).index
            )
            mapping = {
                c: unique_colour(i + 30)
                for i, c in enumerate(selected)
            }
            if len(categories) > len(selected):
                mapping["Other categories"] = OTHER

        mapping["Missing"] = MISSING

        for i, value in enumerate(values):
            matrix[i, j] = mapping.get(
                value,
                mapping.get("Other categories", MISSING)
            )

        t["mapping"] = mapping
        t["counts"] = counts.to_dict()
        t["categories"] = categories

        print(name, "categories:", len(categories))

    else:

        values = numeric(t["values"])

        if name == "Genome size (Mb)" and values.median() > 10000:
            values = values / 1e6

        if name in [
            "GC content (%)",
            "Completeness (%)",
            "Contamination (%)"
        ]:
            med = values.median()
            if pd.notna(med) and 0 < med <= 1:
                values *= 100

        low = float(values.min())
        high = float(values.max())

        if high <= low:
            high = low + 1

        cmap = plt.get_cmap(
            numeric_cmaps[ni % len(numeric_cmaps)]
        )
        ni += 1

        scale = Normalize(low, high)

        for i, value in enumerate(values):
            matrix[i, j] = (
                MISSING if pd.isna(value)
                else cmap(scale(float(value)))
            )

        t["low"] = low
        t["high"] = high
        t["cmap"] = cmap

print("\n[4] Preparing species-coloured branches")

species_track = tracks[0]
species_map = species_track["mapping"]
species = categorical(species_track["values"]).tolist()

depths = tree.depths()

if max(depths.values()) <= 0:
    depths = tree.depths(unit_branch_lengths=True)

y = {tip: i for i, tip in enumerate(tips)}

pure_species = {
    tip: species[i]
    for i, tip in enumerate(tips)
}

for node in tree.get_nonterminals(order="postorder"):

    y[node] = np.mean([
        y[ch] for ch in node.clades
    ])

    sp = {pure_species[ch] for ch in node.clades}

    pure_species[node] = (
        next(iter(sp)) if len(sp) == 1 else None
    )

segments = []
colours = []
GREY = "#A1A8B2"

for parent in tree.find_clades(order="preorder"):

    if not parent.clades:
        continue

    x = depths[parent]
    ys = [y[ch] for ch in parent.clades]

    segments.append([
        (x, min(ys)),
        (x, max(ys))
    ])

    colours.append(
        species_map.get(pure_species[parent], GREY)
    )

    for child in parent.clades:

        segments.append([
            (x, y[child]),
            (depths[child], y[child])
        ])

        colours.append(
            species_map.get(pure_species[child], GREY)
        )

print("\n[5] Drawing figure")

fig = plt.figure(figsize=(WIDTH, HEIGHT), facecolor="white")

fig.text(
    0.045, 0.975,
    "Citrobacter | Genome-level phylogenetic overview",
    fontsize=16,
    fontweight="bold",
    va="top"
)

fig.text(
    0.045, 0.946,
    "2,129 genomes | Existing whole-genome Mash/FastME topology",
    fontsize=9
)

tree_ax = fig.add_axes([0.045, 0.085, 0.49, 0.82])
meta_ax = fig.add_axes([0.55, 0.085, 0.41, 0.82])

tree_ax.add_collection(
    LineCollection(
        segments,
        colors=colours,
        linewidths=0.42,
        alpha=0.95,
        rasterized=True
    )
)

xmax = max(float(depths[t]) for t in tips)
tree_ax.set_xlim(-xmax * 0.01, xmax * 1.03)
tree_ax.set_ylim(n - 0.5, -0.5)
tree_ax.set_yticks([])
tree_ax.set_xlabel(
    "Whole-genome Mash/FastME distance",
    fontsize=9
)

for side in ("top", "left", "right"):
    tree_ax.spines[side].set_visible(False)

meta_ax.imshow(
    matrix,
    aspect="auto",
    interpolation="nearest",
    origin="upper",
    extent=(-0.5, m - 0.5, n - 0.5, -0.5),
    rasterized=True
)

meta_ax.set_xlim(-0.5, m - 0.5)
meta_ax.set_ylim(n - 0.5, -0.5)
meta_ax.set_yticks([])
meta_ax.set_xticks(range(m))
meta_ax.set_xticklabels(
    [str(t["number"]) for t in tracks],
    fontsize=11,
    fontweight="bold"
)
meta_ax.xaxis.tick_top()
meta_ax.tick_params(axis="x", length=0, pad=7)

for boundary in np.arange(0.5, m, 1):
    meta_ax.axvline(
        boundary,
        color="white",
        linewidth=1.0
    )

for spine in meta_ax.spines.values():
    spine.set_visible(False)

fig.text(
    0.045, 0.032,
    "Species-coloured branches; grey indicates mixed-species "
    "internal clades. Numbered track definitions are in the PDF.",
    fontsize=7.5
)

print("\n[6] Saving JPEG")

# Existing final outputs are preserved.
if JPG.exists() or PDF.exists():
    raise RuntimeError(
        "Final output files already exist. "
        "Rename them before generating another version."
    )

fig.savefig(
    JPG,
    dpi=DPI,
    format="jpeg",
    facecolor="white",
    pil_kwargs={
        "quality": 84,
        "optimize": True,
        "progressive": True,
        "dpi": (DPI, DPI)
    }
)

plt.close(fig)

if JPG.stat().st_size > JPG_TARGET:

    with Image.open(JPG) as im:
        img = im.convert("RGB")

        for quality in [78, 72, 66, 60, 54, 48]:
            img.save(
                JPG,
                format="JPEG",
                quality=quality,
                optimize=True,
                progressive=True,
                dpi=(DPI, DPI)
            )

            if JPG.stat().st_size <= JPG_TARGET:
                break

if JPG.stat().st_size > JPG_TARGET:
    raise RuntimeError("JPEG could not be reduced below 23 MB")

print("\n[7] Creating PDF with complete legend")

PW, PH = WIDTH * 72, HEIGHT * 72

pdf = canvas.Canvas(
    str(PDF),
    pagesize=(PW, PH),
    pageCompression=1
)

# Page 1
pdf.drawImage(str(JPG), 0, 0, width=PW, height=PH)
pdf.showPage()

# All subsequent pages: legible vector legends.
PAGE_LEFT = 55
PAGE_RIGHT = PW - 55
PAGE_TOP = PH - 55
PAGE_BOTTOM = 65

cy = PAGE_TOP
legend_pages = 0

def new_page():
    global cy, legend_pages
    if legend_pages:
        pdf.showPage()

    legend_pages += 1
    cy = PAGE_TOP

    pdf.setFillColorRGB(0.12, 0.15, 0.19)
    pdf.setFont("Helvetica-Bold", 15)
    pdf.drawString(
        PAGE_LEFT,
        cy,
        "Citrobacter | Complete metadata colour legend"
    )
    cy -= 32

def need_space(points):
    if cy - points < PAGE_BOTTOM:
        new_page()

def heading(title):
    global cy
    need_space(48)
    pdf.setFillColorRGB(0.12, 0.16, 0.20)
    pdf.setFont("Helvetica-Bold", 11)
    pdf.drawString(PAGE_LEFT, cy, title)
    cy -= 24

def entry(label, color, count=None):
    global cy

    text = str(label)
    if count is not None:
        text += f" (n={count})"

    lines = simpleSplit(
        text,
        "Helvetica",
        9,
        PAGE_RIGHT - PAGE_LEFT - 33
    )

    need_space(16 * len(lines) + 5)

    pdf.setFillColor(pdfcolour(color))
    pdf.rect(
        PAGE_LEFT,
        cy - 2,
        12,
        11,
        fill=1,
        stroke=0
    )

    pdf.setFillColorRGB(0.10, 0.12, 0.15)
    pdf.setFont("Helvetica", 9)

    for line in lines:
        pdf.drawString(PAGE_LEFT + 22, cy, line)
        cy -= 15

def numeric_legend(t):
    global cy

    need_space(82)
    heading(f'{t["number"]}. {t["name"]}')

    x = PAGE_LEFT
    width = 360
    bar_h = 14

    for i in range(100):
        pdf.setFillColor(pdfcolour(t["cmap"](i / 99)))
        pdf.rect(
            x + i * width / 100,
            cy,
            width / 100 + 0.1,
            bar_h,
            fill=1,
            stroke=0
        )

    cy -= 18

    pdf.setFillColorRGB(0.12, 0.12, 0.12)
    pdf.setFont("Helvetica", 8)

    pdf.drawString(x, cy, f'{t["low"]:,.2f}')
    pdf.drawRightString(
        x + width, cy, f'{t["high"]:,.2f}'
    )

    cy -= 26

new_page()

heading("Numbered metadata tracks")

for t in tracks:
    need_space(20)
    pdf.setFillColorRGB(0.10, 0.12, 0.15)
    pdf.setFont("Helvetica", 9)
    pdf.drawString(
        PAGE_LEFT,
        cy,
        f'{t["number"]}. {t["name"]}'
    )
    cy -= 17

cy -= 15

for t in tracks:

    if t["kind"] == "num":
        continue

    heading(f'{t["number"]}. {t["name"]}')

    mapping = t["mapping"]
    counts = t["counts"]

    # Every observed country is listed separately.
    names = sorted(
        mapping.keys(),
        key=lambda name: (
            name == "Missing",
            name == "Other categories",
            name
        )
    )

    for name in names:
        entry(
            name,
            mapping[name],
            counts.get(name)
        )

    if t["name"] == "Species":
        entry(
            "Mixed-species internal branches",
            GREY
        )

    cy -= 12

heading("Continuous colour scales")

for t in tracks:
    if t["kind"] == "num":
        numeric_legend(t)

need_space(55)

pdf.setFont("Helvetica", 8)
pdf.setFillColorRGB(0.15, 0.15, 0.15)

pdf.drawString(
    PAGE_LEFT,
    cy,
    "The tree preserves the existing Mash/FastME topology."
)
cy -= 16

pdf.drawString(
    PAGE_LEFT,
    cy,
    "cgMLST recovery is based on the study-specific "
    "2,674-locus candidate panel."
)

pdf.save()

with Image.open(JPG) as im:
    pixels = im.size

print("\n" + "=" * 70)
print("FINAL TREE GENERATION COMPLETED")
print("=" * 70)

print("Genomes:", n)
print("Metadata tracks:", m)

country = next(t for t in tracks if t["name"] == "Country")
print("Countries individually coloured:", len(country["categories"]))

print("JPEG resolution:", pixels)
print("PDF pages:", 1 + legend_pages)

for f in [JPG, PDF]:
    size = f.stat().st_size / 1048576
    print(f.name, ":", round(size, 2), "MB")

    if f.stat().st_size > MAX_BYTES:
        raise RuntimeError(
            f"{f.name} exceeds 25 MB"
        )

print("\nJPEG:", JPG)
print("PDF:", PDF)
print("\nBOTH OUTPUTS UNDER 25 MB")
print("=" * 70)
