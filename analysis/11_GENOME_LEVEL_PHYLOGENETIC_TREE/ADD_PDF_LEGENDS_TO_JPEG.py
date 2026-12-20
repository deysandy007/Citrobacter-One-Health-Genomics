#!/usr/bin/env python3

from pathlib import Path
from PIL import Image, ImageOps, ImageDraw
import subprocess
import tempfile
import shutil
import math
import re
import os

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

OUT = ROOT / "11_GENOME_LEVEL_PHYLOGENETIC_TREE"

TREE_JPG = OUT / "Citrobacter_FINAL_2129_TREE_600DPI.jpg"
SOURCE_PDF = OUT / "Citrobacter_FINAL_2129_TREE.pdf"

FINAL_JPG = OUT / (
    "Citrobacter_2129_TREE_WITH_ALL_LEGENDS_600DPI.jpg"
)

DPI = 600
MAX_BYTES = 25 * 1024 * 1024

Image.MAX_IMAGE_PIXELS = None

print("=" * 75)
print("CITROBACTER — TREE WITH COMPLETE COLOUR LEGENDS")
print("=" * 75)

# ---------------------------------------------------------
# CHECK FILES AND PDF UTILITIES
# ---------------------------------------------------------

for path in [TREE_JPG, SOURCE_PDF]:

    if not path.is_file():
        raise FileNotFoundError(path)

if FINAL_JPG.exists():
    raise RuntimeError(
        "Final labelled JPEG already exists. "
        "Original output is preserved."
    )

if not shutil.which("pdfinfo"):
    raise RuntimeError(
        "pdfinfo is unavailable. Install poppler-utils."
    )

if not shutil.which("pdftoppm"):
    raise RuntimeError(
        "pdftoppm is unavailable. Install poppler-utils."
    )

# ---------------------------------------------------------
# DETERMINE NUMBER OF PDF PAGES
# ---------------------------------------------------------

result = subprocess.run(
    ["pdfinfo", str(SOURCE_PDF)],
    capture_output=True,
    text=True,
    check=True
)

match = re.search(
    r"^Pages:\s+(\d+)",
    result.stdout,
    flags=re.MULTILINE
)

if not match:
    raise RuntimeError("Cannot determine PDF page count")

total_pages = int(match.group(1))
legend_pages = total_pages - 1

if legend_pages < 1:
    raise RuntimeError(
        "The source PDF does not contain legend pages."
    )

print("Total PDF pages:", total_pages)
print("Legend pages:", legend_pages)

# ---------------------------------------------------------
# LOAD EXISTING HIGH-RESOLUTION TREE
# ---------------------------------------------------------

print("\n[1] Loading original tree JPEG")

with Image.open(TREE_JPG) as source:
    tree_image = source.convert("RGB")

tree_width, tree_height = tree_image.size

print("Tree dimensions:", tree_image.size)

# The original figure is 16 × 12 inches at 600 DPI.
# Legend pages are arranged two per row.
# Each PDF page is rendered at 300 DPI, so two legend
# pages fit side-by-side at the full 600-DPI poster width.

panel_width = tree_width // 2

# Original tree aspect ratio also defines legend aspect ratio.
panel_height = int(
    round(panel_width * tree_height / tree_width)
)

legend_rows = math.ceil(legend_pages / 2)

# Add spacing between tree and legend sections.
gap = 90
row_gap = 55
outer_bottom = 90

final_width = tree_width

final_height = (
    tree_height
    + gap
    + legend_rows * panel_height
    + max(0, legend_rows - 1) * row_gap
    + outer_bottom
)

print("Final poster dimensions:")
print(final_width, "×", final_height)

# ---------------------------------------------------------
# CREATE WHITE POSTER CANVAS
# ---------------------------------------------------------

print("\n[2] Creating combined figure")

poster = Image.new(
    "RGB",
    (final_width, final_height),
    "white"
)

poster.paste(
    tree_image,
    (0, 0)
)

tree_image.close()

draw = ImageDraw.Draw(poster)

# Subtle separator between main figure and legends.
draw.line(
    [
        (200, tree_height + gap // 2),
        (final_width - 200, tree_height + gap // 2)
    ],
    fill=(195, 200, 205),
    width=3
)

# ---------------------------------------------------------
# RENDER LEGEND PDF PAGES
# ---------------------------------------------------------

print("\n[3] Adding complete legend pages")

with tempfile.TemporaryDirectory() as temp_dir:

    temp_dir = Path(temp_dir)

    for index in range(legend_pages):

        page_number = index + 2

        print(
            f"Rendering PDF legend page "
            f"{page_number}/{total_pages}",
            flush=True
        )

        prefix = temp_dir / f"legend_{page_number:03d}"

        command = [
            "pdftoppm",
            "-f", str(page_number),
            "-l", str(page_number),
            "-r", "300",
            "-singlefile",
            "-png",
            str(SOURCE_PDF),
            str(prefix)
        ]

        subprocess.run(
            command,
            check=True
        )

        rendered = Path(str(prefix) + ".png")

        if not rendered.exists():
            raise RuntimeError(
                f"PDF rendering failed for page {page_number}"
            )

        with Image.open(rendered) as im:

            legend_image = im.convert("RGB")

            # Preserve every part of the PDF page.
            if legend_image.size != (
                panel_width,
                panel_height
            ):

                legend_image = ImageOps.contain(
                    legend_image,
                    (panel_width, panel_height),
                    Image.Resampling.LANCZOS
                )

                padded = Image.new(
                    "RGB",
                    (panel_width, panel_height),
                    "white"
                )

                dx = (
                    panel_width - legend_image.width
                ) // 2

                dy = (
                    panel_height - legend_image.height
                ) // 2

                padded.paste(
                    legend_image,
                    (dx, dy)
                )

                legend_image = padded

            col = index % 2
            row = index // 2

            x = col * panel_width

            y = (
                tree_height
                + gap
                + row * (panel_height + row_gap)
            )

            poster.paste(
                legend_image,
                (x, y)
            )

            legend_image.close()

        rendered.unlink()

        print(
            f"Added legend {index + 1} "
            f"at column {col + 1}, row {row + 1}"
        )

# ---------------------------------------------------------
# COMPRESS UNDER 25 MB
# ---------------------------------------------------------

print("\n[4] Saving labelled JPEG")

qualities = [
    90, 85, 80, 75, 70,
    65, 60, 55, 50, 45,
    40, 35
]

with tempfile.NamedTemporaryFile(
    suffix=".jpg",
    dir=OUT,
    delete=False
) as tmp:

    temp_output = Path(tmp.name)

success = False

try:

    for quality in qualities:

        poster.save(
            temp_output,
            format="JPEG",
            quality=quality,
            optimize=True,
            progressive=True,
            subsampling=0,
            dpi=(DPI, DPI)
        )

        size_mb = (
            temp_output.stat().st_size / 1048576
        )

        print(
            f"JPEG quality {quality}: "
            f"{size_mb:.2f} MB",
            flush=True
        )

        if temp_output.stat().st_size < MAX_BYTES:

            os.replace(
                temp_output,
                FINAL_JPG
            )

            success = True
            break

finally:

    if temp_output.exists():
        temp_output.unlink()

poster.close()

if not success:
    raise RuntimeError(
        "Could not fit the complete labelled JPEG "
        "under 25 MB without reducing resolution."
    )

# ---------------------------------------------------------
# VERIFY
# ---------------------------------------------------------

with Image.open(FINAL_JPG) as final:

    print("\nFINAL JPEG DIMENSIONS:", final.size)
    print("JPEG DPI:", final.info.get("dpi"))

size_mb = FINAL_JPG.stat().st_size / 1048576

print("\n" + "=" * 75)
print("FINAL CITROBACTER LABELLED JPEG COMPLETED")
print("=" * 75)

print("Genomes: 2129")
print("Original tree: unchanged")
print("PDF legend pages integrated:", legend_pages)
print("All countries: retained from PDF")
print("All colour definitions: retained from PDF")
print("Output resolution:", DPI, "DPI")
print("File size:", round(size_mb, 2), "MB")

print("\nFINAL OUTPUT:")
print(FINAL_JPG)

print("\nOriginal JPEG and PDF preserved.")
print("=" * 75)

