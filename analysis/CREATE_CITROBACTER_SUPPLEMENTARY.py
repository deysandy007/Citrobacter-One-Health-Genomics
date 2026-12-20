#!/usr/bin/env python3

from pathlib import Path
import shutil
import hashlib
import csv
import sys
from datetime import datetime

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

DEST = ROOT / "CITROBACTER_MANUSCRIPT_SUPPLEMENTARY"

if DEST.exists():
    print("ERROR: Supplementary folder already exists.")
    print("Existing files have been preserved:", DEST)
    print("Rename the existing folder before creating a new package.")
    sys.exit(1)

FOLDERS = [
    "01_FINAL_MASTER",
    "02_PHYLOGENY",
    "03_FIGURES",
    "04_CGMLST",
    "05_GENOMIC_CHARACTERIZATION/AMR",
    "05_GENOMIC_CHARACTERIZATION/PLASMID",
    "05_GENOMIC_CHARACTERIZATION/PADLOC",
    "06_METADATA",
    "07_METHODS_AND_REPRODUCIBILITY",
    "08_SOURCE_DATA",
    "09_MANIFEST",
]

for folder in FOLDERS:
    (DEST / folder).mkdir(parents=True, exist_ok=True)

records = []
missing = []
copied_sources = set()

MAX_OPTIONAL_SIZE = 150 * 1024 * 1024


def sha256(path):
    h = hashlib.sha256()

    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)

    return h.hexdigest()


def copy_file(relative_source, destination_folder, required=False):

    source = ROOT / relative_source

    if not source.is_file():

        missing.append({
            "Source": str(relative_source),
            "Required": required
        })

        print("MISSING:", relative_source)
        return False

    source_key = str(source.resolve())

    if source_key in copied_sources:
        return False

    target = DEST / destination_folder / source.name

    if target.exists():
        raise RuntimeError(
            f"Destination filename collision: {target}"
        )

    shutil.copy2(source, target)
    copied_sources.add(source_key)

    records.append({
        "Category": destination_folder,
        "Filename": source.name,
        "Original_Path": str(source),
        "Supplementary_Path": str(target.relative_to(DEST)),
        "Size_MB": round(source.stat().st_size / 1048576, 3),
        "SHA256": sha256(target)
    })

    print("COPIED:", destination_folder, "/", source.name)

    return True


print("=" * 75)
print("CITROBACTER — MANUSCRIPT SUPPLEMENTARY PACKAGE")
print("=" * 75)

# ============================================================
# 1. FINAL MASTER
# ============================================================

print("\n[1] FINAL MASTER")

copy_file(
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx",
    "01_FINAL_MASTER",
    required=True
)

# ============================================================
# 2. PHYLOGENY
# ============================================================

print("\n[2] PHYLOGENETIC TREE")

copy_file(
    "05_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk",
    "02_PHYLOGENY",
    required=True
)

# ============================================================
# 3. FINAL FIGURES
# ============================================================

print("\n[3] FIGURES")

figure_files = [
    "Citrobacter_FINAL_2129_TREE_600DPI.jpg",
    "Citrobacter_FINAL_2129_TREE.pdf",
    "Citrobacter_2129_TREE_WITH_ALL_LEGENDS_600DPI.jpg",
]

for name in figure_files:

    copy_file(
        "11_GENOME_LEVEL_PHYLOGENETIC_TREE/" + name,
        "03_FIGURES",
        required=False
    )

# ============================================================
# 4. cgMLST DATA
# ============================================================

print("\n[4] cgMLST")

core_base = (
    "10_CGMLST/04_CORE_LOCUS_SELECTION/FINAL_2129/"
)

core_files = [
    "cgMLSTschema90.txt",
    "cgMLSTschema95.txt",
    "cgMLSTschema99.txt",
    "cgMLST90.tsv",
    "cgMLST95.tsv",
    "cgMLST99.tsv",
    "presence_absence.tsv",
    "missing_loci_stats.tsv",
]

for filename in core_files:

    copy_file(
        core_base + filename,
        "04_CGMLST",
        required=filename in [
            "cgMLSTschema95.txt",
            "cgMLST95.tsv"
        ]
    )

copy_file(
    "10_CGMLST/07_FINAL_RESULTS/"
    "Citrobacter_2129_CGMLST_PRELIMINARY_QC.xlsx",
    "04_CGMLST"
)

copy_file(
    "10_CGMLST/07_FINAL_RESULTS/"
    "Citrobacter_2129_ALL_ALLELES_UNHARMONIZED.tsv",
    "04_CGMLST"
)

# ============================================================
# 5. GENOMIC CHARACTERIZATION SUMMARY TABLES
# ============================================================

print("\n[5] GENOMIC CHARACTERIZATION")

# Only collect summary/master tables.
# Do not copy individual genome result files.

GENOMIC_CATEGORIES = {
    "AMR": [
        ROOT / "04_AMRFINDER",
        ROOT / "04_AMRFINDERPLUS",
    ],
    "PLASMID": [
        ROOT / "05_PLASMIDFINDER",
        ROOT / "06_PLASMIDFINDER",
    ],
    "PADLOC": [
        ROOT / "06_PADLOC",
        ROOT / "07_PADLOC",
    ],
}

for category, directories in GENOMIC_CATEGORIES.items():

    selected = []

    for directory in directories:

        if not directory.is_dir():
            continue

        for file in directory.rglob("*"):

            if not file.is_file():
                continue

            if file.suffix.lower() not in [
                ".xlsx", ".xls", ".tsv", ".csv"
            ]:
                continue

            if file.stat().st_size > MAX_OPTIONAL_SIZE:
                continue

            # Avoid per-genome outputs and intermediate files.
            if any(
                part.lower() in [
                    "results",
                    "logs",
                    "temp",
                    "tmp",
                    "intermediate",
                    "per_genome",
                    "individual"
                ]
                for part in file.relative_to(directory).parts[:-1]
            ):
                continue

            name = file.name.lower()

            if any(
                keyword in name
                for keyword in [
                    "master",
                    "summary",
                    "merged",
                    "integrated",
                    "final",
                    "prevalence"
                ]
            ):
                selected.append(file)

    selected = sorted(
        set(selected),
        key=lambda p: (
            "final" not in p.name.lower(),
            "master" not in p.name.lower(),
            p.name.lower()
        )
    )

    for file in selected[:10]:

        copy_file(
            file.relative_to(ROOT),
            f"05_GENOMIC_CHARACTERIZATION/{category}"
        )

    print(category, "summary files found:", len(selected))


# ============================================================
# 6. ORIGINAL CURATED METADATA
# ============================================================

print("\n[6] METADATA")

copy_file(
    "01_METADATA/Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx",
    "06_METADATA",
    required=True
)

# ============================================================
# 7. METHODS / REPRODUCIBILITY
# ============================================================

print("\n[7] METHODS AND REPRODUCIBILITY")

script_files = [
    "10_CGMLST/07_FINAL_RESULTS/"
    "MERGE_ALL_CGMLST_BATCHES.py",

    "10_CGMLST/07_FINAL_RESULTS/"
    "ADD_MLST_CGMLST_TO_MASTER.py",

    "11_GENOME_LEVEL_PHYLOGENETIC_TREE/"
    "MAKE_FINAL_TREE.py",

    "11_GENOME_LEVEL_PHYLOGENETIC_TREE/"
    "ADD_PDF_LEGENDS_TO_JPEG.py",
]

for filename in script_files:

    copy_file(
        filename,
        "07_METHODS_AND_REPRODUCIBILITY"
    )

log_files = [
    "10_CGMLST/07_FINAL_RESULTS/"
    "FINAL_2129_CORE.log",

    "10_CGMLST/07_FINAL_RESULTS/"
    "MERGE_ALL_CGMLST_BATCHES.log",

    "10_CGMLST/07_FINAL_RESULTS/"
    "MASTER_MLST_CGMLST_INTEGRATION.log",

    "11_GENOME_LEVEL_PHYLOGENETIC_TREE/"
    "FINAL_TREE.log",

    "11_GENOME_LEVEL_PHYLOGENETIC_TREE/"
    "ADD_PDF_LEGENDS_TO_JPEG.log",
]

for filename in log_files:

    copy_file(
        filename,
        "07_METHODS_AND_REPRODUCIBILITY"
    )

# ============================================================
# 8. SOURCE DATA
# ============================================================

print("\n[8] SOURCE DATA")

# cgMLST QC contains per-genome recovery information.
# The complete 289-column master remains in folder 01,
# so no duplicate copy is created here.

source_note = DEST / "08_SOURCE_DATA/README.txt"

source_note.write_text(
    "CITROBACTER FIGURE SOURCE DATA\n"
    "==============================\n\n"
    "The complete genome-level annotation data are contained in:\n"
    "../01_FINAL_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx\n\n"
    "Phylogenetic topology:\n"
    "../02_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk\n\n"
    "cgMLST candidate-core profiles and QC:\n"
    "../04_CGMLST/\n\n"
    "The main tree is a Mash/FastME whole-genome distance tree,\n"
    "not a cgMLST-derived phylogenetic tree.\n"
)

# ============================================================
# 9. MANIFEST
# ============================================================

print("\n[9] GENERATING PACKAGE MANIFEST")

manifest = DEST / "09_MANIFEST/SUPPLEMENTARY_FILE_MANIFEST.tsv"

with manifest.open("w", newline="") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "Category",
            "Filename",
            "Original_Path",
            "Supplementary_Path",
            "Size_MB",
            "SHA256"
        ],
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(records)

missing_file = DEST / "09_MANIFEST/MISSING_OPTIONAL_FILES.tsv"

with missing_file.open("w", newline="") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=["Source", "Required"],
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(missing)


# ============================================================
# README
# ============================================================

readme = DEST / "README_SUPPLEMENTARY_PACKAGE.txt"

readme.write_text(
    "CITROBACTER MANUSCRIPT SUPPLEMENTARY PACKAGE\n"
    "==========================================\n\n"
    "Dataset: 2,129 Citrobacter genomes.\n"
    "Taxonomic categories: 20.\n"
    "Study design: Genomic epidemiology and One Health.\n\n"
    "CONTENTS\n"
    "01_FINAL_MASTER: Integrated genomic master.\n"
    "02_PHYLOGENY: Original whole-genome Mash/FastME tree.\n"
    "03_FIGURES: Final phylogenetic figures.\n"
    "04_CGMLST: Candidate-core loci and allele profiles.\n"
    "05_GENOMIC_CHARACTERIZATION: Available AMR, "
    "plasmid and PADLOC summary files.\n"
    "06_METADATA: Original curated genome metadata.\n"
    "07_METHODS_AND_REPRODUCIBILITY: Scripts and logs.\n"
    "08_SOURCE_DATA: Guide to figure source data.\n"
    "09_MANIFEST: File inventory and checksums.\n\n"
    "IMPORTANT SCIENTIFIC LIMITATIONS\n"
    "The 2,674-locus 95%-prevalence cgMLST panel is a "
    "study-specific candidate scheme.\n"
    "Allele profiles were generated in independent batches.\n"
    "Inferred allele identifiers are not harmonized between batches.\n"
    "Do not calculate between-batch cgMLST allelic distances "
    "from the unharmonized profiles.\n"
    "Conventional MLST sequence types have not yet been assigned.\n\n"
    "This package is an internal manuscript-preparation archive. "
    "It is not automatically suitable for direct public release "
    "or journal upload without checking journal requirements.\n\n"
    f"Created: {datetime.now().isoformat(timespec='seconds')}\n"
)

# ============================================================
# FINAL REPORT
# ============================================================

total_bytes = sum(
    p.stat().st_size
    for p in DEST.rglob("*")
    if p.is_file()
)

required_missing = [
    x["Source"] for x in missing if x["Required"]
]

print("\n" + "=" * 75)
print("SUPPLEMENTARY PACKAGE CREATED")
print("=" * 75)

print("Files copied:", len(records))
print("Missing optional files:", sum(
    not x["Required"] for x in missing
))

print("Missing required files:", len(required_missing))

print(
    "Total folder size:",
    round(total_bytes / (1024 ** 3), 3),
    "GB"
)

print("\nSUPPLEMENTARY FOLDER:")
print(DEST)

print("\nMANIFEST:")
print(manifest)

if required_missing:
    print("\nWARNING — REQUIRED FILES NOT FOUND:")
    for item in required_missing:
        print(" ", item)
else:
    print("\nAll required files were copied.")

print("\nORIGINAL DATA PRESERVED")
print("=" * 75)

