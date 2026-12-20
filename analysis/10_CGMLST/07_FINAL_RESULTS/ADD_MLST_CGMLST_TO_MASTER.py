#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
from openpyxl import load_workbook
import csv
import re
import os

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

MASTER = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER.xlsx"
)

CGMLST = ROOT / (
    "10_CGMLST/04_CORE_LOCUS_SELECTION/"
    "FINAL_2129/cgMLST95.tsv"
)

MLST = ROOT / (
    "09_MLST/Citrobacter_2129_MLST_RESULTS.xlsx"
)

OUTPUT = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

SHEET = "FINAL_INTEGRATED_MASTER"

EXPECTED_GENOMES = 2129
EXPECTED_CGMLST_LOCI = 2674

ACCESSION_PATTERN = re.compile(
    r"GC[AF]_\d+\.\d+",
    re.IGNORECASE
)

INF_PATTERN = re.compile(
    r"INF-\d+(?:\.\d+)?",
    re.IGNORECASE
)

NEW_COLUMNS = [
    "MLST_Scheme",
    "MLST_ST",
    "MLST_Typing_Status",
    "cgMLST_Scheme",
    "cgMLST_Candidate_Loci",
    "cgMLST_Exact_Calls",
    "cgMLST_Inferred_Calls",
    "cgMLST_Missing_Ambiguous_Calls",
    "cgMLST_Callable_Loci",
    "cgMLST_Recovery_Percent",
    "cgMLST_Cluster",
    "cgMLST_Cluster_Status"
]

def accession(value):

    match = ACCESSION_PATTERN.search(str(value))

    if match is None:
        raise RuntimeError(
            f"Cannot extract accession from: {value}"
        )

    return match.group(0).upper()


print("=" * 75)
print("CITROBACTER — MASTER DATABASE MLST/cgMLST INTEGRATION")
print("=" * 75)

# ==========================================================
# INPUT VALIDATION
# ==========================================================

for file in [MASTER, CGMLST]:

    if not file.is_file():
        raise FileNotFoundError(file)

if OUTPUT.exists():
    raise RuntimeError(
        f"Output already exists; refusing to overwrite:\n{OUTPUT}"
    )

# ==========================================================
# READ cgMLST PROFILE
# ==========================================================

print("\n[1] Reading cgMLST profiles...")

cgmlst_data = {}

with CGMLST.open(
    "r",
    newline="",
    encoding="utf-8-sig"
) as handle:

    reader = csv.reader(handle, delimiter="\t")

    header = next(reader)

    locus_count = len(header) - 1

    if locus_count != EXPECTED_CGMLST_LOCI:

        raise RuntimeError(
            f"Expected {EXPECTED_CGMLST_LOCI} loci, "
            f"found {locus_count}"
        )

    for row in reader:

        if len(row) != len(header):
            raise RuntimeError(
                "Malformed cgMLST row"
            )

        genome = accession(row[0])

        if genome in cgmlst_data:
            raise RuntimeError(
                f"Duplicate cgMLST genome: {genome}"
            )

        exact = 0
        inferred = 0
        missing = 0

        for value in row[1:]:

            value = value.strip()

            if value.isdigit() and int(value) > 0:
                exact += 1

            elif INF_PATTERN.fullmatch(value):
                inferred += 1

            else:
                missing += 1

        callable_loci = exact + inferred

        assert exact + inferred + missing == locus_count

        cgmlst_data[genome] = {
            "cgMLST_Scheme":
                "Citrobacter_genus_study_specific_candidate_core95",
            "cgMLST_Candidate_Loci": locus_count,
            "cgMLST_Exact_Calls": exact,
            "cgMLST_Inferred_Calls": inferred,
            "cgMLST_Missing_Ambiguous_Calls": missing,
            "cgMLST_Callable_Loci": callable_loci,
            "cgMLST_Recovery_Percent":
                round(100 * callable_loci / locus_count, 3),
            "cgMLST_Cluster": None,
            "cgMLST_Cluster_Status":
                "NOT_ASSIGNED_ALLELES_UNHARMONIZED"
        }

if len(cgmlst_data) != EXPECTED_GENOMES:

    raise RuntimeError(
        f"Expected {EXPECTED_GENOMES} cgMLST genomes, "
        f"found {len(cgmlst_data)}"
    )

print("cgMLST genomes:", len(cgmlst_data))
print("Candidate core loci:", locus_count)

# ==========================================================
# READ CONVENTIONAL MLST, IF AVAILABLE
# ==========================================================

print("\n[2] Checking conventional MLST...")

mlst_data = {}

if MLST.exists():

    mlst_wb = load_workbook(
        MLST,
        read_only=True,
        data_only=True
    )

    if "MLST_MASTER" not in mlst_wb.sheetnames:
        mlst_wb.close()

        raise RuntimeError(
            "MLST workbook exists, but MLST_MASTER "
            "worksheet is missing. Review before integration."
        )

    ws = mlst_wb["MLST_MASTER"]

    rows = ws.iter_rows(values_only=True)

    fields = [
        str(value).strip() if value is not None else ""
        for value in next(rows)
    ]

    def get_column(candidates):

        for name in candidates:
            if name in fields:
                return fields.index(name)

        return None

    id_col = get_column([
        "Assembly_Accession",
        "Genome",
        "Accession"
    ])

    scheme_col = get_column([
        "MLST_Scheme",
        "Scheme",
        "scheme"
    ])

    st_col = get_column([
        "MLST_ST",
        "ST",
        "Sequence_Type",
        "SequenceType"
    ])

    if id_col is None or st_col is None:
        mlst_wb.close()

        raise RuntimeError(
            "MLST workbook columns could not be identified. "
            f"Available columns: {fields}"
        )

    for row in rows:

        if row[id_col] is None:
            continue

        genome = accession(row[id_col])

        if genome in mlst_data:
            mlst_wb.close()
            raise RuntimeError(
                f"Duplicate MLST accession: {genome}"
            )

        scheme = (
            str(row[scheme_col]).strip()
            if scheme_col is not None
            and row[scheme_col] is not None
            else ""
        )

        st = (
            str(row[st_col]).strip()
            if row[st_col] is not None
            else ""
        )

        # STs must not be described as validated
        # species-specific assignments without review.

        mlst_data[genome] = {
            "MLST_Scheme": scheme or None,
            "MLST_ST": st if st not in ["", "-", "nan"] else None,
            "MLST_Typing_Status":
                "SCHEME_SPECIES_VALIDATION_REQUIRED"
                if st not in ["", "-", "nan"]
                else "UNASSIGNED"
        }

    mlst_wb.close()

    print("MLST records:", len(mlst_data))

else:

    print("MLST workbook unavailable.")
    print("Conventional ST fields will remain empty.")

# ==========================================================
# OPEN ORIGINAL MASTER WORKBOOK
# ==========================================================

print("\n[3] Loading integrated master workbook...")

wb = load_workbook(MASTER)

if SHEET not in wb.sheetnames:

    raise RuntimeError(
        f"Required sheet missing: {SHEET}"
    )

ws = wb[SHEET]

headers = {
    str(cell.value).strip(): cell.column
    for cell in ws[1]
    if cell.value is not None
}

if "Assembly_Accession" not in headers:

    raise RuntimeError(
        "Assembly_Accession column missing from master"
    )

# Do not silently replace existing typing data.

duplicates = [
    col for col in NEW_COLUMNS
    if col in headers
]

if duplicates:

    raise RuntimeError(
        "Typing columns already exist in the master: "
        + ", ".join(duplicates)
    )

original_columns = ws.max_column

column_positions = {}

for name in NEW_COLUMNS:

    column_number = ws.max_column + 1

    ws.cell(
        row=1,
        column=column_number,
        value=name
    )

    column_positions[name] = column_number

# ==========================================================
# ADD GENOME-LEVEL TYPING DATA
# ==========================================================

print("\n[4] Integrating 2129 genome records...")

master_accessions = set()

mlst_found = 0

for row_number in range(2, ws.max_row + 1):

    raw_id = ws.cell(
        row=row_number,
        column=headers["Assembly_Accession"]
    ).value

    genome = accession(raw_id)

    if genome in master_accessions:

        raise RuntimeError(
            f"Duplicate master accession: {genome}"
        )

    master_accessions.add(genome)

    if genome not in cgmlst_data:

        raise RuntimeError(
            f"Missing cgMLST record: {genome}"
        )

    record = cgmlst_data[genome].copy()

    if genome in mlst_data:

        record.update(mlst_data[genome])
        mlst_found += 1

    else:

        record.update({
            "MLST_Scheme": None,
            "MLST_ST": None,
            "MLST_Typing_Status":
                "NOT_AVAILABLE"
        })

    for name, column_number in column_positions.items():

        cell = ws.cell(
            row=row_number,
            column=column_number
        )

        cell.value = record.get(name)

        if name == "cgMLST_Recovery_Percent":
            cell.number_format = "0.000"

if len(master_accessions) != EXPECTED_GENOMES:

    raise RuntimeError(
        "Master contains an unexpected genome count"
    )

if master_accessions != set(cgmlst_data):

    raise RuntimeError(
        "Master and cgMLST accessions do not match"
    )

# ==========================================================
# RECORD METHODS AND LIMITATIONS
# ==========================================================

dictionary_name = "MLST_CGMLST_DATA_DICTIONARY"

if dictionary_name in wb.sheetnames:
    raise RuntimeError(
        "Typing dictionary worksheet already exists"
    )

dictionary = wb.create_sheet(dictionary_name)

definitions = [
    (
        "MLST_Scheme",
        "Conventional seven-locus MLST scheme used."
    ),
    (
        "MLST_ST",
        "Conventional MLST sequence type; blank if unavailable."
    ),
    (
        "MLST_Typing_Status",
        "Availability and interpretation status of conventional MLST."
    ),
    (
        "cgMLST_Scheme",
        "Study-specific candidate core allele schema; not a validated public scheme."
    ),
    (
        "cgMLST_Candidate_Loci",
        "Number of loci in the 95%-prevalence candidate panel."
    ),
    (
        "cgMLST_Exact_Calls",
        "Loci assigned an exact allele call."
    ),
    (
        "cgMLST_Inferred_Calls",
        "Loci assigned an inferred allele call."
    ),
    (
        "cgMLST_Missing_Ambiguous_Calls",
        "Loci without an accepted exact or inferred call."
    ),
    (
        "cgMLST_Callable_Loci",
        "Exact plus inferred allele calls."
    ),
    (
        "cgMLST_Recovery_Percent",
        "100 × callable loci / 2674 candidate core loci."
    ),
    (
        "cgMLST_Cluster",
        "Reserved for validated cgMLST cluster assignments."
    ),
    (
        "cgMLST_Cluster_Status",
        "Explains why a cgMLST cluster is not yet assigned."
    )
]

dictionary.append(["Column", "Definition"])

for item in definitions:
    dictionary.append(item)

dictionary.append([
    "IMPORTANT",
    "cgMLST inferred allele numbers were assigned independently "
    "across 22 batches. Do not calculate cross-batch allelic "
    "distances from the unharmonized matrix."
])

dictionary.append([
    "SCHEMA_LIMITATION",
    "The 2674 loci were selected from an initial 2766-locus "
    "candidate panel and require further orthology validation."
])

dictionary.column_dimensions["A"].width = 36
dictionary.column_dimensions["B"].width = 100
dictionary.freeze_panes = "A2"

# ==========================================================
# SAVE A NEW MASTER FILE
# ==========================================================

print("\n[5] Saving updated master workbook...")

temporary = OUTPUT.with_name(
    OUTPUT.stem + ".tmp.xlsx"
)

if temporary.exists():
    raise RuntimeError(
        f"Temporary output already exists: {temporary}"
    )

try:

    wb.save(temporary)

    os.replace(temporary, OUTPUT)

finally:

    wb.close()

# ==========================================================
# RESULTS
# ==========================================================

print("\n" + "=" * 75)
print("CITROBACTER MASTER INTEGRATION COMPLETED")
print("=" * 75)

print("Genomes integrated:", len(master_accessions))
print("Original master columns:", original_columns)
print("New typing columns:", len(NEW_COLUMNS))
print("Expected final columns:", original_columns + len(NEW_COLUMNS))

print("Conventional MLST records matched:", mlst_found)

recoveries = [
    x["cgMLST_Recovery_Percent"]
    for x in cgmlst_data.values()
]

print("Mean cgMLST recovery:",
      round(sum(recoveries)/len(recoveries), 3), "%")

print("Minimum cgMLST recovery:",
      min(recoveries), "%")

print("\nUpdated master:")
print(OUTPUT)

print("\nOriginal master preserved:")
print(MASTER)

print("=" * 75)

