#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
import json
import re
import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

MASTER = ROOT / (
    "01_METADATA/"
    "Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

BASE = ROOT / "06_GENOMIC_CHARACTERIZATION"

OUT = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER.xlsx"
)

EXPECTED = 2129

# ============================================================
# HELPERS
# ============================================================

def clean(value):
    if value is None:
        return ""
    if pd.isna(value):
        return ""
    text = str(value).strip()
    if text.lower() in ("nan", "none", "null", "na"):
        return ""
    return text


def unique_text(values):
    return "; ".join(sorted({
        x for x in (clean(v) for v in values) if x
    }))


def find_column(frame, candidates):
    normalized = {
        str(c).strip().lower(): c
        for c in frame.columns
    }
    for candidate in candidates:
        key = candidate.strip().lower()
        if key in normalized:
            return normalized[key]
    return None


def read_table(path):
    try:
        return pd.read_csv(
            path,
            sep="\t" if path.suffix == ".tsv" else ",",
            dtype=str,
            keep_default_na=False,
            low_memory=False
        )
    except pd.errors.EmptyDataError:
        raise RuntimeError(f"Empty output file: {path}")


def read_padloc(path):
    try:
        return pd.read_csv(
            path,
            dtype=str,
            keep_default_na=False
        )
    except pd.errors.EmptyDataError:
        raise RuntimeError(
            f"PADLOC output has no header: {path}"
        )


def success_path(tool, accession):
    return (
        BASE / tool / "results" /
        f"{accession}.success"
    )



def extract_replicons(payload):
    """
    PlasmidFinder v3.0.3 JSON parser.

    Replicon detections are stored under seq_regions.

    An empty seq_regions dictionary means that no
    replicons were detected.
    """

    if not isinstance(payload, dict):
        raise ValueError(
            "Invalid PlasmidFinder JSON root"
        )

    if payload.get("software_name") != "PlasmidFinder":
        raise ValueError(
            "Unexpected software_name in JSON"
        )

    if "seq_regions" not in payload:
        raise ValueError(
            "Missing seq_regions field"
        )

    regions = payload["seq_regions"]

    if not isinstance(regions, dict):
        raise ValueError(
            "seq_regions is not a dictionary"
        )

    hits = []

    for region_key, region in regions.items():

        if not isinstance(region, dict):
            raise ValueError(
                "Invalid seq_region record"
            )

        if region.get("type") != "seq_region":
            raise ValueError(
                "Unexpected seq_region record type"
            )

        name = str(
            region.get("name", "")
        ).strip()

        if not name:
            raise ValueError(
                "Replicon name missing"
            )

        record = {
            "Replicon_Result_Key": str(region_key),
            "Replicon_Group": str(
                region.get("ref_database", "")
            )
        }

        for key, value in region.items():

            if isinstance(value, (dict, list)):
                continue

            record[str(key)] = value

        # Replicon_Name is a stable standardized field.
        record["Replicon_Name"] = name

        hits.append(record)

    return hits


def replicon_name(hit):
    return str(
        hit.get("Replicon_Name")
        or hit.get("name")
        or ""
    ).strip()


# ============================================================
# LOAD ORIGINAL MASTER
# ============================================================

print("=" * 75)
print("CITROBACTER FINAL INTEGRATED GENOMIC MASTER")
print("=" * 75)

master = pd.read_excel(
    MASTER,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

assert len(master) == EXPECTED

assert (
    master["Assembly_Accession"].nunique()
    == EXPECTED
)

print("Original genomes:", len(master))
print("Original metadata columns:", len(master.columns))

accessions = master[
    "Assembly_Accession"
].tolist()

# ============================================================
# VERIFY COMPLETION
# ============================================================

print("\n[1] Checking all success markers")

for tool in (
    "AMRFinderPlus",
    "PADLOC",
    "PlasmidFinder"
):
    missing = [
        acc for acc in accessions
        if not success_path(tool, acc).is_file()
    ]

    print(
        f"{tool}: "
        f"{EXPECTED-len(missing)}/{EXPECTED}"
    )

    if missing:
        raise RuntimeError(
            f"{tool}: {len(missing)} missing markers. "
            f"First: {missing[:5]}"
        )

# ============================================================
# AMRFINDERPLUS
# ============================================================

print("\n[2] Integrating AMRFinderPlus")

amr_rows = []
amr_summary = {}

for index, accession in enumerate(accessions, 1):

    path = (
        BASE / "AMRFinderPlus/results" /
        f"{accession}_amrfinder.tsv"
    )

    if not path.is_file():
        raise FileNotFoundError(path)

    frame = read_table(path)

    type_col = find_column(
        frame,
        ["Type", "Element type"]
    )

    gene_col = find_column(
        frame,
        ["Element symbol", "Gene symbol"]
    )

    class_col = find_column(
        frame,
        ["Class"]
    )

    if not all([type_col, gene_col, class_col]):
        raise RuntimeError(
            f"Unexpected AMRFinderPlus columns: {path}"
        )

    frame.insert(
        0,
        "Assembly_Accession",
        accession
    )

    amr_rows.append(frame)

    amr_only = frame[
        frame[type_col].astype(str).str.upper()
        == "AMR"
    ]

    genes = unique_text(amr_only[gene_col])
    classes = unique_text(amr_only[class_col])

    amr_summary[accession] = {
        "AMR_Hit_Count": len(amr_only),
        "AMR_Unique_Gene_Count": len({
            clean(x) for x in amr_only[gene_col]
            if clean(x)
        }),
        "AMR_Class_Count": len({
            clean(x) for x in amr_only[class_col]
            if clean(x)
        }),
        "AMR_Genes": genes,
        "AMR_Classes": classes,
        "AMRFinder_All_Element_Count": len(frame)
    }

    if index % 500 == 0:
        print("AMRFinderPlus:", index, "/", EXPECTED)

amr_detail = pd.concat(
    amr_rows,
    ignore_index=True
)

amr_summary_df = pd.DataFrame.from_dict(
    amr_summary,
    orient="index"
)

amr_summary_df.index.name = "Assembly_Accession"

# ============================================================
# PADLOC
# ============================================================

print("\n[3] Integrating PADLOC")

padloc_rows = []
padloc_summary = {}

for index, accession in enumerate(accessions, 1):

    directory = (
        BASE / "PADLOC/results" /
        accession
    )

    candidates = list(
        directory.glob("*_padloc.csv")
    )

    if len(candidates) != 1:
        raise RuntimeError(
            f"Expected one PADLOC CSV for {accession}, "
            f"found {len(candidates)}"
        )

    frame = read_padloc(candidates[0])

    if len(frame):
        frame.insert(
            0,
            "Assembly_Accession",
            accession
        )
        padloc_rows.append(frame)

    system_col = find_column(
        frame,
        [
            "system",
            "system.name",
            "system_name"
        ]
    )

    system_id_col = find_column(
        frame,
        [
            "system.number",
            "system_number",
            "system.id",
            "system_id"
        ]
    )

    # PADLOC produces gene-level records. The number
    # of rows is not the defense-system count.

    systems = []

    if system_col:
        systems = [
            clean(v)
            for v in frame[system_col]
            if clean(v)
        ]

    system_ids = set()

    if system_id_col:
        system_ids = {
            clean(v)
            for v in frame[system_id_col]
            if clean(v) and clean(v) not in ("0", "-")
        }

    padloc_summary[accession] = {
        "PADLOC_Defense_Gene_Hits": len(frame),
        "PADLOC_Defense_System_Count": (
            len(system_ids) if system_id_col else None
        ),
        "PADLOC_System_Type_Count": len(set(systems)),
        "PADLOC_System_Types": unique_text(systems),
        "PADLOC_System_Identifiers": unique_text(
            system_ids
        )
    }

    if index % 500 == 0:
        print("PADLOC:", index, "/", EXPECTED)

padloc_detail = (
    pd.concat(padloc_rows, ignore_index=True)
    if padloc_rows else pd.DataFrame()
)

padloc_summary_df = pd.DataFrame.from_dict(
    padloc_summary,
    orient="index"
)

padloc_summary_df.index.name = "Assembly_Accession"

# ============================================================
# PLASMIDFINDER
# ============================================================

print("\n[4] Integrating PlasmidFinder")

plasmid_rows = []
plasmid_summary = {}
unrecognized = []

for index, accession in enumerate(accessions, 1):

    path = (
        BASE / "PlasmidFinder/results" /
        accession /
        "plasmidfinder_results.json"
    )

    if not path.is_file():
        raise FileNotFoundError(path)

    with path.open() as handle:
        payload = json.load(handle)

    try:
        hits = extract_replicons(payload)
    except ValueError as exc:
        unrecognized.append(
            (accession, str(exc))
        )
        continue

    names = []

    for hit in hits:

        name = replicon_name(hit)
        names.append(name)

        plasmid_rows.append({
            "Assembly_Accession": accession,
            "Replicon_Name": name,
            **hit
        })

    plasmid_summary[accession] = {
        "Plasmid_Replicon_Hits": len(hits),
        "Plasmid_Unique_Replicon_Count": len({
            x for x in names if x
        }),
        "Plasmid_Replicon_Names": unique_text(names),
        "Plasmid_Replicon_Present": int(bool(hits))
    }

    if index % 500 == 0:
        print("PlasmidFinder:", index, "/", EXPECTED)

if unrecognized:
    print("\nPLASMIDFINDER JSON SCHEMA NEEDS REVIEW")

    for accession, message in unrecognized[:10]:
        print(accession, message)

    raise RuntimeError(
        f"{len(unrecognized)} PlasmidFinder results "
        "could not be interpreted safely. "
        "The master was not written."
    )

plasmid_detail = pd.DataFrame(plasmid_rows)

plasmid_summary_df = pd.DataFrame.from_dict(
    plasmid_summary,
    orient="index"
)

plasmid_summary_df.index.name = "Assembly_Accession"

# ============================================================
# MERGE ALL DATA
# ============================================================

print("\n[5] Creating the integrated master")

final = master.copy()

for summary in (
    amr_summary_df,
    padloc_summary_df,
    plasmid_summary_df
):

    final = final.merge(
        summary.reset_index(),
        on="Assembly_Accession",
        how="left",
        validate="one_to_one"
    )

# ============================================================
# QUALITY CONTROL
# ============================================================

assert len(final) == EXPECTED

assert (
    final["Assembly_Accession"].nunique()
    == EXPECTED
)

assert all(
    final["Assembly_Accession"]
    == master["Assembly_Accession"]
)

for column in master.columns:
    assert final[column].equals(master[column]), (
        f"Original metadata changed: {column}"
    )

new_columns = [
    x for x in final.columns
    if x not in master.columns
]

for column in new_columns:
    if final[column].isna().any():
        if column != "PADLOC_Defense_System_Count":
            raise RuntimeError(
                f"Missing integrated values: {column}"
            )

# PADLOC must provide a usable system identifier
# before claiming genome-level system counts.
if final["PADLOC_Defense_System_Count"].isna().any():
    print(
        "WARNING: Some PADLOC outputs lack a recognized "
        "system ID column. Their system counts remain "
        "blank rather than being incorrectly inferred."
    )

qc = pd.DataFrame([
    ["Total genomes", len(final)],
    ["Unique assembly accessions",
     final["Assembly_Accession"].nunique()],
    ["Original metadata columns", len(master.columns)],
    ["New genomic columns", len(new_columns)],
    ["AMRFinderPlus completed", EXPECTED],
    ["PADLOC completed", EXPECTED],
    ["PlasmidFinder completed", EXPECTED],
    ["AMR detections", final["AMR_Hit_Count"].sum()],
    ["PADLOC gene hits",
     final["PADLOC_Defense_Gene_Hits"].sum()],
    ["Plasmid replicon detections",
     final["Plasmid_Replicon_Hits"].sum()]
], columns=["QC_Measure", "Value"])

dictionary = pd.DataFrame([
    ["AMR_Hit_Count",
     "Number of AMR-type AMRFinderPlus records."],
    ["AMR_Unique_Gene_Count",
     "Distinct AMR gene symbols per genome."],
    ["AMR_Class_Count",
     "Distinct AMR classes per genome."],
    ["AMR_Genes",
     "Semicolon-separated AMR gene symbols."],
    ["AMR_Classes",
     "Semicolon-separated antimicrobial classes."],
    ["AMRFinder_All_Element_Count",
     "All reported AMRFinderPlus elements."],
    ["PADLOC_Defense_Gene_Hits",
     "Gene-level PADLOC detection rows."],
    ["PADLOC_Defense_System_Count",
     "Distinct nonempty PADLOC system identifiers."],
    ["PADLOC_System_Type_Count",
     "Distinct PADLOC system categories."],
    ["PADLOC_System_Types",
     "PADLOC system categories detected."],
    ["PADLOC_System_Identifiers",
     "Distinct PADLOC system identifiers."],
    ["Plasmid_Replicon_Hits",
     "Number of PlasmidFinder replicon hits."],
    ["Plasmid_Unique_Replicon_Count",
     "Number of distinct replicon names."],
    ["Plasmid_Replicon_Names",
     "Detected plasmid replicon names."],
    ["Plasmid_Replicon_Present",
     "1 if one or more replicons were detected; else 0."]
], columns=["Variable", "Definition"])

# ============================================================
# WRITE WORKBOOK
# ============================================================

print("\n[6] Writing final Excel workbook")

OUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

with pd.ExcelWriter(
    OUT,
    engine="openpyxl"
) as writer:

    sheets = {
        "FINAL_INTEGRATED_MASTER": final,
        "AMRFINDER_ALL_DETECTIONS": amr_detail,
        "PADLOC_ALL_DETECTIONS": padloc_detail,
        "PLASMID_ALL_DETECTIONS": plasmid_detail,
        "QUALITY_CONTROL": qc,
        "DATA_DICTIONARY": dictionary
    }

    for sheet_name, frame in sheets.items():

        print(
            "Writing:",
            sheet_name,
            "Rows:",
            len(frame)
        )

        frame.to_excel(
            writer,
            sheet_name=sheet_name,
            index=False
        )

        worksheet = writer.sheets[sheet_name]

        worksheet.freeze_panes = "B2"

        if worksheet.max_column > 0:
            worksheet.auto_filter.ref = worksheet.dimensions

        for cell in worksheet[1]:
            cell.font = cell.font.copy(
                bold=True,
                color="FFFFFF"
            )
            cell.fill = cell.fill.copy(
                fgColor="17365D",
                patternType="solid"
            )

        for column_cells in worksheet.columns:

            letter = column_cells[0].column_letter

            header = str(column_cells[0].value or "")

            width = min(
                max(len(header) + 3, 15),
                35
            )

            worksheet.column_dimensions[
                letter
            ].width = width

# ============================================================
# FINAL VALIDATION
# ============================================================

print("\n" + "=" * 75)
print("CITROBACTER MASTER INTEGRATION COMPLETED")
print("=" * 75)

print("Genomes:", len(final))
print("Original metadata columns:", len(master.columns))
print("Added genomic columns:", len(new_columns))
print("Final columns:", len(final.columns))
print("AMR detections:", len(amr_detail))
print("PADLOC detection rows:", len(padloc_detail))
print("Plasmid replicon detections:", len(plasmid_detail))
print("Output:", OUT)

print("\nOriginal master file was not modified.")
print("=" * 75)

