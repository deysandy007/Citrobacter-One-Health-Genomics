#!/usr/bin/env python3

from pathlib import Path
import re
import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")
OUT = ROOT / "12_LAST_RESORT_AMR_SNP"
OUT.mkdir(parents=True, exist_ok=True)

MASTER = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

AMR_DIR = ROOT / (
    "06_GENOMIC_CHARACTERIZATION/AMRFinderPlus/results"
)

PADLOC_DIR = ROOT / (
    "06_GENOMIC_CHARACTERIZATION/PADLOC/results"
)

OUTPUT = OUT / "Citrobacter_2129_LAST_RESORT_ARG_MASTER.xlsx"

ACCESSION_RE = re.compile(r"GC[AF]_\d+\.\d+", re.I)

def accession(value):
    match = ACCESSION_RE.search(str(value))
    return match.group(0).upper() if match else None

def find_column(df, options):
    normalized = {
        re.sub(r"[^a-z0-9]", "", str(c).lower()): c
        for c in df.columns
    }
    for option in options:
        key = re.sub(r"[^a-z0-9]", "", option.lower())
        if key in normalized:
            return normalized[key]
    return None

def classify(symbol):
    """
    Conservative determinant categories.

    Do not equate detection with phenotypic resistance.
    """
    raw = str(symbol).strip()
    s = raw.lower().replace(" ", "")

    # Colistin: acquired phosphoethanolamine transferases
    if re.match(r"^mcr(?:-|_)?(?:[1-9]|10)(?:$|[-_.0-9])", s):
        return "COLISTIN", "Acquired mcr determinant"

    # Carbapenemases: major clinically important families
    if re.match(r"^bla(?:ndm|kpc|vim|imp)(?:[-_0-9]|$)", s):
        return "CARBAPENEM", "Major carbapenemase"

    # OXA-48-like: specified clinically relevant alleles
    oxa48_like = {
        48, 54, 162, 163, 181, 204, 232,
        244, 245, 247, 370, 405, 436,
        438, 484, 505, 514, 515, 517,
        519, 535, 546
    }

    ox = re.match(r"^blaoxa[-_]?(\d+)(?:$|[-_.])", s)
    if ox and int(ox.group(1)) in oxa48_like:
        return "CARBAPENEM", "OXA-48-like carbapenemase"

    # GES alleles must be interpreted individually.
    if re.match(r"^blages(?:[-_0-9]|$)", s):
        return "REVIEW", "GES family: allele-specific review"

    # Acquired tigecycline resistance-associated determinants.
    if re.match(r"^tet[\(_-]?x[\)_-]?(?:\d+)?$", s):
        return "TIGECYCLINE", "Tet(X) family"

    if re.match(r"^(tmexc|tmexd|toprj)\d*(?:[-_.].*)?$", s):
        return "TIGECYCLINE", "tmexCD-toprJ component"

    # These are relevant resistance backgrounds, not
    # evidence of cefiderocol resistance by themselves.
    if re.match(r"^bla(?:cmy|ctx-m|shv|tem|act|dha|fox|mir)", s):
        return "CONTEXT", "Beta-lactamase background"

    return None, None


print("=" * 75)
print("CITROBACTER — LAST-RESORT ARG MASTER")
print("=" * 75)

print("\n[1] Reading 2,129-genome master")

master = pd.read_excel(
    MASTER,
    sheet_name="FINAL_INTEGRATED_MASTER"
)

id_col = find_column(master, ["Assembly_Accession"])
species_col = find_column(master, ["Species"])
country_col = find_column(
    master,
    ["Country", "Collection_Country", "Country_of_Origin"]
)

if id_col is None:
    raise RuntimeError("Assembly_Accession column missing")

master["_ID"] = master[id_col].map(accession)

if len(master) != 2129:
    raise RuntimeError(
        f"Expected 2129 master rows, found {len(master)}"
    )

if master["_ID"].isna().any() or master["_ID"].duplicated().any():
    raise RuntimeError("Invalid or duplicate genome accessions")

genomes = set(master["_ID"])

print("Study genomes:", len(genomes))

print("\n[2] Reading existing AMRFinderPlus outputs")

result_files = list(AMR_DIR.glob("*_amrfinder.tsv"))

print("AMRFinderPlus files in results directory:", len(result_files))

hits = []
completed = set()
failed_files = []

for i, path in enumerate(sorted(result_files), 1):

    genome = accession(path.name)

    if genome not in genomes:
        continue

    try:
        table = pd.read_csv(path, sep="\t", dtype=str)
    except Exception as exc:
        failed_files.append((path.name, str(exc)))
        continue

    completed.add(genome)

    if table.empty:
        continue

    symbol_col = find_column(
        table,
        ["Element symbol", "Gene symbol", "Gene"]
    )

    if symbol_col is None:
        failed_files.append(
            (path.name, "Element symbol column missing")
        )
        continue

    for _, row in table.iterrows():

        symbol = row.get(symbol_col, "")
        group, mechanism = classify(symbol)

        if group is None:
            continue

        record = {
            "Assembly_Accession": genome,
            "Antibiotic_Group": group,
            "Gene": symbol,
            "Interpretation": mechanism,
        }

        for original in table.columns:
            record[original] = row[original]

        hits.append(record)

    if i % 500 == 0:
        print(f"Files processed: {i}", flush=True)

print("Genomes with readable AMRFinder results:", len(completed))
print("Relevant ARG annotations:", len(hits))

missing = sorted(genomes - completed)

# A detected family indicates a genomic determinant, not
# verified clinical susceptibility or phenotypic resistance.
hits_df = pd.DataFrame(hits)

if hits_df.empty:
    hits_df = pd.DataFrame(columns=[
        "Assembly_Accession",
        "Antibiotic_Group",
        "Gene",
        "Interpretation"
    ])

print("\n[3] Building genome-level resistance profiles")

summary = master[["_ID"]].copy()

summary = summary.rename(
    columns={"_ID": "Assembly_Accession"}
)

if species_col:
    summary["Species"] = master[species_col].values

if country_col:
    summary["Country"] = master[country_col].values

groups = ["COLISTIN", "CARBAPENEM", "TIGECYCLINE", "REVIEW", "CONTEXT"]

for group in groups:

    subset = hits_df[
        hits_df["Antibiotic_Group"] == group
    ]

    gene_map = (
        subset.groupby("Assembly_Accession")["Gene"]
        .agg(lambda x: "; ".join(sorted(set(x.dropna()))))
        .to_dict()
    )

    summary[group + "_Genes"] = (
        summary["Assembly_Accession"]
        .map(gene_map)
        .fillna("")
    )

    summary[group + "_Gene_Count"] = (
        summary[group + "_Genes"]
        .map(
            lambda x: len(x.split("; ")) if x else 0
        )
    )

summary["AMRFinder_Result_Available"] = (
    summary["Assembly_Accession"].isin(completed)
)

print("\n[4] Preparing gene prevalence")

if not hits_df.empty:

    prevalence = (
        hits_df[
            ["Assembly_Accession", "Antibiotic_Group", "Gene"]
        ]
        .drop_duplicates()
        .groupby(["Antibiotic_Group", "Gene"])
        .agg(
            Genomes=("Assembly_Accession", "nunique")
        )
        .reset_index()
        .sort_values(
            ["Antibiotic_Group", "Genomes"],
            ascending=[True, False]
        )
    )

    prevalence["Prevalence_Percent"] = (
        100 * prevalence["Genomes"] / len(genomes)
    ).round(3)

else:
    prevalence = pd.DataFrame(columns=[
        "Antibiotic_Group", "Gene",
        "Genomes", "Prevalence_Percent"
    ])

print("\n[5] Checking available protein FASTAs")

protein_files = {}

for path in PADLOC_DIR.glob("results_not_a_real_directory"):
    pass

for path in PADLOC_DIR.glob("*/*.faa"):

    genome = accession(path.name)

    if genome in genomes:
        protein_files.setdefault(genome, str(path))

summary["Protein_FASTA_Available"] = (
    summary["Assembly_Accession"].isin(protein_files)
)

summary["Protein_FASTA_Path"] = (
    summary["Assembly_Accession"]
    .map(protein_files)
    .fillna("")
)

qc = pd.DataFrame([
    ["Study genomes", len(genomes)],
    ["AMRFinder results matched", len(completed)],
    ["AMRFinder results missing", len(missing)],
    ["Relevant ARG annotations", len(hits_df)],
    ["Protein FASTAs matched", len(protein_files)],
    ["Unreadable AMRFinder files", len(failed_files)]
], columns=["Metric", "Value"])

missing_df = pd.DataFrame({
    "Missing_AMRFinder_Assembly": missing
})

failed_df = pd.DataFrame(
    failed_files,
    columns=["File", "Error"]
)

print("\n[6] Writing final workbook")

with pd.ExcelWriter(
    OUTPUT,
    engine="openpyxl"
) as writer:

    summary.to_excel(
        writer,
        sheet_name="GENOME_LEVEL_MASTER",
        index=False
    )

    hits_df.to_excel(
        writer,
        sheet_name="LAST_RESORT_ARG_HITS",
        index=False
    )

    prevalence.to_excel(
        writer,
        sheet_name="GENE_PREVALENCE",
        index=False
    )

    qc.to_excel(
        writer,
        sheet_name="DATASET_QC",
        index=False
    )

    missing_df.to_excel(
        writer,
        sheet_name="MISSING_AMRFINDER",
        index=False
    )

    failed_df.to_excel(
        writer,
        sheet_name="UNREADABLE_FILES",
        index=False
    )

print("\n" + "=" * 75)
print("LAST-RESORT ARG MASTER COMPLETED")
print("=" * 75)

print(qc.to_string(index=False))

print("\nARG GROUP COUNTS:")

if not hits_df.empty:
    print(
        hits_df.groupby("Antibiotic_Group")[
            "Assembly_Accession"
        ].nunique().to_string()
    )

print("\nOUTPUT:")
print(OUTPUT)

print("\nNOTE:")
print("This is an acquired-gene screen, not a protein SNP analysis.")
print("Chromosomal protein comparisons are the next stage.")
print("=" * 75)

