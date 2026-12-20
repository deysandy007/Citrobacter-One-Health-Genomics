#!/usr/bin/env python3

from pathlib import Path
from collections import Counter, defaultdict
import pandas as pd
from Bio import SeqIO

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

BASE = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN"
)

INPUT = BASE / (
    "02_HOMOLOG_SCREEN/"
    "Citrobacter_COLISTIN_HOMOLOGS_ALL_2129.xlsx"
)

OUT = BASE / "04_PROTEIN_SNP"
OUT.mkdir(parents=True, exist_ok=True)

OUTPUT = OUT / (
    "Citrobacter_2129_CHROMOSOMAL_COLISTIN_PROTEIN_SNP_CORRECTED.xlsx"
)

REF_FASTA = OUT / (
    "Citrobacter_SPECIES_MODAL_COLISTIN_REFERENCES_CORRECTED.faa"
)

GENES = ["pmrA", "pmrB", "phoP", "phoQ", "mgrB"]

MIN_SPECIES_GENOMES = 10
MIN_REFERENCE_SEQUENCES = 5

print("=" * 76)
print("CITROBACTER — CHROMOSOMAL COLISTIN PROTEIN VARIATION")
print("=" * 76)

print("\n[1] Loading homolog assignments")

hits = pd.read_excel(
    INPUT,
    sheet_name="BEST_HOMOLOG_CANDIDATES"
)

genomes = pd.read_excel(
    INPUT,
    sheet_name="GENOME_LEVEL"
)

print("Genomes:", len(genomes))
print("Candidate proteins:", len(hits))

if len(genomes) != 2129:
    raise RuntimeError("Expected 2129 study genomes")

required = [
    "Genome", "Species", "Target_Gene",
    "Protein_ID", "Protein_FASTA_Path",
    "Identity_Percent", "Query_Coverage",
    "Subject_Coverage"
]

for column in required:
    if column not in hits.columns:
        raise RuntimeError(f"Missing column: {column}")

# ----------------------------------------------------
# 2. QC
# ----------------------------------------------------

print("\n[2] Applying protein quality filters")

for col in [
    "Identity_Percent",
    "Query_Coverage",
    "Subject_Coverage"
]:
    hits[col] = pd.to_numeric(
        hits[col], errors="coerce"
    )

hits["QC_Pass"] = (
    (hits["Identity_Percent"] >= 85)
    & (hits["Query_Coverage"] >= 0.90)
    & (hits["Subject_Coverage"] >= 0.90)
)

# MgrB is short and divergent.
# Treat these matches as candidate homologs.
mgrb = hits["Target_Gene"] == "mgrB"

hits.loc[mgrb, "QC_Pass"] = (
    (hits.loc[mgrb, "Identity_Percent"] >= 70)
    & (hits.loc[mgrb, "Query_Coverage"] >= 0.85)
    & (hits.loc[mgrb, "Subject_Coverage"] >= 0.85)
)

# The previous BLAST screen used competing reference
# sequences without definitive reciprocal orthology
# testing. Therefore passing QC is only provisional.

hits["QC_Status"] = "REVIEW_ALIGNMENT"

hits.loc[
    hits["QC_Pass"],
    "QC_Status"
] = "PASS_SEQUENCE_QC_ORTHOLOGY_PROVISIONAL"

print("Passing sequence QC:", int(hits["QC_Pass"].sum()))

# ----------------------------------------------------
# 3. EXTRACT PROTEINS
# ----------------------------------------------------

print("\n[3] Extracting selected protein sequences")

proteins = {}
extraction_failures = []

for genome, group in hits.groupby("Genome", sort=True):

    path = Path(str(group.iloc[0]["Protein_FASTA_Path"]))

    if not path.is_file():

        for _, row in group.iterrows():
            extraction_failures.append({
                "Genome": genome,
                "Gene": row["Target_Gene"],
                "Reason": "Protein FASTA missing"
            })

        continue

    wanted = set(group["Protein_ID"].astype(str))

    found = {}

    try:

        for record in SeqIO.parse(str(path), "fasta"):
            if record.id in wanted:
                found[record.id] = str(record.seq).upper()

    except Exception as exc:

        extraction_failures.append({
            "Genome": genome,
            "Gene": "ALL",
            "Reason": str(exc)
        })

        continue

    for _, row in group.iterrows():

        protein_id = str(row["Protein_ID"])
        gene = str(row["Target_Gene"])

        sequence = found.get(protein_id)

        # Prodigal may append a terminal translation stop.
        # Remove only that terminal symbol; preserve internal stops.
        if sequence is not None:
            sequence = sequence.removesuffix("*")

        if sequence is None:
            extraction_failures.append({
                "Genome": genome,
                "Gene": gene,
                "Reason": "Selected protein not found"
            })
            continue

        # Reject proteins with ambiguous residues or stops.
        if not sequence or not set(sequence).issubset(
            set("ACDEFGHIKLMNPQRSTVWY")
        ):
            extraction_failures.append({
                "Genome": genome,
                "Gene": gene,
                "Reason": "Ambiguous protein sequence"
            })
            continue

        proteins[(genome, gene)] = sequence

print("Protein sequences retrieved:", len(proteins))
print("Extraction failures:", len(extraction_failures))

# ----------------------------------------------------
# 4. SPECIES-SPECIFIC MODAL REFERENCES
# ----------------------------------------------------

print("\n[4] Selecting species-specific study references")

species_counts = genomes["Species"].value_counts().to_dict()

references = {}
reference_rows = []

for (species, gene), group in hits.groupby(
    ["Species", "Target_Gene"]
):

    if species_counts.get(species, 0) < MIN_SPECIES_GENOMES:
        continue

    candidates = []

    for _, row in group.iterrows():

        if not row["QC_Pass"]:
            continue

        sequence = proteins.get(
            (row["Genome"], gene)
        )

        if sequence:
            candidates.append(sequence)

    if len(candidates) < MIN_REFERENCE_SEQUENCES:
        continue

    counts = Counter(candidates)

    modal, modal_count = counts.most_common(1)[0]

    references[(species, gene)] = modal

    reference_rows.append({
        "Species": species,
        "Gene": gene,
        "Reference_Type": "Study species-modal protein",
        "Reference_Length": len(modal),
        "Reference_Observations": modal_count,
        "Total_Eligible_Proteins": len(candidates),
        "Distinct_Protein_Sequences": len(counts),
        "Reference_Status": (
            "Exploratory, not phenotype-validated"
        )
    })

reference_df = pd.DataFrame(reference_rows)

print("Species-gene references:", len(references))

with REF_FASTA.open("w") as handle:

    for (species, gene), sequence in sorted(
        references.items()
    ):

        label = species.replace(" ", "_") + "|" + gene

        handle.write(f">{label}|SPECIES_MODAL\n")

        for i in range(0, len(sequence), 80):
            handle.write(sequence[i:i+80] + "\n")

# ----------------------------------------------------
# 5. IDENTIFY AMINO-ACID SUBSTITUTIONS
# ----------------------------------------------------

print("\n[5] Comparing complete proteins within species")

mutation_records = []
protein_results = []

for _, row in hits.iterrows():

    genome = row["Genome"]
    species = row["Species"]
    gene = row["Target_Gene"]

    sequence = proteins.get((genome, gene))

    reference = references.get((species, gene))

    result = {
        "Genome": genome,
        "Species": species,
        "Country": row.get("Country", ""),
        "Gene": gene,
        "Protein_ID": row["Protein_ID"],
        "Reference_Type": "Species modal sequence",
        "Reference_Length": (
            len(reference) if reference else None
        ),
        "Protein_Length": (
            len(sequence) if sequence else None
        ),
        "Identity_Percent": row["Identity_Percent"],
        "Query_Coverage": row["Query_Coverage"],
        "Subject_Coverage": row["Subject_Coverage"],
        "Sequence_QC": row["QC_Status"],
        "Substitution_Count": None,
        "Mutation_Status": ""
    }

    if sequence is None:

        result["Mutation_Status"] = (
            "PROTEIN_EXTRACTION_FAILED"
        )

    elif reference is None:

        result["Mutation_Status"] = (
            "NO_SPECIES_MODAL_REFERENCE"
        )

    elif not row["QC_Pass"]:

        result["Mutation_Status"] = (
            "FAILED_SEQUENCE_QC"
        )

    elif len(sequence) != len(reference):

        result["Mutation_Status"] = (
            "LENGTH_DIFFERENCE_REQUIRES_ALIGNMENT"
        )

    else:

        substitutions = []

        for pos, (ref_aa, alt_aa) in enumerate(
            zip(reference, sequence),
            start=1
        ):

            if ref_aa == alt_aa:
                continue

            mutation = f"{ref_aa}{pos}{alt_aa}"

            substitutions.append(mutation)

            mutation_records.append({
                "Genome": genome,
                "Species": species,
                "Country": row.get("Country", ""),
                "Gene": gene,
                "Protein_ID": row["Protein_ID"],
                "Reference_Type": "Species modal",
                "Reference_AA": ref_aa,
                "Position": pos,
                "Alternative_AA": alt_aa,
                "AA_Change": mutation,
                "Interpretation": (
                    "Within-species protein polymorphism; "
                    "resistance association not established"
                )
            })

        result["Substitution_Count"] = len(substitutions)

        result["Mutation_Status"] = (
            "COMPLETE_SAME_LENGTH_PROTEIN"
        )

    protein_results.append(result)

protein_df = pd.DataFrame(protein_results)

mutation_columns = [
    "Genome", "Species", "Country",
    "Gene", "Protein_ID",
    "Reference_Type", "Reference_AA",
    "Position", "Alternative_AA",
    "AA_Change", "Interpretation"
]

mutation_df = pd.DataFrame(
    mutation_records,
    columns=mutation_columns
)

print("Individual amino-acid substitutions:", len(mutation_df))

# ----------------------------------------------------
# 6. MUTATION FREQUENCIES
# ----------------------------------------------------

print("\n[6] Calculating within-species mutation prevalence")

if not mutation_df.empty:

    prevalence = (
        mutation_df.groupby(
            ["Species", "Gene", "AA_Change"]
        )
        .agg(
            Genomes_With_Variant=("Genome", "nunique")
        )
        .reset_index()
    )

    eligible = protein_df[
        protein_df["Mutation_Status"]
        == "COMPLETE_SAME_LENGTH_PROTEIN"
    ]

    denominators = (
        eligible.groupby(["Species", "Gene"])
        ["Genome"]
        .nunique()
        .reset_index(name="Eligible_Genomes")
    )

    prevalence = prevalence.merge(
        denominators,
        on=["Species", "Gene"],
        how="left"
    )

    prevalence["Prevalence_Percent"] = (
        100
        * prevalence["Genomes_With_Variant"]
        / prevalence["Eligible_Genomes"]
    ).round(3)

    prevalence = prevalence.sort_values(
        ["Species", "Gene", "Genomes_With_Variant"],
        ascending=[True, True, False]
    )

else:

    prevalence = pd.DataFrame(columns=[
        "Species", "Gene", "AA_Change",
        "Genomes_With_Variant",
        "Eligible_Genomes",
        "Prevalence_Percent"
    ])

# ----------------------------------------------------
# 7. QC SUMMARY
# ----------------------------------------------------

qc_summary = (
    protein_df.groupby(["Gene", "Mutation_Status"])
    .size()
    .reset_index(name="Protein_Count")
)

fail_df = pd.DataFrame(
    extraction_failures,
    columns=["Genome", "Gene", "Reason"]
)

print("\n[7] Saving Excel workbook")

# Ensure the workbook can accommodate every detail row.
# Excel has a limit of 1,048,576 rows per worksheet.
# If exceeded, preserve the complete detail as TSV.

detail_limit = 1_000_000

if len(mutation_df) > detail_limit:

    tsv = OUT / (
        "Citrobacter_CHROMOSOMAL_ALL_AA_SUBSTITUTIONS.tsv"
    )

    mutation_df.to_csv(
        tsv,
        sep="\t",
        index=False
    )

    excel_mutations = mutation_df.head(detail_limit)

    print(
        "Full mutation table exported separately:",
        tsv
    )

else:

    excel_mutations = mutation_df

with pd.ExcelWriter(
    OUTPUT,
    engine="openpyxl"
) as writer:

    protein_df.to_excel(
        writer,
        sheet_name="PROTEIN_LEVEL",
        index=False
    )

    excel_mutations.to_excel(
        writer,
        sheet_name="AA_SUBSTITUTIONS",
        index=False
    )

    prevalence.to_excel(
        writer,
        sheet_name="VARIANT_PREVALENCE",
        index=False
    )

    reference_df.to_excel(
        writer,
        sheet_name="SPECIES_MODAL_REFERENCES",
        index=False
    )

    qc_summary.to_excel(
        writer,
        sheet_name="QUALITY_SUMMARY",
        index=False
    )

    fail_df.to_excel(
        writer,
        sheet_name="EXTRACTION_FAILURES",
        index=False
    )

print("\n" + "=" * 76)
print("CHROMOSOMAL COLISTIN PROTEIN ANALYSIS COMPLETED")
print("=" * 76)

print("\nQC SUMMARY")
print(qc_summary.to_string(index=False))

print("\nTOTALS")
print("Genomes in study:", len(genomes))
print("Selected protein assignments:", len(hits))
print("Extracted proteins:", len(proteins))
print("Species-specific reference sets:", len(references))
print("Amino-acid substitution records:", len(mutation_df))
print("Extraction failures:", len(extraction_failures))

print("\nOUTPUT:")
print(OUTPUT)

print("\nREFERENCE FASTA:")
print(REF_FASTA)

print("\nINTERPRETATION:")
print(
    "These are exploratory within-species amino-acid "
    "polymorphisms."
)
print(
    "Orthology and resistance effects require "
    "further validation."
)
print(
    "Different-length proteins and small species groups "
    "are retained separately for review."
)

print("=" * 76)

