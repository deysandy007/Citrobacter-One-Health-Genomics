#!/usr/bin/env python3

from pathlib import Path
from collections import Counter, defaultdict
import gzip
import re

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")
OUT = ROOT / "12_LAST_RESORT_AMR_SNP/02_PROTEIN_VARIANTS"
OUT.mkdir(parents=True, exist_ok=True)

ARG_BOOK = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "Citrobacter_2129_LAST_RESORT_ARG_MASTER.xlsx"
)

MASTER = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

METADATA = ROOT / (
    "01_METADATA/"
    "Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

ACCESSION = re.compile(r"GC[AF]_\d+\.\d+", re.I)

GROUPS = {
    "CARBAPENEM",
    "COLISTIN",
    "TIGECYCLINE",
    "REVIEW"
}


def genome_id(value):
    match = ACCESSION.search(str(value))
    return match.group(0).upper() if match else None


def norm(value):
    return re.sub(r"[^a-z0-9]", "", str(value).lower())


def find_column(frame, names):
    lookup = {norm(c): c for c in frame.columns}
    for name in names:
        if norm(name) in lookup:
            return lookup[norm(name)]
    return None


def open_fasta(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def existing_path(value):
    if pd.isna(value):
        return None

    path = Path(str(value).strip())

    if path.is_file():
        return path

    return None


print("=" * 74)
print("CITROBACTER | LAST-RESORT ARG PROTEIN VARIATION")
print("=" * 74)

print("\n[1] Loading AMRFinderPlus annotations")

hits = pd.read_excel(
    ARG_BOOK,
    sheet_name="LAST_RESORT_ARG_HITS",
    dtype=str
)

hits = hits[
    hits["Antibiotic_Group"].isin(GROUPS)
].copy()

print("Selected annotations:", len(hits))

print("\n[2] Resolving genome FASTA paths")

paths = {}

for workbook, sheet in [
    (MASTER, "FINAL_INTEGRATED_MASTER"),
    (METADATA, "FINAL_MASTER")
]:

    if not workbook.is_file():
        continue

    frame = pd.read_excel(
        workbook,
        sheet_name=sheet
    )

    id_col = find_column(
        frame,
        ["Assembly_Accession"]
    )

    fasta_col = find_column(
        frame,
        ["FASTA_Path", "Genome_FASTA_Path",
         "Assembly_FASTA_Path", "FNA_Path"]
    )

    if id_col is None or fasta_col is None:
        continue

    for _, row in frame.iterrows():

        gid = genome_id(row[id_col])
        path = existing_path(row[fasta_col])

        if gid and path:
            paths[gid] = path

print("Resolved genome FASTAs:", len(paths))

if len(paths) < 2000:
    raise RuntimeError(
        "Fewer than 2000 genome FASTA paths resolved. "
        "Check FASTA_Path in the master/metadata workbooks."
    )

required = [
    "Assembly_Accession",
    "Antibiotic_Group",
    "Gene",
    "Contig id",
    "Start",
    "Stop",
    "Strand"
]

for col in required:
    if col not in hits.columns:
        raise RuntimeError(f"Missing column: {col}")

print("\n[3] Extracting coding sequences")

metadata = pd.read_excel(
    ARG_BOOK,
    sheet_name="GENOME_LEVEL_MASTER",
    dtype=str
)

metadata = metadata.set_index("Assembly_Accession")

records = []
failures = []
protein_sequences = {}

grouped = hits.groupby("Assembly_Accession", sort=True)

for index, (gid, rows) in enumerate(grouped, 1):

    fasta = paths.get(gid)

    if fasta is None:
        for _, row in rows.iterrows():
            failures.append({
                "Genome": gid,
                "Gene": row["Gene"],
                "Reason": "Genome FASTA unavailable"
            })
        continue

    requested = set(rows["Contig id"].dropna().astype(str))

    contigs = {}

    try:
        with open_fasta(fasta) as handle:
            for seq_record in SeqIO.parse(handle, "fasta"):
                if seq_record.id in requested:
                    contigs[seq_record.id] = seq_record.seq
    except Exception as exc:
        for _, row in rows.iterrows():
            failures.append({
                "Genome": gid,
                "Gene": row["Gene"],
                "Reason": f"FASTA read error: {exc}"
            })
        continue

    for row_index, row in rows.iterrows():

        gene = str(row["Gene"])
        contig_id = str(row["Contig id"])

        if contig_id not in contigs:
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": f"Contig not found: {contig_id}"
            })
            continue

        try:
            start = int(float(row["Start"]))
            stop = int(float(row["Stop"]))
        except (ValueError, TypeError):
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": "Invalid coordinates"
            })
            continue

        strand = str(row["Strand"]).strip()

        if start < 1 or stop < start:
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": "Invalid coordinate range"
            })
            continue

        contig = contigs[contig_id]

        if stop > len(contig):
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": "Coordinate exceeds contig length"
            })
            continue

        nucleotide = contig[start - 1:stop]

        if strand == "-":
            nucleotide = nucleotide.reverse_complement()
        elif strand != "+":
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": "Unknown strand"
            })
            continue

        if len(nucleotide) % 3 != 0:
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": "Incomplete reading frame"
            })
            continue

        protein = str(
            nucleotide.translate(table=11)
        )

        if protein.endswith("*"):
            protein = protein[:-1]

        if "*" in protein:
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": "Internal stop codon"
            })
            continue

        if not protein:
            failures.append({
                "Genome": gid,
                "Gene": gene,
                "Reason": "Empty protein sequence"
            })
            continue

        key = f"{gid}|{gene}|{row_index}"

        species = (
            metadata.at[gid, "Species"]
            if gid in metadata.index and "Species" in metadata.columns
            else ""
        )

        country = (
            metadata.at[gid, "Country"]
            if gid in metadata.index and "Country" in metadata.columns
            else ""
        )

        record = {
            "Sequence_ID": key,
            "Genome": gid,
            "Species": species,
            "Country": country,
            "Antibiotic_Group": row["Antibiotic_Group"],
            "Gene": gene,
            "Contig": contig_id,
            "Start": start,
            "Stop": stop,
            "Strand": strand,
            "Protein_Length": len(protein),
            "Protein_Sequence": protein
        }

        records.append(record)
        protein_sequences[key] = protein

    if index % 200 == 0:
        print(
            f"Processed {index}/{len(grouped)} genomes",
            flush=True
        )

proteins = pd.DataFrame(records)

if proteins.empty:
    raise RuntimeError("No protein sequences extracted")

print("Proteins extracted:", len(proteins))
print("Extraction failures:", len(failures))

print("\n[4] Determining within-allele reference sequences")

references = {}
reference_rows = []

for gene, group in proteins.groupby("Gene"):

    # A modal reference is defined separately for
    # each named allele.
    counts = Counter(group["Protein_Sequence"])

    reference_sequence, reference_count = counts.most_common(1)[0]

    references[gene] = reference_sequence

    reference_rows.append({
        "Gene": gene,
        "Reference_Type": "Study modal protein sequence",
        "Reference_Length": len(reference_sequence),
        "Reference_Count": reference_count,
        "Total_Proteins": len(group),
        "Distinct_Protein_Sequences": len(counts)
    })

print("Named alleles:", len(references))

print("\n[5] Comparing translated proteins")

mutations = []
variation_summary = []

for _, row in proteins.iterrows():

    sequence = row["Protein_Sequence"]
    reference = references[row["Gene"]]

    # No positional substitutions are assigned when
    # lengths differ. These require alignment first.
    if len(sequence) != len(reference):

        variation_summary.append({
            "Sequence_ID": row["Sequence_ID"],
            "Genome": row["Genome"],
            "Gene": row["Gene"],
            "Classification": "Length difference — alignment required",
            "Substitution_Count": None
        })

        continue

    substitutions = []

    for pos, (ref_aa, alt_aa) in enumerate(
        zip(reference, sequence),
        start=1
    ):
        if ref_aa != alt_aa:

            change = f"{ref_aa}{pos}{alt_aa}"
            substitutions.append(change)

            mutations.append({
                "Genome": row["Genome"],
                "Species": row["Species"],
                "Country": row["Country"],
                "Antibiotic_Group": row["Antibiotic_Group"],
                "Gene": row["Gene"],
                "Sequence_ID": row["Sequence_ID"],
                "Reference_Type": "Study modal sequence",
                "Reference_AA": ref_aa,
                "Position": pos,
                "Alternative_AA": alt_aa,
                "AA_Change": change,
                "Interpretation": (
                    "Observed within-allele protein variation; "
                    "resistance significance unconfirmed"
                )
            })

    variation_summary.append({
        "Sequence_ID": row["Sequence_ID"],
        "Genome": row["Genome"],
        "Gene": row["Gene"],
        "Classification": (
            "Same-length protein"
            if substitutions else
            "Identical to study modal sequence"
        ),
        "Substitution_Count": len(substitutions)
    })

mutation_df = pd.DataFrame(mutations)

reference_df = pd.DataFrame(reference_rows)

summary_df = pd.DataFrame(variation_summary)

failure_df = pd.DataFrame(
    failures,
    columns=["Genome", "Gene", "Reason"]
)

print("Amino-acid substitution records:", len(mutation_df))

print("\n[6] Writing protein FASTA")

protein_fasta = OUT / "Citrobacter_LAST_RESORT_ARG_PROTEINS.faa"

with protein_fasta.open("w") as handle:
    for _, row in proteins.iterrows():

        handle.write(
            f'>{row["Sequence_ID"]}\n'
        )

        sequence = row["Protein_Sequence"]

        for i in range(0, len(sequence), 80):
            handle.write(sequence[i:i+80] + "\n")

reference_fasta = OUT / "Citrobacter_STUDY_MODAL_ALLELE_REFERENCES.faa"

with reference_fasta.open("w") as handle:
    for gene, sequence in sorted(references.items()):

        handle.write(
            f'>{gene}|STUDY_MODAL_REFERENCE\n'
        )

        for i in range(0, len(sequence), 80):
            handle.write(sequence[i:i+80] + "\n")

print("\n[7] Saving Excel results")

output = OUT / (
    "Citrobacter_2129_LAST_RESORT_PROTEIN_VARIATION.xlsx"
)

# Keep the full translated sequences in FASTA rather
# than unnecessarily repeating them inside Excel.
protein_table = proteins.drop(
    columns=["Protein_Sequence"]
)

with pd.ExcelWriter(output, engine="openpyxl") as writer:

    protein_table.to_excel(
        writer,
        sheet_name="EXTRACTED_PROTEINS",
        index=False
    )

    reference_df.to_excel(
        writer,
        sheet_name="STUDY_MODAL_REFERENCES",
        index=False
    )

    summary_df.to_excel(
        writer,
        sheet_name="PER_PROTEIN_VARIATION",
        index=False
    )

    mutation_df.to_excel(
        writer,
        sheet_name="AA_SUBSTITUTIONS",
        index=False
    )

    failure_df.to_excel(
        writer,
        sheet_name="EXTRACTION_FAILURES",
        index=False
    )

print("\n" + "=" * 74)
print("PROTEIN VARIATION ANALYSIS COMPLETED")
print("=" * 74)

print("Extracted proteins:", len(proteins))
print("Named gene alleles:", len(references))
print("Observed amino-acid changes:", len(mutation_df))
print("Extraction failures:", len(failures))

print("\nOUTPUT FILES:")
print(output)
print(protein_fasta)
print(reference_fasta)

print("\nSCIENTIFIC INTERPRETATION:")
print(
    "All substitutions are relative to the most frequent "
    "protein sequence within each named allele."
)
print(
    "They are NOT automatically novel alleles or "
    "experimentally validated resistance mutations."
)
print(
    "Proteins with length differences require "
    "separate alignment-based evaluation."
)

print("=" * 74)
