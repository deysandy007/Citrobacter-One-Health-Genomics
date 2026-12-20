#!/usr/bin/env python3

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import defaultdict
import argparse
import subprocess
import re
import sys

import pandas as pd
from Bio import SeqIO

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

BASE = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN"
)

REF = BASE / (
    "01_REFERENCES/"
    "Citrobacter_PmrAB_PhoPQ_MgrB_REFSEQ_CANDIDATES.faa"
)

ARG_BOOK = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "Citrobacter_2129_LAST_RESORT_ARG_MASTER.xlsx"
)

OUT = BASE / "02_HOMOLOG_SCREEN"
OUT.mkdir(parents=True, exist_ok=True)

GENES = ["pmrA", "pmrB", "phoP", "phoQ", "mgrB"]

parser = argparse.ArgumentParser()
parser.add_argument("--limit", type=int, default=0)
parser.add_argument("--workers", type=int, default=4)
args = parser.parse_args()

if not REF.exists():
    raise FileNotFoundError(REF)

if not ARG_BOOK.exists():
    raise FileNotFoundError(ARG_BOOK)

print("=" * 76)
print("CITROBACTER — CHROMOSOMAL COLISTIN PROTEIN SCREEN")
print("=" * 76)

print("\n[1] Loading genome information")

metadata = pd.read_excel(
    ARG_BOOK,
    sheet_name="GENOME_LEVEL_MASTER"
)

required = [
    "Assembly_Accession",
    "Species",
    "Protein_FASTA_Path"
]

for col in required:
    if col not in metadata.columns:
        raise RuntimeError(f"Missing column: {col}")

metadata = metadata.sort_values(
    "Assembly_Accession"
).reset_index(drop=True)

if args.limit:
    metadata = metadata.head(args.limit)

print("Genomes selected:", len(metadata))

print("\n[2] Loading reference proteins")

references = {}

for record in SeqIO.parse(REF, "fasta"):

    parts = record.id.split("|")

    if len(parts) < 3:
        raise RuntimeError(
            f"Invalid reference FASTA header: {record.id}"
        )

    species = parts[0].replace("_", " ")
    gene = parts[1]
    accession = parts[2]

    if gene not in GENES:
        continue

    references[record.id] = {
        "gene": gene,
        "species": species,
        "accession": accession,
        "length": len(record.seq)
    }

print("Reference sequences:", len(references))

if len(references) != 24:
    print("WARNING: Expected 24 candidate references")

# BLAST output fields
FIELDS = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore"
]

OUTFMT = "6 " + " ".join(FIELDS)


def get_hits(item):

    genome = str(item["Assembly_Accession"])
    species = str(item["Species"])
    country = str(item.get("Country", ""))
    protein_path = Path(str(item["Protein_FASTA_Path"]))

    if not protein_path.is_file():
        return genome, [], [{
            "Genome": genome,
            "Error": "Protein FASTA unavailable"
        }]

    command = [
        "/usr/bin/blastp",
        "-query", str(REF),
        "-subject", str(protein_path),
        "-evalue", "0.05",
        "-seg", "no",
        "-num_threads", "1",
        "-max_target_seqs", "100",
        "-outfmt", OUTFMT
    ]

    try:
        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=600
        )
    except Exception as exc:
        return genome, [], [{
            "Genome": genome,
            "Error": str(exc)
        }]

    if result.returncode != 0:
        return genome, [], [{
            "Genome": genome,
            "Error": result.stderr[:1000]
        }]

    hits = []

    for line in result.stdout.splitlines():

        parts = line.split("\t")

        if len(parts) != len(FIELDS):
            continue

        hit = dict(zip(FIELDS, parts))

        if hit["qseqid"] not in references:
            continue

        reference = references[hit["qseqid"]]

        try:
            identity = float(hit["pident"])
            alignment_length = int(hit["length"])
            qlen = int(hit["qlen"])
            slen = int(hit["slen"])
            bitscore = float(hit["bitscore"])
            evalue = float(hit["evalue"])
            qstart = int(hit["qstart"])
            qend = int(hit["qend"])
            sstart = int(hit["sstart"])
            send = int(hit["send"])
        except ValueError:
            continue

        # These are screening thresholds, not proof
        # of orthology or biological gene absence.
        min_identity = 35 if reference["gene"] == "mgrB" else 55
        min_coverage = 0.70

        query_coverage = alignment_length / qlen
        subject_coverage = alignment_length / slen

        if identity < min_identity:
            continue

        if query_coverage < min_coverage:
            continue

        if subject_coverage < min_coverage:
            continue

        hits.append({
            "Genome": genome,
            "Species": species,
            "Country": country,
            "Target_Gene": reference["gene"],
            "Protein_ID": hit["sseqid"],
            "Protein_FASTA_Path": str(protein_path),
            "Reference_ID": hit["qseqid"],
            "Reference_Accession": reference["accession"],
            "Reference_Species": reference["species"],
            "Same_Species_Reference": (
                reference["species"].lower() == species.lower()
            ),
            "Reference_Length": qlen,
            "Protein_Length": slen,
            "Identity_Percent": identity,
            "Query_Coverage": round(query_coverage, 4),
            "Subject_Coverage": round(subject_coverage, 4),
            "Qstart": qstart,
            "Qend": qend,
            "Sstart": sstart,
            "Send": send,
            "Evalue": evalue,
            "Bitscore": bitscore
        })

    return genome, hits, []


print("\n[3] Running BLASTP against existing proteins")
print("Workers:", args.workers)

all_hits = []
errors = []

items = metadata.to_dict("records")

with ThreadPoolExecutor(max_workers=args.workers) as pool:

    futures = [
        pool.submit(get_hits, item)
        for item in items
    ]

    completed = 0

    for future in as_completed(futures):

        genome, hits, failures = future.result()

        all_hits.extend(hits)
        errors.extend(failures)

        completed += 1

        if completed % 100 == 0 or completed == len(items):
            print(
                f"[{completed}/{len(items)}] "
                f"candidate alignments={len(all_hits)}, "
                f"errors={len(errors)}",
                flush=True
            )

hits_df = pd.DataFrame(all_hits)

if hits_df.empty:
    raise RuntimeError("No homologous proteins detected")

print("\n[4] Identifying best homolog candidates")

# One protein may align to different related two-component
# systems. Preserve all candidate hits for further validation.

hits_df = hits_df.sort_values(
    ["Genome", "Target_Gene", "Bitscore"],
    ascending=[True, True, False]
)

# Keep only the strongest match to each protein for each gene.
unique_candidates = hits_df.drop_duplicates(
    ["Genome", "Target_Gene", "Protein_ID"]
).copy()

# Detect proteins that match multiple target gene families.
per_protein = unique_candidates.sort_values(
    "Bitscore",
    ascending=False
)

best_gene_for_protein = (
    per_protein.drop_duplicates(
        ["Genome", "Protein_ID"]
    )[["Genome", "Protein_ID", "Target_Gene", "Bitscore"]]
    .rename(columns={
        "Target_Gene": "Best_Target_For_Protein",
        "Bitscore": "Best_Protein_Bitscore"
    })
)

unique_candidates = unique_candidates.merge(
    best_gene_for_protein,
    on=["Genome", "Protein_ID"],
    how="left"
)

unique_candidates["Protein_Gene_Consistent"] = (
    unique_candidates["Target_Gene"]
    == unique_candidates["Best_Target_For_Protein"]
)

# Keep the strongest candidate for each target in each genome,
# while retaining a separate record of all candidate matches.
assigned = (
    unique_candidates[
        unique_candidates["Protein_Gene_Consistent"]
    ]
    .sort_values(
        ["Genome", "Target_Gene", "Bitscore"],
        ascending=[True, True, False]
    )
    .drop_duplicates(["Genome", "Target_Gene"])
    .copy()
)

# Calculate the next-best competing homolog for the same target.
alternatives = []

for (genome, gene), group in unique_candidates.groupby(
    ["Genome", "Target_Gene"]
):

    group = group.sort_values(
        "Bitscore",
        ascending=False
    )

    alternatives.append({
        "Genome": genome,
        "Target_Gene": gene,
        "Candidate_Protein_Count": group["Protein_ID"].nunique()
    })

alternatives = pd.DataFrame(alternatives)

assigned = assigned.merge(
    alternatives,
    on=["Genome", "Target_Gene"],
    how="left"
)

# Same-species reference preferred for interpretation,
# but matches from other species remain candidates only.
assigned["QC_Status"] = "CANDIDATE_HOMOLOG"

assigned.loc[
    ~assigned["Same_Species_Reference"],
    "QC_Status"
] = "CANDIDATE_CROSS_SPECIES_REFERENCE"

assigned.loc[
    (assigned["Identity_Percent"] < 70)
    | (assigned["Query_Coverage"] < 0.85)
    | (assigned["Subject_Coverage"] < 0.85),
    "QC_Status"
] = "LOW_CONFIDENCE_CANDIDATE"

# Screening hits are not confirmed ortholog assignments.
print("\n[5] Preparing genome-level summary")

summary_rows = []

for item in items:

    genome = str(item["Assembly_Accession"])

    row = {
        "Genome": genome,
        "Species": item["Species"],
        "Country": item.get("Country", "")
    }

    subset = assigned[assigned["Genome"] == genome]

    for gene in GENES:

        hit = subset[subset["Target_Gene"] == gene]

        if hit.empty:
            row[gene + "_Status"] = "NOT_DETECTED_BY_SCREEN"
            row[gene + "_Protein"] = ""
        else:
            h = hit.iloc[0]
            row[gene + "_Status"] = h["QC_Status"]
            row[gene + "_Protein"] = h["Protein_ID"]

    summary_rows.append(row)

summary_df = pd.DataFrame(summary_rows)

if args.limit:
    prefix = f"PILOT_{args.limit}"
else:
    prefix = "ALL_2129"

output = OUT / f"Citrobacter_COLISTIN_HOMOLOGS_{prefix}.xlsx"

print("\n[6] Saving results")

with pd.ExcelWriter(output, engine="openpyxl") as writer:

    summary_df.to_excel(
        writer,
        sheet_name="GENOME_LEVEL",
        index=False
    )

    assigned.to_excel(
        writer,
        sheet_name="BEST_HOMOLOG_CANDIDATES",
        index=False
    )

    unique_candidates.to_excel(
        writer,
        sheet_name="ALL_FILTERED_HITS",
        index=False
    )

    pd.DataFrame(
        errors,
        columns=["Genome", "Error"]
    ).to_excel(
        writer,
        sheet_name="SCREEN_ERRORS",
        index=False
    )

print("\n" + "=" * 76)
print("CHROMOSOMAL COLISTIN HOMOLOG SCREEN COMPLETED")
print("=" * 76)

print("\nGENE DETECTION COUNTS")

for gene in GENES:

    count = (
        summary_df[gene + "_Status"]
        != "NOT_DETECTED_BY_SCREEN"
    ).sum()

    print(
        f"{gene}: {count}/{len(summary_df)} "
        f"({100 * count / len(summary_df):.2f}%)"
    )

print("\nScreening errors:", len(errors))
print("Candidate homologs:", len(assigned))

print("\nOUTPUT:")
print(output)

print("\nIMPORTANT INTERPRETATION:")
print(
    "These are candidate homolog assignments, not yet "
    "confirmed orthologs or resistance mutations."
)
print(
    "NOT_DETECTED_BY_SCREEN does not demonstrate gene deletion."
)

print("=" * 76)
