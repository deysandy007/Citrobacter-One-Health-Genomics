#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")
OUT = ROOT / "12_LAST_RESORT_AMR_SNP/02_PROTEIN_VARIANTS"

WORKBOOK = OUT / "Citrobacter_2129_LAST_RESORT_PROTEIN_VARIATION.xlsx"
FASTA = OUT / "Citrobacter_LAST_RESORT_ARG_PROTEINS.faa"

OUTPUT = OUT / "Citrobacter_DIVERGENT_ARG_PROTEIN_ALIGNMENTS.xlsx"

print("=" * 72)
print("CITROBACTER — DIVERGENT RESISTANCE PROTEIN ALIGNMENT")
print("=" * 72)

variation = pd.read_excel(
    WORKBOOK,
    sheet_name="PER_PROTEIN_VARIATION"
)

metadata = pd.read_excel(
    WORKBOOK,
    sheet_name="EXTRACTED_PROTEINS"
)

sequences = {
    record.id: str(record.seq)
    for record in SeqIO.parse(FASTA, "fasta")
}

metadata = metadata.set_index("Sequence_ID")

# Select every protein not identical to its study-modal
# sequence: seven length variants and one same-length variant.
selected = variation[
    variation["Classification"] !=
    "Identical to study modal sequence"
].copy()

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -8
aligner.extend_gap_score = -0.5

events = []
summaries = []

for _, row in selected.iterrows():

    sid = row["Sequence_ID"]
    gene = row["Gene"]

    if sid not in sequences:
        raise RuntimeError(f"Sequence missing: {sid}")

    sequence = sequences[sid]

    gene_sequences = [
        sequences[x]
        for x in metadata.index
        if metadata.at[x, "Gene"] == gene and x in sequences
    ]

    # Reconstruct exactly the study-modal reference used
    # in the initial comparison.
    reference = Counter(gene_sequences).most_common(1)[0][0]

    alignment = aligner.align(reference, sequence)[0]

    ref_indices, query_indices = alignment.indices

    substitutions = 0
    insertions = 0
    deletions = 0

    for ref_idx, query_idx in zip(ref_indices, query_indices):

        if ref_idx >= 0 and query_idx >= 0:

            ref_aa = reference[ref_idx]
            alt_aa = sequence[query_idx]

            if ref_aa != alt_aa:

                substitutions += 1

                events.append({
                    "Genome": row["Genome"],
                    "Gene": gene,
                    "Sequence_ID": sid,
                    "Event": "Substitution",
                    "Reference_Position": int(ref_idx + 1),
                    "Query_Position": int(query_idx + 1),
                    "Reference_AA": ref_aa,
                    "Query_AA": alt_aa,
                    "Change": f"{ref_aa}{ref_idx + 1}{alt_aa}"
                })

        elif ref_idx < 0:

            insertions += 1

            events.append({
                "Genome": row["Genome"],
                "Gene": gene,
                "Sequence_ID": sid,
                "Event": "Insertion",
                "Reference_Position": None,
                "Query_Position": int(query_idx + 1),
                "Reference_AA": "-",
                "Query_AA": sequence[query_idx],
                "Change": "Insertion relative to study modal sequence"
            })

        elif query_idx < 0:

            deletions += 1

            events.append({
                "Genome": row["Genome"],
                "Gene": gene,
                "Sequence_ID": sid,
                "Event": "Deletion",
                "Reference_Position": int(ref_idx + 1),
                "Query_Position": None,
                "Reference_AA": reference[ref_idx],
                "Query_AA": "-",
                "Change": "Deletion relative to study modal sequence"
            })

    summaries.append({
        "Genome": row["Genome"],
        "Gene": gene,
        "Sequence_ID": sid,
        "Reference_Type": "Study-modal sequence, same named allele",
        "Reference_Length": len(reference),
        "Query_Length": len(sequence),
        "Substitutions": substitutions,
        "Inserted_Residues": insertions,
        "Deleted_Residues": deletions,
        "Alignment_Score": float(alignment.score),
        "Interpretation": "Uncharacterized protein variation"
    })

summary = pd.DataFrame(summaries)
details = pd.DataFrame(events)

with pd.ExcelWriter(OUTPUT, engine="openpyxl") as writer:

    summary.to_excel(
        writer,
        sheet_name="ALIGNMENT_SUMMARY",
        index=False
    )

    details.to_excel(
        writer,
        sheet_name="AA_CHANGES_AND_INDELS",
        index=False
    )

print("\nALIGNMENT SUMMARY")
print(summary.to_string(index=False))

print("\nSUBSTITUTION AND INDEL EVENTS")
print(details["Event"].value_counts().to_string())

print("\nOUTPUT:")
print(OUTPUT)

print("\nIMPORTANT:")
print("Positions refer to study-modal protein sequences.")
print("Insertions/deletions are reported as residue-level events.")
print("Terminal gaps can indicate incomplete gene predictions.")
print("Resistance effects have not been established.")
print("=" * 72)
