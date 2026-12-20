#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner

OUT = Path(
    "/home/s/Desktop/Citrobacter_NCBI/"
    "12_LAST_RESORT_AMR_SNP/02_PROTEIN_VARIANTS"
)

BOOK = OUT / "Citrobacter_2129_LAST_RESORT_PROTEIN_VARIATION.xlsx"
FASTA = OUT / "Citrobacter_LAST_RESORT_ARG_PROTEINS.faa"
RESULT = OUT / "Citrobacter_PROTEIN_MUTATION_QC_FINAL.xlsx"

meta = pd.read_excel(BOOK, sheet_name="EXTRACTED_PROTEINS")
variation = pd.read_excel(BOOK, sheet_name="PER_PROTEIN_VARIATION")

sequences = {
    r.id: str(r.seq)
    for r in SeqIO.parse(FASTA, "fasta")
}

references = {}

for gene, group in meta.groupby("Gene"):
    seqs = [
        sequences[sid]
        for sid in group["Sequence_ID"]
        if sid in sequences
    ]
    references[gene] = Counter(seqs).most_common(1)[0][0]

selected = variation[
    variation["Classification"] !=
    "Identical to study modal sequence"
]

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -8
aligner.extend_gap_score = -0.5

summary = []
events = []

for _, row in selected.iterrows():

    sid = row["Sequence_ID"]
    gene = row["Gene"]
    genome = row["Genome"]

    reference = references[gene]
    query = sequences[sid]

    aln = aligner.align(reference, query)[0]
    indices = aln.indices
    length = indices.shape[1]

    substitutions = []
    gaps = []

    for j in range(length):

        ri = int(indices[0, j])
        qi = int(indices[1, j])

        if ri >= 0 and qi >= 0:
            if reference[ri] != query[qi]:
                substitutions.append({
                    "Genome": genome,
                    "Gene": gene,
                    "Sequence_ID": sid,
                    "Reference_Position": ri + 1,
                    "Reference_AA": reference[ri],
                    "Query_AA": query[qi],
                    "AA_Change": (
                        f"{reference[ri]}{ri+1}{query[qi]}"
                    ),
                    "Interpretation": "Uncharacterized substitution"
                })

        elif ri < 0:
            gaps.append((j, "Insertion"))

        elif qi < 0:
            gaps.append((j, "Deletion"))

    # Group consecutive gap columns into blocks.
    blocks = []

    for index, event in gaps:

        if (
            blocks
            and blocks[-1]["Event"] == event
            and blocks[-1]["End_Column"] + 1 == index
        ):
            blocks[-1]["End_Column"] = index
        else:
            blocks.append({
                "Event": event,
                "Start_Column": index,
                "End_Column": index
            })

    terminal_deletions = 0
    internal_deletions = 0
    terminal_insertions = 0
    internal_insertions = 0

    for block in blocks:

        start = block["Start_Column"]
        end = block["End_Column"]
        size = end - start + 1

        terminal = start == 0 or end == length - 1

        classification = (
            "Terminal gap" if terminal else "Internal gap"
        )

        if block["Event"] == "Deletion":
            if terminal:
                terminal_deletions += size
            else:
                internal_deletions += size
        else:
            if terminal:
                terminal_insertions += size
            else:
                internal_insertions += size

        events.append({
            "Genome": genome,
            "Gene": gene,
            "Sequence_ID": sid,
            "Event": block["Event"],
            "Classification": classification,
            "Gap_Length_AA": size,
            "Alignment_Start_Column": start + 1,
            "Alignment_End_Column": end + 1,
            "Interpretation": (
                "Potential partial protein or terminal extension"
                if terminal else
                "Candidate internal indel; validation required"
            )
        })

    if terminal_deletions or terminal_insertions:
        status = "Terminal length difference"
    elif internal_deletions or internal_insertions:
        status = "Candidate internal indel"
    elif substitutions:
        status = "Full-length substitution candidate"
    else:
        status = "No difference"

    summary.append({
        "Genome": genome,
        "Gene": gene,
        "Sequence_ID": sid,
        "Reference_Length": len(reference),
        "Query_Length": len(query),
        "Substitutions": len(substitutions),
        "Terminal_Deleted_AA": terminal_deletions,
        "Internal_Deleted_AA": internal_deletions,
        "Terminal_Inserted_AA": terminal_insertions,
        "Internal_Inserted_AA": internal_insertions,
        "QC_Status": status
    })

    events.extend(substitutions)

summary_df = pd.DataFrame(summary)
events_df = pd.DataFrame(events)

with pd.ExcelWriter(RESULT, engine="openpyxl") as writer:
    summary_df.to_excel(
        writer, sheet_name="PROTEIN_QC", index=False
    )
    events_df.to_excel(
        writer, sheet_name="SUBSTITUTIONS_AND_GAPS", index=False
    )

print("=" * 75)
print("CITROBACTER PROTEIN MUTATION QUALITY CONTROL")
print("=" * 75)

print(summary_df.to_string(index=False))

print("\nQC STATUS")
print(summary_df["QC_Status"].value_counts().to_string())

print("\nOUTPUT:", RESULT)
print("\nNOTE: All positions refer to study-modal references.")
print("Gap positions remain alignment-dependent.")
print("Internal gaps are candidates, not validated indels.")
print("=" * 75)
