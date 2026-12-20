#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner

BASE = Path(
    "/home/s/Desktop/Citrobacter_NCBI/"
    "12_LAST_RESORT_AMR_SNP"
)

BOOK = BASE / (
    "02_PROTEIN_VARIANTS/"
    "Citrobacter_2129_LAST_RESORT_PROTEIN_VARIATION.xlsx"
)

FASTA = BASE / (
    "02_PROTEIN_VARIANTS/"
    "Citrobacter_LAST_RESORT_ARG_PROTEINS.faa"
)

OUT = BASE / (
    "04_ACQUIRED_ARG_EVOLUTION/"
    "Citrobacter_UNNAMED_NDM_VIM_ALLELE_RESOLUTION.xlsx"
)

meta = pd.read_excel(
    BOOK,
    sheet_name="EXTRACTED_PROTEINS"
)

seqs = {
    rec.id: str(rec.seq).rstrip("*")
    for rec in SeqIO.parse(FASTA, "fasta")
}

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -8
aligner.extend_gap_score = -0.5

rows = []

for family in ["NDM", "VIM"]:

    prefix = "bla" + family

    subset = meta[
        meta["Gene"].astype(str).str.startswith(prefix)
    ].copy()

    named = subset[
        subset["Gene"].astype(str).str.match(
            rf"^{prefix}-\d+$"
        )
    ]

    unnamed = subset[
        subset["Gene"] == prefix
    ]

    for _, query in unnamed.iterrows():

        qseq = seqs.get(query["Sequence_ID"])

        if not qseq:
            continue

        candidates = []

        for _, reference in named.iterrows():

            rseq = seqs.get(reference["Sequence_ID"])

            if not rseq:
                continue

            if qseq == rseq:
                identity = 100.0
                exact = True
            else:
                aln = aligner.align(rseq, qseq)[0]
                idx = aln.indices

                aligned = [
                    (int(a), int(b))
                    for a, b in zip(idx[0], idx[1])
                    if a >= 0 and b >= 0
                ]

                matches = sum(
                    rseq[a] == qseq[b]
                    for a, b in aligned
                )

                identity = (
                    100 * matches / len(aligned)
                    if aligned else 0
                )
                exact = False

            candidates.append({
                "Allele": reference["Gene"],
                "Reference_Genome": reference["Genome"],
                "Reference_Length": len(rseq),
                "Query_Length": len(qseq),
                "Identity_Percent": identity,
                "Exact_Protein_Match": exact
            })

        if not candidates:
            continue

        # Prefer exact matches, then higher identity.
        candidates.sort(
            key=lambda x: (
                x["Exact_Protein_Match"],
                x["Identity_Percent"],
                -abs(
                    x["Reference_Length"]
                    - x["Query_Length"]
                )
            ),
            reverse=True
        )

        best = candidates[0]

        exact_alleles = sorted({
            c["Allele"]
            for c in candidates
            if c["Exact_Protein_Match"]
        })

        rows.append({
            "Genome": query["Genome"],
            "Species": query["Species"],
            "Country": query["Country"],
            "Original_Gene_Label": query["Gene"],
            "Protein_Length": len(qseq),
            "Best_Study_Allele": best["Allele"],
            "Best_Reference_Genome": best["Reference_Genome"],
            "Best_Identity_Percent": round(
                best["Identity_Percent"], 3
            ),
            "Exact_Match_Alleles": "; ".join(exact_alleles),
            "Classification": (
                "EXACT_MATCH_MULTIPLE_NAMED_ALLELES"
                if len(exact_alleles) > 1 else
                "EXACT_MATCH_NAMED_ALLELE"
                if len(exact_alleles) == 1 else
                "NO_EXACT_NAMED_ALLELE_MATCH"
            ),
            "Interpretation": (
                "Study protein-sequence match only; "
                "official allele assignment requires "
                "curated reference confirmation"
            )
        })

result = pd.DataFrame(rows)

if result.empty:
    print("No unnamed NDM/VIM protein records resolved.")
else:
    print(result.to_string(index=False))

with pd.ExcelWriter(OUT, engine="openpyxl") as writer:
    result.to_excel(
        writer,
        sheet_name="UNNAMED_ALLELE_MATCHES",
        index=False
    )

print("\nOUTPUT:", OUT)
