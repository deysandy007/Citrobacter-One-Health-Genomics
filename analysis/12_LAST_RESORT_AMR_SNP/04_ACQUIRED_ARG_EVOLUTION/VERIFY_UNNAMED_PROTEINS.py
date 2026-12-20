#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")
BASE = ROOT / "12_LAST_RESORT_AMR_SNP"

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
    "Citrobacter_UNNAMED_ARG_PROTEIN_VALIDATION.xlsx"
)

meta = pd.read_excel(BOOK, sheet_name="EXTRACTED_PROTEINS")

seqs = {
    record.id: str(record.seq).removesuffix("*")
    for record in SeqIO.parse(FASTA, "fasta")
}

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -8
aligner.extend_gap_score = -0.5

results = []
events = []

for family in ("NDM", "VIM"):

    prefix = "bla" + family

    named = meta[
        meta["Gene"].astype(str).str.match(
            rf"^{prefix}-\d+$"
        )
    ]

    unnamed = meta[meta["Gene"] == prefix]

    for _, query in unnamed.iterrows():

        qseq = seqs.get(query["Sequence_ID"])

        if not qseq:
            continue

        candidates = []

        for _, ref in named.iterrows():

            rseq = seqs.get(ref["Sequence_ID"])

            if not rseq:
                continue

            aln = aligner.align(rseq, qseq)[0]
            idx = aln.indices

            aligned = [
                (int(a), int(b))
                for a, b in zip(idx[0], idx[1])
                if a >= 0 and b >= 0
            ]

            if not aligned:
                continue

            matches = sum(
                rseq[a] == qseq[b]
                for a, b in aligned
            )

            identity = matches / len(aligned)
            reference_coverage = len(
                {a for a, _ in aligned}
            ) / len(rseq)
            query_coverage = len(
                {b for _, b in aligned}
            ) / len(qseq)

            candidates.append({
                "Allele": ref["Gene"],
                "Reference_Genome": ref["Genome"],
                "Reference_Protein_ID": ref["Sequence_ID"],
                "Reference_Sequence": rseq,
                "Identity": identity,
                "Reference_Coverage": reference_coverage,
                "Query_Coverage": query_coverage,
                "Exact_Full_Length": qseq == rseq,
                "Alignment": aln
            })

        if not candidates:
            continue

        # Full-length exact identity first, followed by
        # reference coverage, identity and query coverage.
        candidates.sort(
            key=lambda x: (
                x["Exact_Full_Length"],
                x["Reference_Coverage"],
                x["Identity"],
                x["Query_Coverage"]
            ),
            reverse=True
        )

        best = candidates[0]
        rseq = best["Reference_Sequence"]
        aln = best["Alignment"]

        differences = []
        gap_columns = 0

        for ri, qi in zip(*aln.indices):

            ri = int(ri)
            qi = int(qi)

            if ri >= 0 and qi >= 0:
                if rseq[ri] != qseq[qi]:
                    change = f"{rseq[ri]}{ri+1}{qseq[qi]}"
                    differences.append(change)

                    events.append({
                        "Genome": query["Genome"],
                        "Family": family,
                        "Best_Study_Allele": best["Allele"],
                        "Reference_Genome": best["Reference_Genome"],
                        "Reference_Position": ri + 1,
                        "Reference_AA": rseq[ri],
                        "Alternative_AA": qseq[qi],
                        "AA_Change": change,
                        "Reference_Type": "Study-derived named allele"
                    })
            else:
                gap_columns += 1

        if best["Exact_Full_Length"]:
            status = "EXACT_FULL_LENGTH_STUDY_MATCH"
        elif (
            best["Reference_Coverage"] >= 0.95
            and best["Query_Coverage"] >= 0.95
            and gap_columns == 0
        ):
            status = "FULL_LENGTH_SUBSTITUTION_CANDIDATE"
        elif (
            best["Reference_Coverage"] >= 0.95
            and best["Query_Coverage"] >= 0.95
        ):
            status = "LENGTH_OR_INDEL_DIFFERENCE"
        else:
            status = "PARTIAL_OR_DIVERGENT_PROTEIN"

        results.append({
            "Genome": query["Genome"],
            "Species": query["Species"],
            "Country": query["Country"],
            "Family": family,
            "Original_Gene": query["Gene"],
            "Query_Protein_Length": len(qseq),
            "Best_Study_Allele": best["Allele"],
            "Reference_Genome": best["Reference_Genome"],
            "Reference_Length": len(rseq),
            "Identity_Percent": round(best["Identity"] * 100, 3),
            "Reference_Coverage_Percent": round(
                best["Reference_Coverage"] * 100, 3
            ),
            "Query_Coverage_Percent": round(
                best["Query_Coverage"] * 100, 3
            ),
            "Substitution_Count": len(differences),
            "Substitutions": "; ".join(differences),
            "Gap_Residue_Columns": gap_columns,
            "Classification": status,
            "Official_Allele_Validated": False
        })

result = pd.DataFrame(results)
event_df = pd.DataFrame(events)

with pd.ExcelWriter(OUT, engine="openpyxl") as writer:
    result.to_excel(
        writer,
        sheet_name="PROTEIN_VALIDATION",
        index=False
    )
    event_df.to_excel(
        writer,
        sheet_name="AMINO_ACID_CHANGES",
        index=False
    )

print("=" * 75)
print("UNRESOLVED NDM/VIM PROTEIN VALIDATION")
print("=" * 75)

print(result[
    [
        "Genome", "Family", "Best_Study_Allele",
        "Identity_Percent",
        "Reference_Coverage_Percent",
        "Substitutions", "Classification"
    ]
].to_string(index=False))

print("\nCLASSIFICATION SUMMARY")
print(result["Classification"].value_counts().to_string())

print("\nOUTPUT:", OUT)
print("=" * 75)
