#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
from itertools import combinations

import pandas as pd

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

BASE = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN"
)

SOURCE = BASE / (
    "04_PROTEIN_SNP/"
    "Citrobacter_2129_CHROMOSOMAL_COLISTIN_"
    "PROTEIN_SNP_CORRECTED.xlsx"
)

OUT = BASE / "05_HAPLOTYPE"
OUT.mkdir(parents=True, exist_ok=True)

OUTPUT = OUT / (
    "Citrobacter_COLISTIN_PROTEIN_HAPLOTYPE_ANALYSIS.xlsx"
)

MIN_PAIR_COUNT = 5

print("=" * 76)
print("CITROBACTER — PROTEIN HAPLOTYPE ANALYSIS")
print("=" * 76)

print("\n[1] Loading protein mutation data")

mut = pd.read_excel(
    SOURCE,
    sheet_name="AA_SUBSTITUTIONS"
)

proteins = pd.read_excel(
    SOURCE,
    sheet_name="PROTEIN_LEVEL"
)

eligible = proteins[
    proteins["Mutation_Status"]
    == "COMPLETE_SAME_LENGTH_PROTEIN"
].copy()

mut = mut.drop_duplicates(
    ["Genome", "Species", "Gene", "AA_Change"]
)

print("Mutation observations:", len(mut))
print("Eligible proteins:", len(eligible))

# ============================================================
# 2. BUILD PROTEIN HAPLOTYPES
# ============================================================

print("\n[2] Constructing protein haplotypes")

mutation_map = (
    mut.groupby(["Genome", "Species", "Gene"])["AA_Change"]
    .agg(lambda x: tuple(sorted(set(x))))
    .to_dict()
)

haplotype_rows = []

for _, row in eligible.iterrows():

    key = (
        row["Genome"],
        row["Species"],
        row["Gene"]
    )

    changes = mutation_map.get(key, ())

    signature = (
        ";".join(changes)
        if changes
        else "REFERENCE_LIKE"
    )

    haplotype_rows.append({
        "Genome": row["Genome"],
        "Species": row["Species"],
        "Country": row.get("Country", ""),
        "Gene": row["Gene"],
        "Haplotype": signature,
        "Mutation_Count": len(changes)
    })

haplotypes = pd.DataFrame(haplotype_rows)

# ============================================================
# 3. SUMMARIZE REPEATED HAPLOTYPES
# ============================================================

print("\n[3] Identifying frequent haplotypes")

hap_summary = (
    haplotypes.groupby(
        ["Species", "Gene", "Haplotype"]
    )
    .agg(
        Genomes=("Genome", "nunique"),
        Countries=("Country", "nunique"),
        Mutation_Count=("Mutation_Count", "first")
    )
    .reset_index()
)

denominators = (
    eligible.groupby(["Species", "Gene"])["Genome"]
    .nunique()
    .reset_index(name="Eligible_Genomes")
)

hap_summary = hap_summary.merge(
    denominators,
    on=["Species", "Gene"],
    how="left"
)

hap_summary["Frequency_Percent"] = (
    hap_summary["Genomes"]
    / hap_summary["Eligible_Genomes"]
    * 100
).round(3)

hap_summary = hap_summary.sort_values(
    ["Species", "Gene", "Genomes"],
    ascending=[True, True, False]
)

# Assign IDs within each species and gene.
hap_summary["Haplotype_ID"] = (
    hap_summary.groupby(["Species", "Gene"])
    .cumcount()
    .add(1)
)

hap_summary["Haplotype_ID"] = (
    "HAP_"
    + hap_summary["Haplotype_ID"]
    .astype(str)
    .str.zfill(3)
)

haplotypes = haplotypes.merge(
    hap_summary[
        ["Species", "Gene", "Haplotype", "Haplotype_ID"]
    ],
    on=["Species", "Gene", "Haplotype"],
    how="left",
    validate="many_to_one"
)

# ============================================================
# 4. MUTATION CO-OCCURRENCE
# ============================================================

print("\n[4] Calculating mutation co-occurrence")

pair_rows = []

for (species, gene), group in haplotypes.groupby(
    ["Species", "Gene"]
):

    denominator = len(group)

    signatures = []

    mutation_frequency = Counter()
    pair_frequency = Counter()

    for signature in group["Haplotype"]:

        if signature == "REFERENCE_LIKE":
            changes = []
        else:
            changes = sorted(set(signature.split(";")))

        signatures.append(changes)

        mutation_frequency.update(changes)

        pair_frequency.update(
            combinations(changes, 2)
        )

    for (a, b), count in pair_frequency.items():

        if count < MIN_PAIR_COUNT:
            continue

        na = mutation_frequency[a]
        nb = mutation_frequency[b]

        union = na + nb - count

        jaccard = (
            count / union
            if union
            else 0
        )

        pair_rows.append({
            "Species": species,
            "Gene": gene,
            "Mutation_A": a,
            "Mutation_B": b,
            "Genomes_With_Both": count,
            "Genomes_With_A": na,
            "Genomes_With_B": nb,
            "Eligible_Genomes": denominator,
            "Cooccurrence_Percent": round(
                100 * count / denominator, 3
            ),
            "Jaccard_Index": round(jaccard, 4)
        })

pairs = pd.DataFrame(
    pair_rows,
    columns=[
        "Species", "Gene",
        "Mutation_A", "Mutation_B",
        "Genomes_With_Both",
        "Genomes_With_A",
        "Genomes_With_B",
        "Eligible_Genomes",
        "Cooccurrence_Percent",
        "Jaccard_Index"
    ]
)

pairs = pairs.sort_values(
    ["Genomes_With_Both", "Jaccard_Index"],
    ascending=False
)

# ============================================================
# 5. SPECIES SUMMARY
# ============================================================

print("\n[5] Preparing species-level summary")

species_summary = (
    hap_summary.groupby(["Species", "Gene"])
    .agg(
        Distinct_Haplotypes=("Haplotype", "nunique"),
        Most_Common_Haplotype_Genomes=("Genomes", "max"),
        Eligible_Genomes=("Eligible_Genomes", "first")
    )
    .reset_index()
)

species_summary["Dominant_Haplotype_Percent"] = (
    100
    * species_summary["Most_Common_Haplotype_Genomes"]
    / species_summary["Eligible_Genomes"]
).round(3)

# ============================================================
# 6. EXPORT
# ============================================================

print("\n[6] Writing final Excel workbook")

with pd.ExcelWriter(
    OUTPUT,
    engine="openpyxl"
) as writer:

    haplotypes.to_excel(
        writer,
        sheet_name="GENOME_HAPLOTYPES",
        index=False
    )

    hap_summary.to_excel(
        writer,
        sheet_name="HAPLOTYPE_PREVALENCE",
        index=False
    )

    pairs.to_excel(
        writer,
        sheet_name="MUTATION_COOCCURRENCE",
        index=False
    )

    species_summary.to_excel(
        writer,
        sheet_name="SPECIES_GENE_SUMMARY",
        index=False
    )

print("\n" + "=" * 76)
print("COLISTIN PROTEIN HAPLOTYPE ANALYSIS COMPLETED")
print("=" * 76)

print("Genomes in original study: 2129")
print("Eligible protein records:", len(haplotypes))
print("Distinct species-specific haplotypes:", len(hap_summary))
print("Recurrent co-occurring mutation pairs:", len(pairs))

print("\nTOP 15 COOCCURRING MUTATION PAIRS:")

if not pairs.empty:

    print(
        pairs[
            [
                "Species",
                "Gene",
                "Mutation_A",
                "Mutation_B",
                "Genomes_With_Both",
                "Jaccard_Index"
            ]
        ].head(15).to_string(index=False)
    )

print("\nTOP SPECIES-GENE HAPLOTYPE DIVERSITY:")

print(
    species_summary.sort_values(
        "Distinct_Haplotypes",
        ascending=False
    ).head(15).to_string(index=False)
)

print("\nOUTPUT:")
print(OUTPUT)

print("\nINTERPRETATION:")
print(
    "Haplotypes are combinations of species-modal-reference "
    "amino-acid differences."
)
print(
    "Co-occurrence does not establish resistance, "
    "physical linkage beyond the same protein, or "
    "independent evolutionary emergence."
)

print("=" * 76)
