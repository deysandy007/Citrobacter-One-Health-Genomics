#!/usr/bin/env python3

from pathlib import Path
import re
import numpy as np
import pandas as pd
from Bio import Phylo

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

BASE = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN"
)

TREE_FILE = ROOT / (
    "05_PHYLOGENY/Citrobacter_2129_FINAL_TREE.nwk"
)

SOURCE = BASE / (
    "04_PROTEIN_SNP/"
    "Citrobacter_2129_CHROMOSOMAL_COLISTIN_"
    "PROTEIN_SNP_CORRECTED.xlsx"
)

OUT = BASE / "06_PHYLOGENETIC_VALIDATION"
OUT.mkdir(parents=True, exist_ok=True)

OUTPUT = OUT / "Citrobacter_COLISTIN_PHYLOGENETIC_CLUSTERING.xlsx"

N_PERMUTATIONS = 499
RANDOM_SEED = 2026

# Major candidate polymorphisms from your results.
TARGETS = {
    ("Citrobacter freundii", "phoQ"): [
        "V72I", "S92A", "Q107K", "V306I"
    ],
    ("Citrobacter portucalensis", "pmrB"): [
        "P3L", "E134D", "N213H", "N229S", "I281S"
    ]
}

ID_RE = re.compile(r"GC[AF]_\d+\.\d+", re.I)

def accession(value):
    match = ID_RE.search(str(value))
    return match.group(0).upper() if match else None


print("=" * 74)
print("CITROBACTER — PHYLOGENETIC CLUSTERING OF PROTEIN VARIANTS")
print("=" * 74)

print("\n[1] Reading original phylogenetic tree")

tree = Phylo.read(str(TREE_FILE), "newick")

tips = tree.get_terminals()
tip_names = [accession(t.name) for t in tips]

assert len(tips) == 2129
assert len(set(tip_names)) == 2129

tip_index = {
    name: i for i, name in enumerate(tip_names)
}

# Compile a stable postorder traversal.
nodes = list(tree.find_clades(order="postorder"))

node_index = {
    node: i for i, node in enumerate(nodes)
}

children = [
    [node_index[child] for child in node.clades]
    for node in nodes
]

terminal_index = {
    node_index[tip]: tip_index[accession(tip.name)]
    for tip in tips
}

print("Tree tips:", len(tips))
print("Tree nodes:", len(nodes))

print("\n[2] Reading protein substitutions")

mut = pd.read_excel(
    SOURCE,
    sheet_name="AA_SUBSTITUTIONS"
)

proteins = pd.read_excel(
    SOURCE,
    sheet_name="PROTEIN_LEVEL"
)

eligible = proteins[
    proteins["Mutation_Status"] ==
    "COMPLETE_SAME_LENGTH_PROTEIN"
].copy()

print("Eligible protein records:", len(eligible))
print("Substitution observations:", len(mut))

mutation_sets = (
    mut.groupby(["Species", "Gene", "AA_Change"])["Genome"]
    .agg(lambda x: set(x))
    .to_dict()
)

rng = np.random.default_rng(RANDOM_SEED)


def fitch_score(tip_states):
    """
    tip_states:
      1 = known absence
      2 = known presence
      3 = unknown / outside focal analysis

    The unknown category allows non-focal species and
    ineligible proteins to remain uninformative.
    """
    state = np.full(len(nodes), 3, dtype=np.uint8)
    score = 0

    for node_idx, tip_idx in terminal_index.items():
        state[node_idx] = tip_states[tip_idx]

    for idx, child_nodes in enumerate(children):
        if not child_nodes:
            continue

        current = int(state[child_nodes[0]])

        for child in child_nodes[1:]:
            other = int(state[child])
            intersection = current & other

            if intersection:
                current = intersection
            else:
                current = current | other
                score += 1

        state[idx] = current

    return score


results = []
genome_records = []

print("\n[3] Testing variant clustering")

for (species, gene), target_mutations in TARGETS.items():

    group = eligible[
        (eligible["Species"] == species) &
        (eligible["Gene"] == gene)
    ]

    eligible_genomes = sorted(
        set(group["Genome"]) & set(tip_index)
    )

    print(f"\n{species} | {gene}")
    print("Eligible genomes:", len(eligible_genomes))

    if len(eligible_genomes) < 20:
        print("Insufficient genomes")
        continue

    indices = np.array(
        [tip_index[g] for g in eligible_genomes],
        dtype=int
    )

    tests = [
        (mutation, mutation_sets.get(
            (species, gene, mutation), set()
        ))
        for mutation in target_mutations
    ]

    # Include the complete shared haplotype as a separate test.
    common_genomes = set(eligible_genomes)

    for mutation in target_mutations:
        common_genomes &= mutation_sets.get(
            (species, gene, mutation), set()
        )

    tests.append(
        ("ALL_TARGET_MUTATIONS_TOGETHER", common_genomes)
    )

    for label, carriers in tests:

        carrier_list = sorted(
            set(carriers) & set(eligible_genomes)
        )

        n_carriers = len(carrier_list)

        if n_carriers < 2 or n_carriers == len(eligible_genomes):
            print(label, "not informative")
            continue

        states = np.full(len(tips), 3, dtype=np.uint8)
        states[indices] = 1

        carrier_indices = np.array(
            [tip_index[g] for g in carrier_list],
            dtype=int
        )

        states[carrier_indices] = 2

        observed = fitch_score(states)

        null_scores = np.empty(
            N_PERMUTATIONS,
            dtype=int
        )

        for permutation in range(N_PERMUTATIONS):

            randomized = np.full(
                len(tips), 3, dtype=np.uint8
            )

            randomized[indices] = 1

            chosen = rng.choice(
                indices,
                size=n_carriers,
                replace=False
            )

            randomized[chosen] = 2

            null_scores[permutation] = (
                fitch_score(randomized)
            )

        # One-sided test: fewer changes than random.
        p_value = (
            1 + np.sum(null_scores <= observed)
        ) / (N_PERMUTATIONS + 1)

        results.append({
            "Species": species,
            "Gene": gene,
            "Variant_or_Haplotype": label,
            "Eligible_Genomes": len(eligible_genomes),
            "Carrier_Genomes": n_carriers,
            "Carrier_Percent": round(
                100 * n_carriers / len(eligible_genomes), 3
            ),
            "Observed_Parsimony_Score": observed,
            "Permutation_Mean": round(
                float(null_scores.mean()), 3
            ),
            "Permutation_SD": round(
                float(null_scores.std()), 3
            ),
            "Permutation_P": p_value,
            "Interpretation": (
                "Exploratory phylogenetic clustering; "
                "not evidence of resistance"
            )
        })

        for genome in eligible_genomes:
            genome_records.append({
                "Genome": genome,
                "Species": species,
                "Gene": gene,
                "Variant_or_Haplotype": label,
                "Carrier": genome in carriers
            })

        print(
            f"{label}: {n_carriers} carriers, "
            f"score={observed}, "
            f"P={p_value:.4f}",
            flush=True
        )

print("\n[4] Correcting for multiple tests")

results_df = pd.DataFrame(results)

if results_df.empty:
    raise RuntimeError("No valid phylogenetic tests")

# Benjamini-Hochberg FDR correction.
p = results_df["Permutation_P"].to_numpy(float)
order = np.argsort(p)
m = len(p)

adjusted = np.empty(m, dtype=float)
ranked = p[order] * m / np.arange(1, m + 1)
ranked = np.minimum.accumulate(ranked[::-1])[::-1]

adjusted[order] = np.clip(ranked, 0, 1)

results_df["FDR_Adjusted_P"] = adjusted

results_df = results_df.sort_values(
    ["FDR_Adjusted_P", "Carrier_Genomes"],
    ascending=[True, False]
)

genome_df = pd.DataFrame(genome_records)

print("\n[5] Saving results")

with pd.ExcelWriter(OUTPUT, engine="openpyxl") as writer:

    results_df.to_excel(
        writer,
        sheet_name="PHYLOGENETIC_TESTS",
        index=False
    )

    genome_df.to_excel(
        writer,
        sheet_name="GENOME_VARIANT_STATES",
        index=False
    )

    pd.DataFrame([{
        "Method": "Fitch parsimony with within-species permutations",
        "Permutations": N_PERMUTATIONS,
        "Random_Seed": RANDOM_SEED,
        "Correction": "Benjamini-Hochberg FDR",
        "Tree": str(TREE_FILE),
        "Reference": "Species-specific study-modal protein",
        "Limitation": (
            "Exploratory phylogenetic clustering only; "
            "no phenotype-based resistance inference"
        )
    }]).to_excel(
        writer,
        sheet_name="METHODS",
        index=False
    )

print("\n" + "=" * 74)
print("PHYLOGENETIC VALIDATION COMPLETED")
print("=" * 74)

print(results_df.to_string(index=False))

print("\nOUTPUT:")
print(OUTPUT)

print("\nIMPORTANT:")
print("Observed score is a minimum-change parsimony statistic.")
print("It is not a direct estimate of independent mutation events.")
print("Results depend on the existing Mash/FastME topology.")
print("Phylogenetic clustering does not establish resistance.")
print("=" * 74)
