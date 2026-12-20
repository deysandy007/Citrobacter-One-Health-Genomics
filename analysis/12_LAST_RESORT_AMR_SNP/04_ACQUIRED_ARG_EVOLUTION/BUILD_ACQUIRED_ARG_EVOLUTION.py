#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.Align import PairwiseAligner
import pandas as pd
import numpy as np
import re

# ============================================================
# PATHS
# ============================================================

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

OUT = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "04_ACQUIRED_ARG_EVOLUTION"
)

OUT.mkdir(parents=True, exist_ok=True)

MASTER = ROOT / (
    "07_FINAL_INTEGRATED_MASTER/"
    "Citrobacter_FINAL_ONE_HEALTH_GENOMIC_MASTER_WITH_MLST_CGMLST.xlsx"
)

PROTEIN_BOOK = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "02_PROTEIN_VARIANTS/"
    "Citrobacter_2129_LAST_RESORT_PROTEIN_VARIATION.xlsx"
)

PROTEIN_FASTA = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "02_PROTEIN_VARIANTS/"
    "Citrobacter_LAST_RESORT_ARG_PROTEINS.faa"
)

ARG_BOOK = ROOT / (
    "12_LAST_RESORT_AMR_SNP/"
    "Citrobacter_2129_LAST_RESORT_ARG_MASTER.xlsx"
)

OUTPUT = OUT / (
    "Citrobacter_2129_ACQUIRED_LAST_RESORT_ARG_EVOLUTION_MASTER.xlsx"
)

REFERENCE_FASTA = OUT / (
    "Citrobacter_ACQUIRED_ARG_STUDY_REFERENCE_PROTEINS.faa"
)

# ============================================================
# FAMILY DEFINITIONS
# ============================================================

# Named reference alleles are prioritized if observed.
# If none exists, a documented alternative is selected
# from the observed dataset.

PREFERRED = {
    "NDM": "blaNDM-1",
    "KPC": "blaKPC-2",
    "IMP": "blaIMP-1",
    "VIM": "blaVIM-1",
    "OXA48": "blaOXA-48",
    "GES": "blaGES-1",
    "MCR1": "mcr-1.1",
    "MCR3": "mcr-3.5",
    "MCR8": "mcr-8.1",
    "MCR10": "mcr-10.1",
    "TETX": "tet(X)",
}

OXA48_LIKE = {
    48, 54, 162, 163, 181, 204, 232,
    244, 245, 247, 370, 405, 436,
    438, 484, 505, 514, 515, 517,
    519, 535, 546
}

MIN_COMPLETE_COVERAGE = 0.90


def norm(value):
    return re.sub(
        r"[^a-z0-9]",
        "",
        str(value).lower()
    )


def find_column(df, names):
    lookup = {
        norm(c): c
        for c in df.columns
    }

    for name in names:
        if norm(name) in lookup:
            return lookup[norm(name)]

    return None


def gene_family(gene):
    g = str(gene).lower().strip()

    for family in ["ndm", "kpc", "imp", "vim", "ges"]:
        if re.match(rf"^bla{family}(?:[-_0-9]|$)", g):
            return family.upper()

    oxa = re.match(
        r"^blaoxa[-_]?(\d+)(?:$|[-_.])",
        g
    )

    if oxa and int(oxa.group(1)) in OXA48_LIKE:
        return "OXA48"

    mcr = re.match(
        r"^mcr[-_]?(\d+)(?:$|[._-])",
        g
    )

    if mcr:
        return "MCR" + mcr.group(1)

    if re.match(r"^tet[\(_-]?x[\)_-]?\d*$", g):
        return "TETX"

    for component in [
        "tmexc", "tmexd", "toprj"
    ]:
        if re.match(
            rf"^{component}\d*(?:$|[-_.])",
            g
        ):
            return component.upper()

    return None


def antibiotic_group(family):
    if family in {
        "NDM", "KPC", "IMP", "VIM", "OXA48", "GES"
    }:
        return "CARBAPENEM_RELEVANT"

    if family.startswith("MCR"):
        return "COLISTIN"

    if family in {
        "TETX", "TMEXC", "TMEXD", "TOPRJ"
    }:
        return "TIGECYCLINE_RELEVANT"

    return "OTHER"


def clean_sequence(seq):
    seq = str(seq).upper()

    # Remove only a terminal translation stop.
    if seq.endswith("*"):
        seq = seq[:-1]

    if not seq:
        return None

    if not set(seq).issubset(
        set("ACDEFGHIKLMNPQRSTVWY")
    ):
        return None

    return seq


def select_reference(family, subset):
    """
    Choose an observed full-length study reference.

    First preference:
      modal sequence of the named anchor allele.

    Otherwise:
      modal sequence of the most common named allele.

    Sequences must be >=90% of the maximum observed
    length for the family.
    """

    max_len = subset["Protein_Length"].max()

    eligible = subset[
        subset["Protein_Length"]
        >= MIN_COMPLETE_COVERAGE * max_len
    ].copy()

    if eligible.empty:
        return None

    preferred = PREFERRED.get(family)

    anchor_subset = pd.DataFrame()

    if preferred:
        anchor_subset = eligible[
            eligible["Gene"].astype(str).str.lower()
            == preferred.lower()
        ]

    if not anchor_subset.empty:
        chosen_allele = preferred
        selected = anchor_subset
        reference_status = "PREFERRED_STUDY_ALLELE"
    else:
        chosen_allele = (
            eligible["Gene"]
            .value_counts()
            .index[0]
        )

        selected = eligible[
            eligible["Gene"] == chosen_allele
        ]

        reference_status = "FALLBACK_STUDY_ALLELE"

    counts = Counter(
        selected["Protein_Sequence"]
    )

    reference_sequence = counts.most_common(1)[0][0]

    source = selected[
        selected["Protein_Sequence"]
        == reference_sequence
    ].sort_values(
        ["Genome", "Sequence_ID"]
    ).iloc[0]

    return {
        "Family": family,
        "Reference_Allele": chosen_allele,
        "Reference_Sequence": reference_sequence,
        "Reference_Length": len(reference_sequence),
        "Reference_Genome": source["Genome"],
        "Reference_Sequence_ID": source["Sequence_ID"],
        "Reference_Status": reference_status,
        "Reference_Source": "Observed study protein",
        "Reference_Accession": "",
        "Clinically_Validated": False,
    }


def alignment_events(reference, query):
    """
    Return compact amino-acid substitutions and
    gap blocks with reference-relative coordinates.
    """

    alignment = aligner.align(reference, query)[0]

    coordinates = alignment.indices

    changes = []
    gaps = []

    for column_index in range(
        coordinates.shape[1]
    ):
        ri = int(coordinates[0, column_index])
        qi = int(coordinates[1, column_index])

        if ri >= 0 and qi >= 0:
            if reference[ri] != query[qi]:
                changes.append({
                    "Event": "SUBSTITUTION",
                    "Reference_Position": ri + 1,
                    "Query_Position": qi + 1,
                    "Reference_AA": reference[ri],
                    "Alternative_AA": query[qi],
                    "Change": (
                        f"{reference[ri]}"
                        f"{ri + 1}"
                        f"{query[qi]}"
                    ),
                    "Internal": True,
                    "Length_AA": 1,
                })

        elif ri < 0:
            gaps.append(
                (column_index, "INSERTION", ri, qi)
            )

        elif qi < 0:
            gaps.append(
                (column_index, "DELETION", ri, qi)
            )

    # Merge adjacent gap positions into blocks.
    blocks = []

    for column, kind, ri, qi in gaps:

        if (
            blocks
            and blocks[-1]["kind"] == kind
            and blocks[-1]["end_column"] + 1 == column
        ):
            blocks[-1]["end_column"] = column
            blocks[-1]["positions"].append((ri, qi))
        else:
            blocks.append({
                "kind": kind,
                "start_column": column,
                "end_column": column,
                "positions": [(ri, qi)],
            })

    alignment_length = coordinates.shape[1]

    for block in blocks:
        kind = block["kind"]

        terminal = (
            block["start_column"] == 0
            or block["end_column"] == alignment_length - 1
        )

        positions = block["positions"]

        ref_pos = [
            ri + 1
            for ri, _ in positions
            if ri >= 0
        ]

        query_pos = [
            qi + 1
            for _, qi in positions
            if qi >= 0
        ]

        changes.append({
            "Event": (
                "TERMINAL_" + kind
                if terminal
                else "INTERNAL_" + kind
            ),
            "Reference_Position": (
                min(ref_pos)
                if ref_pos else np.nan
            ),
            "Query_Position": (
                min(query_pos)
                if query_pos else np.nan
            ),
            "Reference_AA": "",
            "Alternative_AA": "",
            "Change": (
                f"{kind}_"
                f"{len(positions)}AA_"
                f"ALIGNMENT_COLUMN_{block['start_column']+1}"
            ),
            "Internal": not terminal,
            "Length_AA": len(positions),
        })

    return changes


# ============================================================
# LOAD DATA
# ============================================================

print("=" * 78)
print("CITROBACTER — ACQUIRED LAST-RESORT ARG PROTEIN EVOLUTION")
print("=" * 78)

for path in [
    MASTER,
    PROTEIN_BOOK,
    PROTEIN_FASTA,
    ARG_BOOK
]:
    if not path.is_file():
        raise FileNotFoundError(path)

if OUTPUT.exists() or REFERENCE_FASTA.exists():
    raise RuntimeError(
        "Output already exists. Previous results are preserved."
    )

print("\n[1] Reading complete genome master")

master = pd.read_excel(
    MASTER,
    sheet_name="FINAL_INTEGRATED_MASTER"
)

id_col = find_column(
    master,
    ["Assembly_Accession"]
)

species_col = find_column(
    master,
    ["Species"]
)

country_col = find_column(
    master,
    ["Country", "Collection_Country"]
)

onehealth_col = find_column(
    master,
    [
        "One_Health_Category",
        "One_Health_Source",
        "OneHealth_Source"
    ]
)

if id_col is None:
    raise RuntimeError(
        "Assembly accession column missing"
    )

master["_Genome"] = master[id_col].astype(str)

if len(master) != 2129:
    raise RuntimeError(
        "Master must contain 2129 genomes"
    )

if master["_Genome"].duplicated().any():
    raise RuntimeError(
        "Duplicate genome accessions"
    )

meta = master.set_index("_Genome")

print("Genomes:", len(meta))

print("\n[2] Reading acquired ARG protein metadata")

protein_meta = pd.read_excel(
    PROTEIN_BOOK,
    sheet_name="EXTRACTED_PROTEINS"
)

print(
    "Previous protein records:",
    len(protein_meta)
)

print("\n[3] Reading actual protein sequences")

sequences = {}

for record in SeqIO.parse(
    str(PROTEIN_FASTA),
    "fasta"
):
    cleaned = clean_sequence(record.seq)

    if cleaned:
        sequences[record.id] = cleaned

protein_meta["Protein_Sequence"] = (
    protein_meta["Sequence_ID"]
    .map(sequences)
)

missing_sequences = (
    protein_meta["Protein_Sequence"]
    .isna()
    .sum()
)

if missing_sequences:
    print(
        "WARNING: Invalid or missing proteins:",
        missing_sequences
    )

protein_meta = protein_meta.dropna(
    subset=["Protein_Sequence"]
).copy()

protein_meta["Protein_Length"] = (
    protein_meta["Protein_Sequence"].str.len()
)

protein_meta["Family"] = (
    protein_meta["Gene"].map(gene_family)
)

protein_meta = protein_meta[
    protein_meta["Family"].notna()
].copy()

protein_meta["Antibiotic_Group"] = (
    protein_meta["Family"].map(antibiotic_group)
)

print(
    "Proteins selected for family comparisons:",
    len(protein_meta)
)

print(
    "Families:",
    protein_meta["Family"].nunique()
)

# ============================================================
# DEFINE STUDY REFERENCE SEQUENCES
# ============================================================

print("\n[4] Selecting reference proteins")

references = {}
reference_rows = []

for family, group in protein_meta.groupby("Family"):

    reference = select_reference(
        family, group
    )

    if reference is None:
        print(
            "NO ACCEPTABLE REFERENCE:",
            family
        )
        continue

    references[family] = reference

    reference_rows.append({
        key: value
        for key, value in reference.items()
        if key != "Reference_Sequence"
    })

    print(
        family,
        "|",
        reference["Reference_Allele"],
        "|",
        reference["Reference_Length"],
        "aa |",
        reference["Reference_Genome"]
    )

with REFERENCE_FASTA.open("w") as handle:

    for family, ref in sorted(
        references.items()
    ):
        label = (
            f"{family}|"
            f"{ref['Reference_Allele']}|"
            f"{ref['Reference_Genome']}|"
            f"{ref['Reference_Status']}"
        )

        handle.write(
            f">{label}\n"
        )

        sequence = ref["Reference_Sequence"]

        for i in range(
            0, len(sequence), 80
        ):
            handle.write(
                sequence[i:i+80] + "\n"
            )


# ============================================================
# PROTEIN ALIGNMENT
# ============================================================

print("\n[5] Comparing acquired ARG proteins")

aligner = PairwiseAligner()

aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -8
aligner.extend_gap_score = -0.5

protein_results = []
mutation_records = []

for index, row in enumerate(
    protein_meta.itertuples(index=False),
    1
):

    family = row.Family

    if family not in references:
        continue

    reference = references[family]

    ref_seq = reference["Reference_Sequence"]
    query_seq = row.Protein_Sequence

    events = alignment_events(
        ref_seq, query_seq
    )

    ref_length = len(ref_seq)
    query_length = len(query_seq)

    coverage_ratio = (
        min(ref_length, query_length)
        / max(ref_length, query_length)
    )

    substitutions = [
        x for x in events
        if x["Event"] == "SUBSTITUTION"
    ]

    terminal_gaps = [
        x for x in events
        if x["Event"].startswith("TERMINAL_")
    ]

    internal_gaps = [
        x for x in events
        if x["Event"].startswith("INTERNAL_")
    ]

    if coverage_ratio < MIN_COMPLETE_COVERAGE:
        qc_status = "PARTIAL_OR_LENGTH_DIVERGENT"

    elif terminal_gaps:
        qc_status = "TERMINAL_LENGTH_DIFFERENCE"

    elif internal_gaps:
        qc_status = "CANDIDATE_INTERNAL_INDEL"

    else:
        qc_status = "FULL_LENGTH_COMPARABLE"

    genome = str(row.Genome)

    species = (
        meta.at[genome, species_col]
        if genome in meta.index and species_col
        else ""
    )

    country = (
        meta.at[genome, country_col]
        if genome in meta.index and country_col
        else ""
    )

    onehealth = (
        meta.at[genome, onehealth_col]
        if genome in meta.index and onehealth_col
        else ""
    )

    protein_results.append({
        "Genome": genome,
        "Species": species,
        "Country": country,
        "One_Health_Source": onehealth,
        "Antibiotic_Group": row.Antibiotic_Group,
        "Family": family,
        "Gene_Allele": row.Gene,
        "Protein_ID": row.Sequence_ID,
        "Protein_Length": query_length,
        "Reference_Allele": reference["Reference_Allele"],
        "Reference_Genome": reference["Reference_Genome"],
        "Reference_Length": ref_length,
        "Reference_Status": reference["Reference_Status"],
        "Length_Coverage_Ratio": round(
            coverage_ratio, 4
        ),
        "Substitution_Count": len(substitutions),
        "Terminal_Gap_Blocks": len(terminal_gaps),
        "Internal_Gap_Blocks": len(internal_gaps),
        "QC_Status": qc_status,
        "Mutation_Interpretation": (
            "Reference-relative protein difference; "
            "resistance effect not established"
        ),
    })

    for event in events:

        mutation_records.append({
            "Genome": genome,
            "Species": species,
            "Country": country,
            "One_Health_Source": onehealth,
            "Antibiotic_Group": row.Antibiotic_Group,
            "Family": family,
            "Gene_Allele": row.Gene,
            "Protein_ID": row.Sequence_ID,
            "Reference_Allele": reference["Reference_Allele"],
            "Reference_Genome": reference["Reference_Genome"],
            "Reference_Status": reference["Reference_Status"],
            "Protein_QC": qc_status,
            **event,
            "Resistance_Evidence": (
                "Not assessed; requires curated "
                "mutation evidence or phenotype"
            ),
        })

    if index % 250 == 0:
        print(
            f"Processed {index}/{len(protein_meta)} proteins",
            flush=True
        )

protein_df = pd.DataFrame(protein_results)
mutation_df = pd.DataFrame(mutation_records)

print(
    "Protein comparisons:",
    len(protein_df)
)

print(
    "Alignment event records:",
    len(mutation_df)
)

# ============================================================
# FAMILY AND ALLELE PREVALENCE
# ============================================================

print("\n[6] Calculating ARG-family prevalence")

family_prevalence = (
    protein_df[
        ["Genome", "Family", "Antibiotic_Group"]
    ]
    .drop_duplicates()
    .groupby(
        ["Antibiotic_Group", "Family"]
    )
    .agg(
        Genomes=("Genome", "nunique")
    )
    .reset_index()
)

family_prevalence["Prevalence_Percent"] = (
    family_prevalence["Genomes"]
    / 2129 * 100
).round(3)

allele_prevalence = (
    protein_df[
        ["Genome", "Family", "Gene_Allele"]
    ]
    .drop_duplicates()
    .groupby(
        ["Family", "Gene_Allele"]
    )
    .agg(
        Genomes=("Genome", "nunique")
    )
    .reset_index()
)

allele_prevalence["Prevalence_Percent"] = (
    allele_prevalence["Genomes"]
    / 2129 * 100
).round(3)

species_prevalence = (
    protein_df[
        ["Genome", "Species", "Family"]
    ]
    .drop_duplicates()
    .groupby(
        ["Species", "Family"]
    )
    .agg(
        Genomes_With_Family=("Genome", "nunique")
    )
    .reset_index()
)

species_denominators = (
    master.groupby(species_col)
    .size()
    .rename("Species_Genomes")
    .reset_index()
    .rename(columns={
        species_col: "Species"
    })
)

species_prevalence = (
    species_prevalence.merge(
        species_denominators,
        on="Species",
        how="left"
    )
)

species_prevalence["Prevalence_Percent"] = (
    species_prevalence["Genomes_With_Family"]
    / species_prevalence["Species_Genomes"]
    * 100
).round(3)

# ============================================================
# UNIQUE PROTEIN VARIANTS
# ============================================================

print("\n[7] Summarizing amino-acid substitutions")

if not mutation_df.empty:

    substitutions_only = mutation_df[
        mutation_df["Event"] == "SUBSTITUTION"
    ].copy()

    # Exclude partial and length-divergent protein calls
    # from the high-confidence exploratory ranking.
    comparable = substitutions_only[
        substitutions_only["Protein_QC"]
        == "FULL_LENGTH_COMPARABLE"
    ].copy()

    ranked_variants = (
        comparable[
            [
                "Genome", "Family",
                "Reference_Allele",
                "Gene_Allele", "Change"
            ]
        ]
        .drop_duplicates()
        .groupby(
            [
                "Family",
                "Reference_Allele",
                "Gene_Allele",
                "Change"
            ]
        )
        .agg(
            Genomes_With_Change=("Genome", "nunique")
        )
        .reset_index()
        .sort_values(
            "Genomes_With_Change",
            ascending=False
        )
    )

else:
    ranked_variants = pd.DataFrame(columns=[
        "Family", "Reference_Allele",
        "Gene_Allele", "Change",
        "Genomes_With_Change"
    ])

# ============================================================
# COMPLETE 2,129-GENOME MASTER
# ============================================================

print("\n[8] Integrating acquired ARG variation into master")

integrated = master.copy()

for family in sorted(references):

    subset = protein_df[
        protein_df["Family"] == family
    ]

    gene_map = (
        subset.groupby("Genome")["Gene_Allele"]
        .agg(
            lambda x: "; ".join(
                sorted(set(x.astype(str)))
            )
        )
        .to_dict()
    )

    count_map = (
        subset.groupby("Genome")["Substitution_Count"]
        .sum()
        .to_dict()
    )

    integrated[
        family + "_Detected_Alleles"
    ] = (
        integrated["_Genome"]
        .map(gene_map)
        .fillna("")
    )

    integrated[
        family + "_Protein_Substitution_Count"
    ] = (
        integrated["_Genome"]
        .map(count_map)
        .fillna(0)
        .astype(int)
    )

# Original master columns remain unchanged.
if len(integrated) != 2129:
    raise RuntimeError(
        "Integrated master row count changed"
    )

# ============================================================
# QC
# ============================================================

qc = (
    protein_df.groupby(
        ["Family", "QC_Status"]
    )
    .size()
    .reset_index(name="Proteins")
)

event_summary = (
    mutation_df.groupby(
        ["Family", "Event"]
    )
    .size()
    .reset_index(name="Event_Records")
)

# ============================================================
# EXPORT
# ============================================================

print("\n[9] Writing Excel workbook")

with pd.ExcelWriter(
    OUTPUT,
    engine="openpyxl"
) as writer:

    integrated.to_excel(
        writer,
        sheet_name="COMPLETE_2129_MASTER",
        index=False
    )

    protein_df.to_excel(
        writer,
        sheet_name="ARG_PROTEIN_COMPARISONS",
        index=False
    )

    mutation_df.to_excel(
        writer,
        sheet_name="AA_CHANGES_AND_INDELS",
        index=False
    )

    ranked_variants.to_excel(
        writer,
        sheet_name="RANKED_AA_SUBSTITUTIONS",
        index=False
    )

    allele_prevalence.to_excel(
        writer,
        sheet_name="ALLELE_PREVALENCE",
        index=False
    )

    family_prevalence.to_excel(
        writer,
        sheet_name="FAMILY_PREVALENCE",
        index=False
    )

    species_prevalence.to_excel(
        writer,
        sheet_name="SPECIES_PREVALENCE",
        index=False
    )

    pd.DataFrame(
        reference_rows
    ).to_excel(
        writer,
        sheet_name="REFERENCE_MANIFEST",
        index=False
    )

    qc.to_excel(
        writer,
        sheet_name="PROTEIN_QC",
        index=False
    )

    event_summary.to_excel(
        writer,
        sheet_name="ALIGNMENT_EVENTS",
        index=False
    )

    pd.DataFrame([
        {
            "Topic": "Study scope",
            "Explanation": (
                "2129 Citrobacter genomes; "
                "acquired ARG protein comparisons."
            )
        },
        {
            "Topic": "Reference source",
            "Explanation": (
                "Study-derived, named allele protein. "
                "Not an independently curated "
                "reference accession."
            )
        },
        {
            "Topic": "Protein alignment",
            "Explanation": (
                "Biopython global pairwise alignment. "
                "Positions are reference-relative."
            )
        },
        {
            "Topic": "Mutation interpretation",
            "Explanation": (
                "Differences between alleles are not "
                "automatically resistance-conferring."
            )
        },
        {
            "Topic": "Terminal gaps",
            "Explanation": (
                "May reflect partial calls, altered starts "
                "or reference length differences."
            )
        },
        {
            "Topic": "Tigecycline",
            "Explanation": (
                "tmexC, tmexD and toprJ compared "
                "as separate protein families."
            )
        },
        {
            "Topic": "GES",
            "Explanation": (
                "GES alleles require separate "
                "carbapenemase-activity interpretation."
            )
        },
        {
            "Topic": "Phenotype",
            "Explanation": (
                "Genomic variation does not prove "
                "antibiotic susceptibility or resistance."
            )
        }
    ]).to_excel(
        writer,
        sheet_name="METHODS_AND_LIMITATIONS",
        index=False
    )

print("\n" + "=" * 78)
print("ACQUIRED ARG PROTEIN EVOLUTION COMPLETED")
print("=" * 78)

print("Genomes in study:", len(integrated))
print("Acquired ARG proteins:", len(protein_df))
print("Reference protein families:", len(references))
print("Alignment event records:", len(mutation_df))
print("Ranked substitution combinations:", len(ranked_variants))

print("\nFAMILY PREVALENCE:")
print(
    family_prevalence.to_string(index=False)
)

print("\nTOP 20 REFERENCE-RELATIVE SUBSTITUTIONS:")

if not ranked_variants.empty:
    print(
        ranked_variants.head(20).to_string(index=False)
    )

print("\nPROTEIN QUALITY CONTROL:")
print(qc.to_string(index=False))

print("\nEXCEL:")
print(OUTPUT)

print("\nREFERENCE FASTA:")
print(REFERENCE_FASTA)

print("\nIMPORTANT:")
print(
    "This analysis identifies between-allele and "
    "within-family protein differences."
)
print(
    "It does not establish newly evolved resistance "
    "mutations or changes in susceptibility."
)
print("=" * 78)
