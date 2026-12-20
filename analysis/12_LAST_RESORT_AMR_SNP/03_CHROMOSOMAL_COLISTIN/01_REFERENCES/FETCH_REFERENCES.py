#!/usr/bin/env python3

from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from io import StringIO
from xml.etree import ElementTree
import time
import csv

from Bio import SeqIO

OUT = Path(
    "/home/s/Desktop/Citrobacter_NCBI/"
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN/01_REFERENCES"
)

OUT.mkdir(parents=True, exist_ok=True)

SPECIES = [
    "Citrobacter freundii",
    "Citrobacter portucalensis",
    "Citrobacter koseri",
    "Citrobacter braakii",
    "Citrobacter amalonaticus"
]

GENES = ["pmrA", "pmrB", "phoP", "phoQ", "mgrB"]

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def request(endpoint, params):
    url = BASE + endpoint + "?" + urlencode(params)

    for attempt in range(4):
        try:
            req = Request(
                url,
                headers={"User-Agent": "CitrobacterResearch/1.0"}
            )
            with urlopen(req, timeout=35) as response:
                result = response.read().decode("utf-8")

            time.sleep(0.4)
            return result

        except Exception as exc:
            print(f"  Request failed: {exc}")
            time.sleep(2 * (attempt + 1))

    return None


def candidate_ids(species, gene):

    query = (
        f'"{species}"[Organism] AND '
        f'({gene}[Gene] OR {gene}[Title]) AND '
        'srcdb_refseq[PROP]'
    )

    result = request(
        "esearch.fcgi",
        {
            "db": "protein",
            "term": query,
            "retmax": 15,
            "retmode": "xml",
            "tool": "CitrobacterColistinStudy"
        }
    )

    if not result:
        return []

    try:
        root = ElementTree.fromstring(result)
        return [
            element.text
            for element in root.findall("./IdList/Id")
            if element.text
        ]
    except Exception:
        return []


def exact_gene_annotation(record, gene):

    target = gene.lower()

    for feature in record.features:
        qualifiers = feature.qualifiers
        named_genes = [
            x.lower()
            for x in qualifiers.get("gene", [])
        ]

        if target in named_genes:
            return True

    return False


def fetch_candidate(ids, species, gene):

    if not ids:
        return None

    result = request(
        "efetch.fcgi",
        {
            "db": "protein",
            "id": ",".join(ids),
            "rettype": "gp",
            "retmode": "text",
            "tool": "CitrobacterColistinStudy"
        }
    )

    if not result:
        return None

    try:
        records = list(
            SeqIO.parse(StringIO(result), "genbank")
        )
    except Exception:
        return None

    accepted = []

    for record in records:

        organism = record.annotations.get("organism", "")

        if organism.lower() != species.lower():
            continue

        if not exact_gene_annotation(record, gene):
            continue

        if not record.id.startswith(("WP_", "NP_", "YP_")):
            continue

        sequence = str(record.seq).upper()

        if not sequence or "*" in sequence:
            continue

        if not set(sequence).issubset(set("ACDEFGHIKLMNPQRSTVWY")):
            continue

        accepted.append(record)

    if not accepted:
        return None

    # This is a candidate selection, not a declaration
    # that the protein is a validated wild-type reference.
    return accepted[0]


print("=" * 72)
print("CITROBACTER CHROMOSOMAL COLISTIN REFERENCE RETRIEVAL")
print("=" * 72)

fasta = OUT / "Citrobacter_PmrAB_PhoPQ_MgrB_REFSEQ_CANDIDATES.faa"
manifest = OUT / "REFERENCE_CANDIDATE_MANIFEST.tsv"

rows = []
downloaded = 0

with fasta.open("w") as handle:

    for species in SPECIES:

        print(f"\nSPECIES: {species}", flush=True)

        for gene in GENES:

            print(f"  Searching {gene} ...", flush=True)

            ids = candidate_ids(species, gene)

            record = fetch_candidate(
                ids, species, gene
            )

            if record is None:
                print("    NOT FOUND / NOT VERIFIED")

                rows.append({
                    "Species": species,
                    "Gene": gene,
                    "Reference_Accession": "",
                    "Protein_Length": "",
                    "Description": "",
                    "Status": "No exact gene-annotated RefSeq candidate"
                })
                continue

            accession = record.id
            sequence = str(record.seq)

            label = (
                species.replace(" ", "_")
                + "|" + gene
                + "|" + accession
            )

            handle.write(f">{label}\n")

            for i in range(0, len(sequence), 80):
                handle.write(sequence[i:i+80] + "\n")

            rows.append({
                "Species": species,
                "Gene": gene,
                "Reference_Accession": accession,
                "Protein_Length": len(sequence),
                "Description": record.description,
                "Status": "Candidate retrieved; requires verification"
            })

            downloaded += 1

            print(
                f"    FOUND: {accession} "
                f"({len(sequence)} aa)",
                flush=True
            )

with manifest.open("w", newline="") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "Species",
            "Gene",
            "Reference_Accession",
            "Protein_Length",
            "Description",
            "Status"
        ],
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)

print("\n" + "=" * 72)
print("REFERENCE SEARCH COMPLETED")
print("=" * 72)

print("Species:", len(SPECIES))
print("Target genes:", len(GENES))
print("Expected combinations:", len(SPECIES) * len(GENES))
print("Reference candidates retrieved:", downloaded)

print("\nREFERENCE FASTA:")
print(fasta)

print("\nREFERENCE MANIFEST:")
print(manifest)

print("\nMissing references must be reviewed separately.")
print("Downloaded proteins are candidates, not yet validated controls.")
print("=" * 72)
