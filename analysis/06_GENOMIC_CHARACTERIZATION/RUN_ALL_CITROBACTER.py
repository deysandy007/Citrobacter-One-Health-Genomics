#!/usr/bin/env python3

import os
import sys
import json
import shutil
import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter

import pandas as pd

# ============================================================
# PROJECT
# ============================================================

ROOT = Path("/home/s/Desktop/Citrobacter_NCBI")

MASTER = ROOT / (
    "01_METADATA/"
    "Citrobacter_FINAL_ONE_HEALTH_MASTER.xlsx"
)

TREE = ROOT / (
    "05_PHYLOGENY/"
    "Citrobacter_2129_FINAL_TREE.nwk"
)

OUT = ROOT / "06_GENOMIC_CHARACTERIZATION"

EXPECTED = 2129

WORKERS = {
    "AMRFinderPlus": 8,
    "PADLOC": 8,
    "PlasmidFinder": 1
}

# ============================================================
# EXISTING TOOL INSTALLATIONS
# ============================================================

CONDA = Path("/home/s/miniconda3/envs")

AMR_CANDIDATES = [
    CONDA / "amrfinder_new/bin/amrfinder",
    CONDA / "citrobacter_amr/bin/amrfinder"
]

PADLOC_CANDIDATES = [
    CONDA / "padloc_env/bin/padloc"
]

PLASMID_PYTHON_CANDIDATES = [
    CONDA / "plasmidfinder/bin/python",
    Path(
        "/home/s/Desktop/"
        "Vparahaemolyticus_Climate/"
        "plasmidfinder_env/bin/python"
    )
]

PLASMID_DB = Path(
    "/home/s/Desktop/"
    "Vparahaemolyticus_Climate/"
    "plasmidfinder_db"
)

# ============================================================
# UTILITIES
# ============================================================

def find_tool(candidates, fallback=None):

    for path in candidates:
        if path.is_file():
            return str(path)

    if fallback:
        return shutil.which(fallback)

    return None


def find_plasmid_python():

    for candidate in PLASMID_PYTHON_CANDIDATES:

        if not candidate.is_file():
            continue

        result = subprocess.run(
            [
                str(candidate),
                "-c",
                "import plasmidfinder"
            ],
            capture_output=True,
            text=True
        )

        if result.returncode == 0:
            return str(candidate)

    return None


AMRFINDER = find_tool(
    AMR_CANDIDATES,
    "amrfinder"
)

PADLOC = find_tool(
    PADLOC_CANDIDATES,
    "padloc"
)

PLASMID_PYTHON = find_plasmid_python()

TOOLS = {
    "AMRFinderPlus": AMRFINDER,
    "PADLOC": PADLOC,
    "PlasmidFinder": PLASMID_PYTHON
}

for tool in TOOLS:
    (OUT / tool / "results").mkdir(
        parents=True,
        exist_ok=True
    )
    (OUT / tool / "logs").mkdir(
        parents=True,
        exist_ok=True
    )

# ============================================================
# CHECK SOFTWARE
# ============================================================

print("=" * 75)
print("CITROBACTER SIMULTANEOUS GENOMIC CHARACTERIZATION")
print("=" * 75)

for name, executable in TOOLS.items():

    print(name, ":", executable or "NOT FOUND")

    if not executable:
        raise RuntimeError(
            f"Required tool not found: {name}"
        )

if not PLASMID_DB.is_dir():
    raise RuntimeError(
        f"PlasmidFinder database missing: {PLASMID_DB}"
    )

print("\nChecking AMRFinderPlus database")

result = subprocess.run(
    [AMRFINDER, "--database", "/home/s/miniconda3/envs/amrfinder_new/share/amrfinderplus/data/2026-08-07.1", "--database_version"],
    capture_output=True,
    text=True
)

if result.returncode != 0:
    raise RuntimeError(
        "AMRFinderPlus database unavailable:\n"
        + result.stderr
    )

print((result.stdout + result.stderr).strip())

print("\nChecking PADLOC database")

result = subprocess.run(
    [PADLOC, "--db-version"],
    capture_output=True,
    text=True
)

if result.returncode != 0:
    raise RuntimeError(
        "PADLOC database unavailable:\n"
        + result.stderr
    )

print((result.stdout + result.stderr).strip())

# ============================================================
# LOAD MASTER
# ============================================================

print("\n[1] Loading genome master")

df = pd.read_excel(
    MASTER,
    sheet_name="FINAL_MASTER",
    dtype=str,
    keep_default_na=False
)

if len(df) != EXPECTED:
    raise RuntimeError(
        f"Expected {EXPECTED} genomes; found {len(df)}"
    )

if df["Assembly_Accession"].nunique() != EXPECTED:
    raise RuntimeError(
        "Duplicate assembly accession detected"
    )

for column in [
    "Assembly_Accession",
    "Species",
    "FASTA_Path"
]:
    if column not in df.columns:
        raise RuntimeError(
            f"Missing column: {column}"
        )

for path in df["FASTA_Path"]:

    if not Path(path).is_file():
        raise FileNotFoundError(path)

print("Validated genomes:", len(df))

# ============================================================
# ENVIRONMENTS
# ============================================================

BASE_ENV = os.environ.copy()

BASE_ENV.update({
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1"
})


def tool_environment(executable):

    env = BASE_ENV.copy()

    env["PATH"] = (
        str(Path(executable).parent)
        + os.pathsep
        + BASE_ENV.get("PATH", "")
    )

    return env


AMR_ENV = tool_environment(AMRFINDER)

PADLOC_ENV = tool_environment(PADLOC)

PADLOC_ENV["R_LIBS"] = str(
    CONDA / "padloc_env/lib/R/library"
)

PLASMID_ENV = tool_environment(PLASMID_PYTHON)

# ============================================================
# EXECUTION FUNCTIONS
# ============================================================

def run_command(command, logfile, env):

    with logfile.open("w") as log:

        result = subprocess.run(
            command,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=env
        )

    return result.returncode


def run_amrfinder(row):

    accession = row["Assembly_Accession"]
    fasta = row["FASTA_Path"]

    folder = OUT / "AMRFinderPlus"

    output = (
        folder / "results" /
        f"{accession}_amrfinder.tsv"
    )

    marker = (
        folder / "results" /
        f"{accession}.success"
    )

    logfile = (
        folder / "logs" /
        f"{accession}.log"
    )

    if marker.exists() and output.is_file():
        return accession, "SKIPPED"

    marker.unlink(missing_ok=True)
    output.unlink(missing_ok=True)

    command = [
        AMRFINDER,
        "--database",
        "/home/s/miniconda3/envs/amrfinder_new/share/amrfinderplus/data/2026-08-07.1",
        "--nucleotide",
        fasta,
        "--threads",
        "1",
        "--output",
        str(output)
    ]

    code = run_command(
        command,
        logfile,
        AMR_ENV
    )

    if code != 0 or not output.is_file():
        return accession, "FAILED"

    try:

        table = pd.read_csv(
            output,
            sep="\t",
            nrows=1
        )

        required_columns = {
            "Element symbol",
            "Type",
            "Class"
        }

        if not required_columns.issubset(table.columns):
            return accession, "FAILED"

    except Exception:
        return accession, "FAILED"

    marker.write_text("SUCCESS\n")

    return accession, "SUCCESS"


def run_padloc(row):

    accession = row["Assembly_Accession"]
    fasta = row["FASTA_Path"]

    folder = OUT / "PADLOC"

    result_dir = (
        folder / "results" /
        accession
    )

    marker = (
        folder / "results" /
        f"{accession}.success"
    )

    logfile = (
        folder / "logs" /
        f"{accession}.log"
    )

    if marker.exists() and result_dir.is_dir():
        return accession, "SKIPPED"

    marker.unlink(missing_ok=True)

    # Rerun incomplete directories cleanly.
    if result_dir.exists():
        shutil.rmtree(result_dir)

    # PADLOC v2 requires an existing output directory.
    result_dir.mkdir(parents=True, exist_ok=True)

    command = [
        PADLOC,
        "--fna",
        fasta,
        "--outdir",
        str(result_dir),
        "--cpu",
        "1"
    ]

    code = run_command(
        command,
        logfile,
        PADLOC_ENV
    )

    if code != 0:
        return accession, "FAILED"

    # PADLOC results normally include a
    # *_padloc.csv report, including header-only
    # reports for genomes with no detected systems.
    reports = list(
        result_dir.rglob("*_padloc.csv")
    )

    if not reports:
        return accession, "REVIEW"

    try:
        pd.read_csv(reports[0], nrows=1)
    except pd.errors.EmptyDataError:
        return accession, "REVIEW"
    except Exception:
        return accession, "REVIEW"

    marker.write_text("SUCCESS\n")

    return accession, "SUCCESS"


def run_plasmidfinder(row):

    accession = row["Assembly_Accession"]
    fasta = row["FASTA_Path"]

    folder = OUT / "PlasmidFinder"

    result_dir = (
        folder / "results" /
        accession
    )

    marker = (
        folder / "results" /
        f"{accession}.success"
    )

    logfile = (
        folder / "logs" /
        f"{accession}.log"
    )

    if marker.exists() and result_dir.is_dir():
        return accession, "SKIPPED"

    marker.unlink(missing_ok=True)

    if result_dir.exists():
        shutil.rmtree(result_dir)

    result_dir.mkdir(
        parents=True,
        exist_ok=True
    )

    json_output = (
        result_dir /
        "plasmidfinder_results.json"
    )

    command = [
        PLASMID_PYTHON,
        "-m",
        "plasmidfinder",
        "-i",
        fasta,
        "-o",
        str(result_dir),
        "-p",
        str(PLASMID_DB),
        "-l",
        "0.60",
        "-t",
        "0.95",
        "-j",
        str(json_output)
    ]

    code = run_command(
        command,
        logfile,
        PLASMID_ENV
    )

    if code != 0:
        return accession, "FAILED"

    if not json_output.is_file():
        return accession, "REVIEW"

    try:

        with json_output.open() as handle:
            json.load(handle)

    except Exception:
        return accession, "REVIEW"

    marker.write_text("SUCCESS\n")

    return accession, "SUCCESS"


RUNNERS = {
    "AMRFinderPlus": run_amrfinder,
    "PADLOC": run_padloc,
    "PlasmidFinder": run_plasmidfinder
}

# ============================================================
# RUN ALL THREE CONCURRENTLY
# ============================================================

def run_analysis(name):

    print(
        f"\nSTARTING {name}",
        flush=True
    )

    runner = RUNNERS[name]

    records = df.to_dict("records")

    status = []

    with ThreadPoolExecutor(
        max_workers=WORKERS[name]
    ) as executor:

        futures = {
            executor.submit(
                runner,
                row
            ): row["Assembly_Accession"]
            for row in records
        }

        for index, future in enumerate(
            as_completed(futures), 1
        ):

            accession = futures[future]

            try:
                accession, result = future.result()

            except Exception as exc:

                result = "FAILED"

                print(
                    f"{name}: {accession}: {exc}",
                    flush=True
                )

            status.append({
                "Assembly_Accession": accession,
                "Analysis": name,
                "Status": result
            })

            if index % 50 == 0 or index == EXPECTED:

                counts = Counter(
                    r["Status"]
                    for r in status
                )

                print(
                    f"{name}: "
                    f"[{index}/{EXPECTED}] "
                    f"{dict(counts)}",
                    flush=True
                )

    status_df = pd.DataFrame(status)

    status_df.to_csv(
        OUT / name / "ANALYSIS_STATUS.tsv",
        sep="\t",
        index=False
    )

    print(
        f"\n{name} FINISHED",
        flush=True
    )

    return status_df


# Three independent analysis controllers.
# Each controller schedules its own genome jobs.

print("\n[2] Starting all three analysis pipelines")

all_status = []

with ThreadPoolExecutor(
    max_workers=3
) as executor:

    futures = {
        executor.submit(
            run_analysis,
            name
        ): name
        for name in RUNNERS
    }

    for future in as_completed(futures):

        name = futures[future]

        try:
            result = future.result()
            all_status.append(result)

        except Exception as exc:
            print(
                f"ANALYSIS CONTROLLER FAILED: "
                f"{name}: {exc}",
                flush=True
            )

# ============================================================
# COMBINED STATUS
# ============================================================

print("\n[3] Creating combined analysis status")

if all_status:

    combined = pd.concat(
        all_status,
        ignore_index=True
    )

    combined.to_csv(
        OUT / "CITROBACTER_ALL_ANALYSIS_STATUS.tsv",
        sep="\t",
        index=False
    )

    print("\nFINAL ANALYSIS STATUS")

    print(
        combined.groupby(
            ["Analysis", "Status"]
        ).size().to_string()
    )

else:

    raise RuntimeError(
        "No analysis status reports were generated"
    )

print("\n" + "=" * 75)
print("ALL THREE ANALYSIS CONTROLLERS COMPLETED")
print("=" * 75)

print("Results directory:", OUT)
print("Original genome FASTA files unchanged.")

print(
    "\nNext: Validate gene-level results and "
    "calculate genome-level burdens."
)

