#!/usr/bin/env python3

from pathlib import Path

folder = Path(
    "/home/s/Desktop/Citrobacter_NCBI/"
    "12_LAST_RESORT_AMR_SNP/"
    "03_CHROMOSOMAL_COLISTIN/"
    "09_SEPARATE_SPECIES_FIGURES"
)

script = folder / "MAKE_TWO_SPECIES_FIGURES.py"

text = script.read_text()

replacements = [

    # Keep every country, but shorten the visual
    # isolation-source legend without discarding any raw data.
    (
        '''    isolation_sources = sorted(
        set(subset["Plot_Isolation"])
    )''',

        '''    # Retain every original isolation source in Excel.
    # Display the 12 most frequent recorded categories
    # separately; group the remainder only in the figure.
    isolation_counts = subset["Plot_Isolation"].value_counts()

    main_isolation_sources = [
        name
        for name in isolation_counts.index
        if name != "Missing"
    ][:12]

    isolation_sources = list(main_isolation_sources)

    if any(
        name not in main_isolation_sources
        and name != "Missing"
        for name in isolation_counts.index
    ):
        isolation_sources.append("Other recorded sources")

    if "Missing" in isolation_counts.index:
        isolation_sources.append("Missing")'''
    ),

    # Set clear, non-overlapping colours for pooled categories.
    (
        '''    isolation_colors = categorical_colors(
        isolation_sources, offset=30
    )''',

        '''    isolation_colors = categorical_colors(
        isolation_sources, offset=30
    )

    isolation_colors["Other recorded sources"] = "#A7A1B7"
    isolation_colors["Missing"] = MISSING_COLOR'''
    ),

    # Map raw isolation descriptions to display categories.
    (
        '''        colors[i, 2] = to_rgba(
            isolation_colors[isolation]
        )''',

        '''        isolation_display = (
            isolation
            if isolation in main_isolation_sources
            else (
                "Missing"
                if isolation == "Missing"
                else "Other recorded sources"
            )
        )

        colors[i, 2] = to_rgba(
            isolation_colors[isolation_display]
        )'''
    ),

    # Make the canvas tall enough for the calculated legend,
    # accounting for the legend occupying 86% of its height.
    (
        '''    FIG_W = 22
    FIG_H = max(14.5, legend_required + 1.7)''',

        '''    FIG_W = 22
    FIG_H = max(
        22.0,
        (legend_required + 3.5) / 0.860
    )'''
    ),

    # Preserve any previous figure versions.
    (
        '''"prefix": "FIG_01_C_FREUNDII_PHOQ",''',
        '''"prefix": "FIG_01_C_FREUNDII_PHOQ_V2",'''
    ),

    (
        '''"prefix": "FIG_02_C_PORTUCALENSIS_PMRB",''',
        '''"prefix": "FIG_02_C_PORTUCALENSIS_PMRB_V2",'''
    ),

    (
        '''"Citrobacter_TWO_SPECIES_FIGURE_SOURCE_MASTER.xlsx"''',
        '''"Citrobacter_TWO_SPECIES_FIGURE_SOURCE_MASTER_V2.xlsx"'''
    ),
]

for old, new in replacements:

    count = text.count(old)

    if count != 1:
        raise RuntimeError(
            f"Expected exactly one occurrence, found {count}:\n"
            f"{old[:130]}"
        )

    text = text.replace(old, new, 1)

script.write_text(text)

print("=" * 65)
print("CITROBACTER FIGURE LEGEND REPAIR")
print("=" * 65)
print("Country legend: ALL COUNTRIES")
print("One Health legend: ALL CATEGORIES")
print("Isolation-source legend: TOP 12 + OTHER + MISSING")
print("Original isolation values: PRESERVED IN EXCEL")
print("Legend canvas height: AUTOMATICALLY ADJUSTED")
print("Previous figure filenames: PRESERVED")
print("Script patched successfully.")
print("=" * 65)
