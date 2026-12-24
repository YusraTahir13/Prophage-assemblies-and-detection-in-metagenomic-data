
#!/usr/bin/env python3

"""
STAGE 9.5: Quantitative Prophage Fragmentation Analysis

Project: D02_T2_pilot

Input:
1. short_to_long_blast.tsv
2. long_read_provirus_coordinates.csv

Output:
results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5/

Analysis:
- Number of matching short-read contigs per prophage
- Best single-contig coverage
- Combined coverage
- Distinct-contig depth statistics
- Fragmentation classification
- Representative prophage alignment plot
"""

from pathlib import Path
import logging
import sys

import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch


# ============================================================
# 1. PROJECT PATHS
# ============================================================

PROJECT_DIR = Path("/mnt/d/Metagenomics/D02_T2_pilot")

BLAST_FILE = (
    PROJECT_DIR
    / "results/Stage9_Fragmentation/alignments/short_to_long_blast.tsv"
)

COORDINATES_FILE = (
    PROJECT_DIR
    / "results/Stage9_Fragmentation/provirus_regions/"
    / "long_read_provirus_coordinates.csv"
)

LOG_FILE = PROJECT_DIR / "logs/60_stage9_5_fragmentation_analysis.log"

OUTPUT_DIR = (
    PROJECT_DIR
    / "results/Stage9_Fragmentation/fragmentation_analysis/Stage9_5"
)

TABLE_DIR = OUTPUT_DIR / "tables"
FIGURE_DIR = OUTPUT_DIR / "figures"

SUMMARY_FILE = TABLE_DIR / "fragmentation_summary_all_140.csv"

ALL_DETAILS_FILE = TABLE_DIR / "all_alignment_details.csv"

REP_DETAILS_FILE = TABLE_DIR / "representative_alignment_details.csv"

REP_SELECTION_FILE = TABLE_DIR / "selected_representative.txt"

FIGURE_A_PNG = FIGURE_DIR / "Figure_9_5A_fragmentation_overview.png"
FIGURE_A_PDF = FIGURE_DIR / "Figure_9_5A_fragmentation_overview.pdf"

FIGURE_B_PNG = FIGURE_DIR / "Figure_9_5B_representative_alignment.png"
FIGURE_B_PDF = FIGURE_DIR / "Figure_9_5B_representative_alignment.pdf"

NOTES_FILE = OUTPUT_DIR / "Stage9_5_analysis_notes.txt"


# ============================================================
# 2. ANALYSIS PARAMETERS
# ============================================================

MIN_IDENTITY = 99.0
MIN_QUERY_COVERAGE = 90.0

SINGLE_CONTIG_THRESHOLD = 95.0
COMBINED_COVERAGE_THRESHOLD = 95.0

BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "qlen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qcovhsp"
]


# ============================================================
# 3. LOGGING
# ============================================================

def setup_logging():

    LOG_FILE.parent.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger()

    logger.setLevel(logging.INFO)
    logger.handlers.clear()

    formatter = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(message)s"
    )

    file_handler = logging.FileHandler(
        LOG_FILE,
        mode="w"
    )

    file_handler.setFormatter(formatter)

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setFormatter(formatter)

    logger.addHandler(file_handler)
    logger.addHandler(console_handler)


def create_output_directories():

    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 4. LOAD BLAST ALIGNMENTS
# ============================================================

def load_blast():

    logging.info("Loading BLAST alignments: %s", BLAST_FILE)

    if not BLAST_FILE.exists():

        raise FileNotFoundError(
            f"BLAST file not found: {BLAST_FILE}"
        )

    blast = pd.read_csv(
        BLAST_FILE,
        sep="\t",
        header=None,
        names=BLAST_COLUMNS,
        comment="#"
    )

    if blast.empty:

        raise ValueError(
            "BLAST file contains no alignment records."
        )

    if len(blast.columns) != 12:

        raise ValueError(
            "Expected 12 BLAST columns."
        )

    numeric_columns = [
        "pident",
        "length",
        "qlen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
        "qcovhsp"
    ]

    for column in numeric_columns:

        blast[column] = pd.to_numeric(
            blast[column],
            errors="coerce"
        )

    if blast[numeric_columns].isna().any().any():

        raise ValueError(
            "Invalid or missing numeric values in BLAST file."
        )

    if (blast["pident"] < MIN_IDENTITY).any():

        raise ValueError(
            "BLAST contains alignments below 99% identity. "
            "Please check the input file."
        )

    if (blast["qcovhsp"] < MIN_QUERY_COVERAGE).any():

        raise ValueError(
            "BLAST contains qcovhsp below 90%. "
            "Please check the input file."
        )

    if (blast["length"] <= 0).any():

        raise ValueError(
            "BLAST alignment lengths must be positive."
        )

    if (blast["qlen"] <= 0).any():

        raise ValueError(
            "BLAST query lengths must be positive."
        )

    logging.info(
        "BLAST records loaded: %s",
        f"{len(blast):,}"
    )

    logging.info(
        "BLAST validation passed: minimum identity %.2f%%",
        blast["pident"].min()
    )

    logging.info(
        "Minimum query coverage: %.2f%%",
        blast["qcovhsp"].min()
    )

    return blast


# ============================================================
# 5. LOAD PROPHAGE COORDINATES
# ============================================================

def load_coordinates():

    logging.info(
        "Loading prophage coordinates: %s",
        COORDINATES_FILE
    )

    if not COORDINATES_FILE.exists():

        raise FileNotFoundError(
            f"Coordinate file not found: {COORDINATES_FILE}"
        )

    coordinates = pd.read_csv(COORDINATES_FILE)

    required_columns = [
        "provirus_id",
        "contig_id",
        "start",
        "end",
        "region_length"
    ]

    for column in required_columns:

        if column not in coordinates.columns:

            raise ValueError(
                f"Missing coordinate column: {column}"
            )

    for column in ["start", "end", "region_length"]:

        coordinates[column] = pd.to_numeric(
            coordinates[column],
            errors="coerce"
        )

    if coordinates[required_columns].isna().any().any():

        raise ValueError(
            "Missing or invalid prophage coordinate values."
        )

    if coordinates["provirus_id"].duplicated().any():

        raise ValueError(
            "Duplicate provirus_id values detected."
        )

    coordinates["start"] = coordinates["start"].astype(int)
    coordinates["end"] = coordinates["end"].astype(int)

    coordinates["region_length"] = (
        coordinates["region_length"].astype(int)
    )

    calculated_length = (
        coordinates["end"] - coordinates["start"] + 1
    )

    if not (
        calculated_length == coordinates["region_length"]
    ).all():

        raise ValueError(
            "Coordinate length mismatch. "
            "Expected region_length = end - start + 1."
        )

    if (coordinates["start"] < 1).any():

        raise ValueError(
            "Prophage start coordinates must be >= 1."
        )

    logging.info(
        "Prophage regions loaded: %s",
        len(coordinates)
    )

    return coordinates


# ============================================================
# 6. INTERVAL FUNCTIONS
# ============================================================

def merge_intervals(intervals):

    if not intervals:
        return []

    intervals = sorted(intervals)

    merged = [list(intervals[0])]

    for start, end in intervals[1:]:

        if start <= merged[-1][1] + 1:

            merged[-1][1] = max(
                merged[-1][1],
                end
            )

        else:

            merged.append([start, end])

    return [
        (start, end)
        for start, end in merged
    ]


def interval_length(intervals):

    return sum(
        end - start + 1
        for start, end in intervals
    )


def clip_interval(start, end, region_start, region_end):

    left = max(start, region_start)
    right = min(end, region_end)

    if left > right:
        return None

    return left, right


# ============================================================
# 7. DISTINCT CONTIG DEPTH STATISTICS
# ============================================================

def calculate_depth_statistics(
    per_query_intervals,
    region_length
):

    """
    Input intervals MUST use prophage-relative coordinates:
    1 to region_length.

    Coordinates are 1-based and inclusive.
    """

    events = {}

    for query_id, intervals in per_query_intervals.items():

        for start, end in intervals:

            start = int(start)
            end = int(end)

            if not (
                1 <= start <= end <= region_length
            ):

                raise ValueError(
                    "Invalid prophage-relative interval: "
                    f"{query_id}: {start}-{end}; "
                    f"expected 1-{region_length}"
                )

            events[start] = (
                events.get(start, 0) + 1
            )

            events[end + 1] = (
                events.get(end + 1, 0) - 1
            )

    if not events:

        return {
            "uncovered_bp": region_length,
            "single_contig_bp": 0,
            "multiple_contig_bp": 0,
            "max_contig_depth": 0,
            "mean_contig_depth": 0.0
        }

    positions = sorted(
        set(events) | {1, region_length + 1}
    )

    current_depth = 0

    uncovered_bp = 0
    single_contig_bp = 0
    multiple_contig_bp = 0

    max_contig_depth = 0
    depth_sum = 0

    for index, position in enumerate(positions[:-1]):

        current_depth += events.get(position, 0)

        next_position = positions[index + 1]

        segment_length = next_position - position

        if segment_length <= 0:
            continue

        max_contig_depth = max(
            max_contig_depth,
            current_depth
        )

        depth_sum += (
            current_depth * segment_length
        )

        if current_depth == 0:

            uncovered_bp += segment_length

        elif current_depth == 1:

            single_contig_bp += segment_length

        else:

            multiple_contig_bp += segment_length

    total = (
        uncovered_bp
        + single_contig_bp
        + multiple_contig_bp
    )

    if total != region_length:

        raise AssertionError(
            "Depth statistics do not sum to the prophage length: "
            f"{total} != {region_length}"
        )

    return {
        "uncovered_bp": uncovered_bp,
        "single_contig_bp": single_contig_bp,
        "multiple_contig_bp": multiple_contig_bp,
        "max_contig_depth": max_contig_depth,
        "mean_contig_depth": depth_sum / region_length
    }


# ============================================================
# 8. ANALYSE INDIVIDUAL PROPHAGE
# ============================================================

def analyse_region(region, blast):

    provirus_id = str(region["provirus_id"])
    contig_id = str(region["contig_id"])

    region_start = int(region["start"])
    region_end = int(region["end"])

    region_length = int(region["region_length"])

    # Select BLAST alignments against the correct long-read contig.

    contig_hits = blast.loc[
        blast["sseqid"].astype(str) == contig_id
    ].copy()

    if not contig_hits.empty:

        subject_starts = contig_hits[
            ["sstart", "send"]
        ].min(axis=1)

        subject_ends = contig_hits[
            ["sstart", "send"]
        ].max(axis=1)

        overlaps = (
            (subject_ends >= region_start)
            &
            (subject_starts <= region_end)
        )

        region_hits = contig_hits.loc[
            overlaps
        ].copy()

    else:

        region_hits = contig_hits

    per_query_intervals = {}

    detail_records = []

    for _, hit in region_hits.iterrows():

        subject_start = int(
            min(hit["sstart"], hit["send"])
        )

        subject_end = int(
            max(hit["sstart"], hit["send"])
        )

        clipped = clip_interval(
            subject_start,
            subject_end,
            region_start,
            region_end
        )

        if clipped is None:
            continue

        clipped_start, clipped_end = clipped

        relative_start = (
            clipped_start - region_start + 1
        )

        relative_end = (
            clipped_end - region_start + 1
        )

        query_id = str(hit["qseqid"])

        per_query_intervals.setdefault(
            query_id,
            []
        ).append(
            (clipped_start, clipped_end)
        )

        detail_records.append({

            "provirus_id": provirus_id,

            "long_read_contig": contig_id,

            "provirus_start": region_start,

            "provirus_end": region_end,

            "provirus_length": region_length,

            "short_read_contig": query_id,

            "pident": float(hit["pident"]),

            "alignment_length": int(hit["length"]),

            "query_length": int(hit["qlen"]),

            "qstart": int(hit["qstart"]),

            "qend": int(hit["qend"]),

            "sstart": int(hit["sstart"]),

            "send": int(hit["send"]),

            "clipped_start_full_contig": clipped_start,

            "clipped_end_full_contig": clipped_end,

            "provirus_relative_start": relative_start,

            "provirus_relative_end": relative_end,

            "clipped_overlap_bp": (
                clipped_end - clipped_start + 1
            ),

            "evalue": float(hit["evalue"]),

            "bitscore": float(hit["bitscore"]),

            "qcovhsp": float(hit["qcovhsp"])

        })

    # Merge overlapping HSPs within each short-read contig.

    merged_per_query = {

        query_id: merge_intervals(intervals)

        for query_id, intervals
        in per_query_intervals.items()

    }

    # Coverage by each individual short-read contig.

    individual_coverage = {

        query_id: interval_length(intervals)

        for query_id, intervals
        in merged_per_query.items()

    }

    number_of_contigs = len(merged_per_query)

    best_single_bp = (

        max(individual_coverage.values())

        if individual_coverage

        else 0

    )

    best_single_pct = (
        100.0 * best_single_bp / region_length
    )

    # Combined coverage: union of all distinct contig intervals.

    all_intervals = []

    for intervals in merged_per_query.values():

        all_intervals.extend(intervals)

    combined_intervals = merge_intervals(
        all_intervals
    )

    combined_bp = interval_length(
        combined_intervals
    )

    combined_pct = (
        100.0 * combined_bp / region_length
    )

    # IMPORTANT COORDINATE CORRECTION:
    # Convert full-contig coordinates into prophage-relative coordinates.

    relative_per_query = {

        query_id: [

            (
                start - region_start + 1,
                end - region_start + 1
            )

            for start, end in intervals

        ]

        for query_id, intervals
        in merged_per_query.items()

    }

    depth = calculate_depth_statistics(
        relative_per_query,
        region_length
    )

    uncovered_pct = (
        100.0 * depth["uncovered_bp"] / region_length
    )

    single_depth_pct = (
        100.0 * depth["single_contig_bp"] / region_length
    )

    multiple_depth_pct = (
        100.0 * depth["multiple_contig_bp"] / region_length
    )

    # Classification.

    if number_of_contigs == 0:

        classification = (
            "No matching short-read contigs"
        )

    elif best_single_pct >= SINGLE_CONTIG_THRESHOLD:

        classification = (
            "Single-contig covered"
        )

    elif (
        number_of_contigs >= 2
        and combined_pct >= COMBINED_COVERAGE_THRESHOLD
    ):

        classification = (
            "Potential multi-contig fragmentation"
        )

    else:

        classification = (
            "Partial combined coverage"
        )

    summary = {

        "provirus_id": provirus_id,

        "long_read_contig": contig_id,

        "provirus_start": region_start,

        "provirus_end": region_end,

        "provirus_length_bp": region_length,

        "n_matching_short_read_contigs": number_of_contigs,

        "best_single_contig_bp": best_single_bp,

        "best_single_contig_coverage_pct": best_single_pct,

        "combined_coverage_bp": combined_bp,

        "combined_coverage_pct": combined_pct,

        "uncovered_bp": depth["uncovered_bp"],

        "uncovered_pct": uncovered_pct,

        "bases_covered_by_one_contig_bp": (
            depth["single_contig_bp"]
        ),

        "bases_covered_by_one_contig_pct": (
            single_depth_pct
        ),

        "bases_covered_by_multiple_contigs_bp": (
            depth["multiple_contig_bp"]
        ),

        "bases_covered_by_multiple_contigs_pct": (
            multiple_depth_pct
        ),

        "maximum_distinct_contig_depth": (
            depth["max_contig_depth"]
        ),

        "mean_distinct_contig_depth": (
            depth["mean_contig_depth"]
        ),

        "classification": classification

    }

    plot_data = {

        "provirus_id": provirus_id,

        "long_read_contig": contig_id,

        "region_start": region_start,

        "region_end": region_end,

        "region_length": region_length,

        "merged_per_query": merged_per_query

    }

    return summary, detail_records, plot_data


# ============================================================
# 9. FIGURE 9.5A: FRAGMENTATION OVERVIEW
# ============================================================

def plot_fragmentation_overview(summary):

    logging.info(
        "Creating Figure 9.5A."
    )

    colour_map = {

        "Single-contig covered": "#2A9D8F",

        "Potential multi-contig fragmentation": "#E9C46A",

        "Partial combined coverage": "#E76F51",

        "No matching short-read contigs": "#7A7A7A"

    }

    fig, ax = plt.subplots(
        figsize=(10, 7)
    )

    for category, colour in colour_map.items():

        subset = summary[
            summary["classification"] == category
        ]

        if subset.empty:
            continue

        ax.scatter(

            subset["best_single_contig_coverage_pct"],

            subset["combined_coverage_pct"],

            color=colour,

            s=45,

            alpha=0.8,

            edgecolor="black",

            linewidth=0.35,

            label=f"{category} (n={len(subset)})"

        )

    ax.axvline(
        SINGLE_CONTIG_THRESHOLD,
        linestyle="--",
        color="black",
        linewidth=1
    )

    ax.axhline(
        COMBINED_COVERAGE_THRESHOLD,
        linestyle=":",
        color="black",
        linewidth=1
    )

    ax.set_xlim(-2, 102)
    ax.set_ylim(-2, 102)

    ax.set_xlabel(
        "Best single short-read contig coverage of prophage (%)"
    )

    ax.set_ylabel(
        "Combined coverage by all matching short-read contigs (%)"
    )

    ax.set_title(
        "Short-read recovery and fragmentation of long-read prophage regions"
    )

    ax.grid(alpha=0.2)

    ax.legend(
        fontsize=8,
        loc="lower right"
    )

    fig.tight_layout()

    fig.savefig(
        FIGURE_A_PNG,
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        FIGURE_A_PDF,
        bbox_inches="tight"
    )

    plt.close(fig)


# ============================================================
# 10. SELECT REPRESENTATIVE PROPHAGE
# ============================================================

def select_representative(summary):

    candidates = summary[

        (
            summary["n_matching_short_read_contigs"] >= 2
        )

        & (
            summary["best_single_contig_coverage_pct"]
            < SINGLE_CONTIG_THRESHOLD
        )

        & (
            summary["combined_coverage_pct"]
            >= COMBINED_COVERAGE_THRESHOLD
        )

    ].copy()

    reason = (
        "Best potential multi-contig fragmentation example."
    )

    if not candidates.empty:

        candidates = candidates.sort_values(

            by=[
                "combined_coverage_pct",
                "best_single_contig_coverage_pct",
                "n_matching_short_read_contigs",
                "provirus_length_bp"
            ],

            ascending=[
                False,
                True,
                False,
                False
            ]

        )

        return candidates.iloc[0], reason

    # Fallback if no region meets the strict fragmentation criteria.

    candidates = summary[
        summary["n_matching_short_read_contigs"] > 0
    ].copy()

    if candidates.empty:

        return (
            None,
            "No prophage region has matching short-read contigs."
        )

    candidates = candidates.sort_values(

        by=[
            "combined_coverage_pct",
            "best_single_contig_coverage_pct",
            "n_matching_short_read_contigs"
        ],

        ascending=[
            False,
            False,
            False
        ]

    )

    reason = (
        "No region met the strict multi-contig fragmentation criteria. "
        "Selected the region with the strongest available combined coverage."
    )

    return candidates.iloc[0], reason


# ============================================================
# 11. FIGURE 9.5B: REPRESENTATIVE ALIGNMENT
# ============================================================

def plot_representative_alignment(
    plot_data,
    selected_summary
):

    logging.info(
        "Creating Figure 9.5B."
    )

    region_start = plot_data["region_start"]
    region_length = plot_data["region_length"]

    intervals_by_query = plot_data["merged_per_query"]

    if not intervals_by_query:

        logging.warning(
            "No alignments available for representative plot."
        )

        return

    ordered_queries = sorted(

        intervals_by_query,

        key=lambda query_id: min(

            start - region_start + 1

            for start, end
            in intervals_by_query[query_id]

        )

    )

    fig_height = max(
        4.5,
        1.0 + 0.34 * len(ordered_queries)
    )

    fig, ax = plt.subplots(
        figsize=(13, fig_height)
    )

    # Long-read prophage reference.

    ax.barh(

        0,

        region_length,

        left=0,

        height=0.55,

        color="#D9D9D9",

        edgecolor="black"

    )

    ax.text(

        region_length / 2,

        0,

        f"Long-read prophage region ({region_length:,} bp)",

        ha="center",

        va="center",

        fontsize=8

    )

    # Short-read contig alignment tracks.

    for row_index, query_id in enumerate(
        ordered_queries,
        start=1
    ):

        intervals = intervals_by_query[query_id]

        for start, end in intervals:

            relative_start = start - region_start

            relative_end = end - region_start + 1

            width = relative_end - relative_start

            ax.barh(

                row_index,

                width,

                left=relative_start,

                height=0.58,

                color="#457B9D",

                edgecolor="black",

                linewidth=0.35

            )

        ax.text(

            -region_length * 0.012,

            row_index,

            query_id,

            ha="right",

            va="center",

            fontsize=7

        )

    ax.set_xlim(0, region_length)

    ax.set_ylim(
        -0.7,
        len(ordered_queries) + 0.8
    )

    ax.set_yticks([])

    ax.set_xlabel(
        "Position within prophage region (bp)"
    )

    ax.set_title(

        "Representative short-read contig alignments across a long-read prophage\n"

        f"{plot_data['provirus_id']} | "

        f"Best single contig: "
        f"{selected_summary['best_single_contig_coverage_pct']:.1f}% | "

        f"Combined coverage: "
        f"{selected_summary['combined_coverage_pct']:.1f}%"

    )

    ax.grid(
        axis="x",
        alpha=0.2
    )

    legend_elements = [

        Patch(
            facecolor="#D9D9D9",
            edgecolor="black",
            label="Long-read prophage region"
        ),

        Patch(
            facecolor="#457B9D",
            edgecolor="black",
            label="Matching short-read contig alignment"
        )

    ]

    ax.legend(
        handles=legend_elements,
        loc="lower right",
        fontsize=8
    )

    fig.tight_layout()

    fig.savefig(
        FIGURE_B_PNG,
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        FIGURE_B_PDF,
        bbox_inches="tight"
    )

    plt.close(fig)


# ============================================================
# 12. ANALYSIS NOTES
# ============================================================

def write_analysis_notes(
    summary,
    selected,
    selection_reason,
    blast_record_count
):

    category_counts = (
        summary["classification"]
        .value_counts()
        .to_dict()
    )

    total_regions = len(summary)

    single_count = category_counts.get(
        "Single-contig covered",
        0
    )

    fragmented_count = category_counts.get(
        "Potential multi-contig fragmentation",
        0
    )

    partial_count = category_counts.get(
        "Partial combined coverage",
        0
    )

    no_hit_count = category_counts.get(
        "No matching short-read contigs",
        0
    )

    single_pct = (
        100 * single_count / total_regions
        if total_regions else 0
    )

    fragmented_pct = (
        100 * fragmented_count / total_regions
        if total_regions else 0
    )

    lines = [

        "STAGE 9.5: PROPHAGE FRAGMENTATION ANALYSIS",

        "=" * 58,

        "",

        f"Project directory: {PROJECT_DIR}",

        f"Prophage regions analysed: {total_regions}",

        f"BLAST records analysed: {blast_record_count}",

        "",

        "BLAST VALIDATION",

        "-" * 30,

        f"Minimum identity: {MIN_IDENTITY:.1f}%",

        f"Minimum query coverage: {MIN_QUERY_COVERAGE:.1f}%",

        "The existing BLAST file was validated against these thresholds.",

        "No additional BLAST filtering was performed.",

        "",

        "COVERAGE DEFINITIONS",

        "-" * 30,

        "Best single-contig coverage:",

        "Proportion of the complete prophage region covered by the",

        "best individual short-read assembly contig.",

        "",

        "Combined coverage:",

        "Union of the alignments from all matching distinct short-read contigs.",

        "",

        "Distinct-contig depth:",

        "Number of distinct short-read contigs covering each prophage base.",

        "This is assembly-contig coverage, NOT raw sequencing read depth.",

        "",

        "CLASSIFICATION RULES",

        "-" * 30,

        f"Single-contig covered: best single contig >= {SINGLE_CONTIG_THRESHOLD}%.",

        f"Potential multi-contig fragmentation: best single contig < "
        f"{SINGLE_CONTIG_THRESHOLD}%, at least two contigs, and combined "
        f"coverage >= {COMBINED_COVERAGE_THRESHOLD}%.",

        "Partial combined coverage: matching contigs exist but the above",

        "criteria are not met.",

        "No matching short-read contigs: no BLAST alignment overlaps region.",

        "",

        "RESULTS",

        "-" * 30,

        f"Single-contig covered: {single_count} ({single_pct:.1f}%)",

        f"Potential multi-contig fragmentation: "
        f"{fragmented_count} ({fragmented_pct:.1f}%)",

        f"Partial combined coverage: {partial_count}",

        f"No matching short-read contigs: {no_hit_count}",

        "",

        "REPRESENTATIVE EXAMPLE",

        "-" * 30

    ]

    if selected is None:

        lines.append(
            "No representative prophage could be selected."
        )

    else:

        lines.extend([

            f"Selected prophage: {selected['provirus_id']}",

            f"Long-read contig: {selected['long_read_contig']}",

            f"Prophage length: "
            f"{int(selected['provirus_length_bp']):,} bp",

            f"Matching short-read contigs: "
            f"{int(selected['n_matching_short_read_contigs'])}",

            f"Best single-contig coverage: "
            f"{selected['best_single_contig_coverage_pct']:.2f}%",

            f"Combined coverage: "
            f"{selected['combined_coverage_pct']:.2f}%",

            f"Classification: {selected['classification']}",

            f"Selection reason: {selection_reason}"

        ])

    lines.extend([

        "",

        "INTERPRETATION AND LIMITATIONS",

        "-" * 30,

        "The 95% single-contig criterion evaluates whether one individual",

        "short-read contig covers at least 95% of the complete prophage.",

        "Combined coverage is an additional fragmentation metric and",

        "must not be confused with the single-contig criterion.",

        "",

        "BLAST-matching contigs are described as short-read assembly",

        "contigs matching the prophage region. They are not automatically",

        "phage-predicted contigs; that requires separate viral annotation.",

        "",

        "This analysis measures assembly-contig coverage, not raw-read",

        "sequencing depth. Raw-read depth requires mapping the original",

        "short reads and calculating per-base coverage separately.",

        "",

        "The 99% identity and 90% query-coverage thresholds are BLAST",

        "validation thresholds, separate from the 95% prophage coverage rule.",

        "",

        "Stage 9.4 outputs are not modified by this script."

    ])

    NOTES_FILE.write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8"
    )


# ============================================================
# 13. MAIN WORKFLOW
# ============================================================

def main():

    setup_logging()

    try:

        logging.info("=" * 70)

        logging.info(
            "Starting Stage 9.5 fragmentation analysis."
        )

        logging.info(
            "Project directory: %s",
            PROJECT_DIR
        )

        create_output_directories()

        blast = load_blast()

        coordinates = load_coordinates()

        logging.info(
            "Analysing %s prophage regions.",
            len(coordinates)
        )

        summary_records = []

        all_detail_records = []

        plot_data_by_id = {}

        for index, (_, region) in enumerate(
            coordinates.iterrows(),
            start=1
        ):

            summary, details, plot_data = analyse_region(
                region,
                blast
            )

            summary_records.append(summary)

            all_detail_records.extend(details)

            plot_data_by_id[
                summary["provirus_id"]
            ] = plot_data

            if (
                index % 20 == 0
                or index == len(coordinates)
            ):

                logging.info(
                    "Processed %s/%s prophage regions.",
                    index,
                    len(coordinates)
                )

        # Create summary table.

        summary_df = pd.DataFrame(
            summary_records
        )

        summary_df.to_csv(
            SUMMARY_FILE,
            index=False
        )

        # Create alignment details table.

        detail_columns = [

            "provirus_id",

            "long_read_contig",

            "provirus_start",

            "provirus_end",

            "provirus_length",

            "short_read_contig",

            "pident",

            "alignment_length",

            "query_length",

            "qstart",

            "qend",

            "sstart",

            "send",

            "clipped_start_full_contig",

            "clipped_end_full_contig",

            "provirus_relative_start",

            "provirus_relative_end",

            "clipped_overlap_bp",

            "evalue",

            "bitscore",

            "qcovhsp"

        ]

        details_df = pd.DataFrame(
            all_detail_records,
            columns=detail_columns
        )

        details_df.to_csv(
            ALL_DETAILS_FILE,
            index=False
        )

        logging.info(
            "Saved fragmentation summary: %s",
            SUMMARY_FILE
        )

        logging.info(
            "Saved alignment details: %s",
            ALL_DETAILS_FILE
        )

        # Figure 9.5A.

        plot_fragmentation_overview(
            summary_df
        )

        # Representative region selection.

        selected, selection_reason = select_representative(
            summary_df
        )

        if selected is None:

            REP_SELECTION_FILE.write_text(
                "No representative prophage region could be selected.\n",
                encoding="utf-8"
            )

            pd.DataFrame(
                columns=detail_columns
            ).to_csv(
                REP_DETAILS_FILE,
                index=False
            )

            logging.warning(
                "No representative prophage region with matching contigs."
            )

        else:

            selected_id = str(
                selected["provirus_id"]
            )

            selected_plot_data = plot_data_by_id[
                selected_id
            ]

            REP_SELECTION_FILE.write_text(

                f"Selected prophage: {selected_id}\n"

                f"Reason: {selection_reason}\n"

                f"Classification: {selected['classification']}\n"

                f"Best single-contig coverage: "
                f"{selected['best_single_contig_coverage_pct']:.2f}%\n"

                f"Combined coverage: "
                f"{selected['combined_coverage_pct']:.2f}%\n",

                encoding="utf-8"

            )

            representative_details = details_df[
                details_df["provirus_id"] == selected_id
            ].copy()

            representative_details.to_csv(
                REP_DETAILS_FILE,
                index=False
            )

            plot_representative_alignment(
                selected_plot_data,
                selected
            )

            logging.info(
                "Representative prophage selected: %s",
                selected_id
            )

        # Analysis notes.

        write_analysis_notes(
            summary_df,
            selected,
            selection_reason,
            len(blast)
        )

        logging.info(
            "Stage 9.5 completed successfully."
        )

        logging.info(
            "Output directory: %s",
            OUTPUT_DIR
        )

        logging.info(
            "Summary table: %s",
            SUMMARY_FILE
        )

        logging.info(
            "Figure 9.5A: %s",
            FIGURE_A_PNG
        )

        if selected is not None:

            logging.info(
                "Figure 9.5B: %s",
                FIGURE_B_PNG
            )

        logging.info(
            "Analysis notes: %s",
            NOTES_FILE
        )

    except Exception as error:

        logging.exception(
            "STAGE 9.5 FAILED: %s",
            error
        )

        raise


if __name__ == "__main__":

    main()

