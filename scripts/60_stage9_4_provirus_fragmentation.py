#!/usr/bin/env python3

# Stage 9.4: Provirus Fragmentation Analysis
# Project: D02_T2_pilot

import csv
from pathlib import Path
from collections import defaultdict

PROJECT = Path("/mnt/d/Metagenomics/D02_T2_pilot")

PROVIRUS_FILE = (
    PROJECT / "results/Stage9_Fragmentation/"
    "provirus_regions/long_read_provirus_coordinates.csv"
)

BLAST_FILE = (
    PROJECT / "results/Stage9_Fragmentation/"
    "alignments/short_to_long_blast.tsv"
)

OUTPUT_DIR = (
    PROJECT / "results/Stage9_Fragmentation/fragmentation_analysis"
)

DETAILS_FILE = OUTPUT_DIR / "provirus_fragmentation_details.csv"
SUMMARY_FILE = OUTPUT_DIR / "fragmentation_summary.csv"

COVERAGE_THRESHOLD = 95.0


def merge_intervals(intervals):
    """Merge overlapping or adjacent 1-based inclusive intervals."""

    if not intervals:
        return []

    intervals = sorted(intervals)
    merged = [list(intervals[0])]

    for start, end in intervals[1:]:
        if start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])

    return merged


def interval_length(intervals):
    """Calculate total length of merged inclusive intervals."""

    return sum(end - start + 1 for start, end in intervals)


def main():

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    for file_path in [PROVIRUS_FILE, BLAST_FILE]:
        if not file_path.is_file():
            raise FileNotFoundError(f"File not found: {file_path}")

    # Load Provirus regions
    proviruses = []

    with PROVIRUS_FILE.open(newline="") as handle:
        reader = csv.DictReader(handle)

        for row in reader:
            proviruses.append({
                "provirus_id": row["provirus_id"],
                "contig_id": row["contig_id"],
                "start": int(row["start"]),
                "end": int(row["end"]),
                "region_length": int(row["region_length"])
            })

    # Group BLAST alignments by long-read subject contig
    blast_by_subject = defaultdict(list)

    with BLAST_FILE.open() as handle:
        for line_number, line in enumerate(handle, start=1):

            columns = line.rstrip("\n").split("\t")

            if len(columns) < 12:
                raise ValueError(
                    f"Invalid BLAST row at line {line_number}"
                )

            query_id = columns[0]
            subject_id = columns[1]

            subject_start = int(columns[7])
            subject_end = int(columns[8])

            blast_by_subject[subject_id].append({
                "query_id": query_id,
                "start": min(subject_start, subject_end),
                "end": max(subject_start, subject_end)
            })

    results = []

    # Analyse every Provirus region separately
    for provirus in proviruses:

        provirus_start = provirus["start"]
        provirus_end = provirus["end"]
        region_length = provirus["region_length"]
        contig_id = provirus["contig_id"]

        # Store overlapping intervals separately for each query contig
        query_intervals = defaultdict(list)
        total_alignments = 0

        for alignment in blast_by_subject.get(contig_id, []):

            overlap_start = max(
                provirus_start, alignment["start"]
            )

            overlap_end = min(
                provirus_end, alignment["end"]
            )

            if overlap_start <= overlap_end:

                query_intervals[alignment["query_id"]].append(
                    (overlap_start, overlap_end)
                )

                total_alignments += 1

        # Merge overlapping intervals for each short-read contig
        merged_by_query = {}

        for query_id, intervals in query_intervals.items():
            merged_by_query[query_id] = merge_intervals(intervals)

        # Calculate coverage contributed by each query contig
        query_coverage = {}

        for query_id, intervals in merged_by_query.items():
            covered_bp = interval_length(intervals)

            query_coverage[query_id] = covered_bp

        # Merge all intervals to calculate combined coverage
        all_intervals = []

        for intervals in merged_by_query.values():
            all_intervals.extend(intervals)

        merged_total = merge_intervals(all_intervals)
        total_covered_bp = interval_length(merged_total)

        max_single_bp = max(
            query_coverage.values(), default=0
        )

        total_coverage_pct = (
            total_covered_bp / region_length * 100
        )

        max_single_coverage_pct = (
            max_single_bp / region_length * 100
        )

        number_of_queries = len(query_coverage)

        # Classify the Provirus region
        if number_of_queries == 0:
            classification = "No BLAST overlap"

        elif max_single_coverage_pct >= COVERAGE_THRESHOLD:
            classification = "Single-contig coverage >=95%"

        elif (
            total_coverage_pct >= COVERAGE_THRESHOLD
            and number_of_queries >= 2
        ):
            classification = "Potentially fragmented"

        else:
            classification = "Partial coverage <95%"

        results.append({
            "provirus_id": provirus["provirus_id"],
            "contig_id": contig_id,
            "provirus_start": provirus_start,
            "provirus_end": provirus_end,
            "provirus_length_bp": region_length,
            "number_of_blast_alignments": total_alignments,
            "number_of_short_read_contigs": number_of_queries,
            "combined_covered_bp": total_covered_bp,
            "combined_coverage_pct": round(total_coverage_pct, 2),
            "max_single_contig_covered_bp": max_single_bp,
            "max_single_contig_coverage_pct": round(
                max_single_coverage_pct, 2
            ),
            "classification": classification
        })

    # Save detailed results
    detail_fields = list(results[0].keys()) if results else []

    with DETAILS_FILE.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=detail_fields
        )
        writer.writeheader()
        writer.writerows(results)

    # Create classification summary
    classifications = defaultdict(int)

    for result in results:
        classifications[result["classification"]] += 1

    summary = []

    categories = [
        "Single-contig coverage >=95%",
        "Potentially fragmented",
        "Partial coverage <95%",
        "No BLAST overlap"
    ]

    for category in categories:
        summary.append({
            "classification": category,
            "number_of_provirus_regions": classifications[category]
        })

    with SUMMARY_FILE.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "classification",
                "number_of_provirus_regions"
            ]
        )
        writer.writeheader()
        writer.writerows(summary)

    print("\nSTAGE 9.4 FRAGMENTATION ANALYSIS COMPLETED")
    print("-----------------------------------------")
    print(f"Total Provirus regions analysed: {len(results)}")
    print(f"Coverage threshold: {COVERAGE_THRESHOLD}%")

    for item in summary:
        print(
            f"{item['classification']}: "
            f"{item['number_of_provirus_regions']}"
        )

    print("-----------------------------------------")
    print(f"Detailed results: {DETAILS_FILE}")
    print(f"Summary results: {SUMMARY_FILE}")


if __name__ == "__main__":
    main()
