#!/usr/bin/env python3

import csv
import re
from pathlib import Path
from statistics import median

PROJECT = Path("/mnt/d/Metagenomics/D02_T2_pilot")

INPUT_FILE = PROJECT / "results/geNomad_tool/long_reads_geNomad/virus summary.tabular"

OUTPUT_DIR = PROJECT / "results/Stage9_Fragmentation/provirus_regions"

COORDINATES_FILE = OUTPUT_DIR / "long_read_provirus_coordinates.csv"
SUMMARY_FILE = OUTPUT_DIR / "long_read_provirus_summary.csv"


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    if not INPUT_FILE.is_file():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    records = []
    missing_coordinates = 0
    length_mismatches = 0

    with INPUT_FILE.open("r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        required = {
            "seq_name", "length", "topology", "coordinates",
            "virus_score", "n_genes", "taxonomy"
        }

        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Missing columns: {required - set(reader.fieldnames or [])}")

        for row in reader:
            if row["topology"].strip() != "Provirus":
                continue

            region_id = row["seq_name"].strip()
            match = re.fullmatch(r"(\d+)-(\d+)", row["coordinates"].strip())

            if not match:
                missing_coordinates += 1
                continue

            start, end = map(int, match.groups())

            if start < 1 or end < start:
                raise ValueError(f"Invalid coordinates: {region_id}")

            if "|provirus_" not in region_id:
                raise ValueError(f"Unexpected Provirus ID: {region_id}")

            contig_id = region_id.split("|provirus_", 1)[0]
            genomad_length = int(row["length"])
            region_length = end - start + 1

            length_matches = genomad_length == region_length

            if not length_matches:
                length_mismatches += 1

            records.append({
                "provirus_id": region_id,
                "contig_id": contig_id,
                "start": start,
                "end": end,
                "region_length": region_length,
                "genomad_length": genomad_length,
                "length_check": "MATCH" if length_matches else "MISMATCH",
                "virus_score": row["virus_score"],
                "n_genes": row["n_genes"],
                "taxonomy": row["taxonomy"]
            })

    fields = [
        "provirus_id", "contig_id", "start", "end",
        "region_length", "genomad_length", "length_check",
        "virus_score", "n_genes", "taxonomy"
    ]

    with COORDINATES_FILE.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)

    lengths = [r["region_length"] for r in records]

    summary = {
        "total_provirus_records": len(records),
        "valid_coordinate_records": len(records),
        "missing_or_invalid_coordinates": missing_coordinates,
        "length_mismatches": length_mismatches,
        "total_provirus_bp": sum(lengths),
        "mean_provirus_length_bp": round(sum(lengths) / len(lengths), 2) if lengths else 0,
        "median_provirus_length_bp": median(lengths) if lengths else 0,
        "minimum_provirus_length_bp": min(lengths) if lengths else 0,
        "maximum_provirus_length_bp": max(lengths) if lengths else 0
    }

    with SUMMARY_FILE.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary.keys()))
        writer.writeheader()
        writer.writerow(summary)

    print("\nStage 9.3 completed successfully.")
    print("-----------------------------------")
    print(f"Total Provirus records: {len(records)}")
    print(f"Valid coordinates: {len(records)}")
    print(f"Missing/invalid coordinates: {missing_coordinates}")
    print(f"Length mismatches: {length_mismatches}")
    print(f"Total Provirus length: {sum(lengths)} bp")
    print(f"Mean length: {summary['mean_provirus_length_bp']} bp")
    print(f"Median length: {summary['median_provirus_length_bp']} bp")
    print("-----------------------------------")
    print(f"Coordinates CSV: {COORDINATES_FILE}")
    print(f"Summary CSV: {SUMMARY_FILE}")


if __name__ == "__main__":
    main()
