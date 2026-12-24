#!/usr/bin/env python3

"""
STAGE 10 - STEP 2: PROPHAGE-OVERLAP GENE FILTERING

Purpose:
Exclude Bakta CDS features overlapping geNomad prophage regions.
Retain non-overlapping CDS proteins for downstream MMseqs2 taxonomy.

Coordinate convention:
GFF3 and prophage CSV coordinates are 1-based inclusive.

Inputs:
1. Stage 9 prophage coordinate CSV
2. Bakta annotation GFF3
3. Bakta amino acid protein FASTA

Outputs:
- filtered_host_context_proteins.faa
- retained_CDS_metadata.tsv
- excluded_prophage_overlap_CDS.tsv
- contig_filtering_summary.tsv
- filtering_statistics.txt

Script:
scripts/62_stage10_1_prophage_overlap_gene_filtering.py

Log:
logs/62_stage10_1_prophage_overlap_gene_filtering.log
"""

import csv
import logging
import sys
from pathlib import Path
from collections import defaultdict, Counter
from bisect import bisect_right
from urllib.parse import unquote
from datetime import datetime


# ==================================================
# 1. PROJECT PATHS
# ==================================================

ROOT = Path(__file__).resolve().parent.parent

PROPHAGE_CSV = (
    ROOT / "results/Stage9_Fragmentation/provirus_regions/"
    "long_read_provirus_coordinates.csv"
)

BAKTA_DIR = (
    ROOT / "results/Stage_10_Infer_host_taxonomy/"
    "long_reads/bakta_long_reads"
)

GFF3_FILE = BAKTA_DIR / (
    "[Bakta on dataset 19_ Annotation_and_sequences].gff3"
)

PROTEIN_FASTA = BAKTA_DIR / (
    "[Bakta on dataset 19_ Amino_acid_sequences].fasta"
)


# ==================================================
# 2. OUTPUT DIRECTORIES
# ==================================================

OUTDIR = BAKTA_DIR / "Step_2_Infer_Taxonomy_Filtering"

OUTDIR.mkdir(parents=True, exist_ok=True)

LOG_DIR = ROOT / "logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)

LOG_FILE = (
    LOG_DIR /
    "62_stage10_1_prophage_overlap_gene_filtering.log"
)

FILTERED_FASTA = OUTDIR / "filtered_host_context_proteins.faa"
RETAINED_TSV = OUTDIR / "retained_CDS_metadata.tsv"
EXCLUDED_TSV = OUTDIR / "excluded_prophage_overlap_CDS.tsv"
CONTIG_TSV = OUTDIR / "contig_filtering_summary.tsv"
STATS_TXT = OUTDIR / "filtering_statistics.txt"


# ==================================================
# 3. LOGGING
# ==================================================

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    handlers=[
        logging.FileHandler(LOG_FILE, mode="a"),
        logging.StreamHandler(sys.stdout)
    ]
)

logger = logging.getLogger(__name__)


# ==================================================
# 4. HELPER FUNCTIONS
# ==================================================

def parse_attributes(attribute_string):
    """Parse GFF3 attributes."""

    attributes = {}

    for item in attribute_string.strip().split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attributes[key] = unquote(value)

    return attributes


def read_fasta(path):
    """Read FASTA records without loading the complete file at once."""

    header = None
    sequence_parts = []

    with open(path) as handle:

        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if header is not None:
                    yield header, "".join(sequence_parts)

                header = line[1:]
                sequence_parts = []

            else:

                if header is None:
                    raise ValueError(
                        "FASTA sequence encountered before first header."
                    )

                sequence_parts.append(line)

        if header is not None:
            yield header, "".join(sequence_parts)


def validate_inputs():

    input_files = [
        PROPHAGE_CSV,
        GFF3_FILE,
        PROTEIN_FASTA
    ]

    for path in input_files:

        if not path.is_file():
            raise FileNotFoundError(
                f"Required input file not found: {path}"
            )

        logger.info("Input found: %s", path)

    logger.info("All input files validated.")


# ==================================================
# 5. READ PROPHAGE COORDINATES
# ==================================================

def load_prophage_coordinates():

    prophages = defaultdict(list)

    with open(PROPHAGE_CSV, newline="") as handle:

        reader = csv.DictReader(handle)

        required_columns = {
            "provirus_id",
            "contig_id",
            "start",
            "end",
            "region_length",
            "length_check"
        }

        if not required_columns.issubset(reader.fieldnames or []):
            raise ValueError(
                "Required columns missing from prophage coordinate CSV."
            )

        for row in reader:

            contig = row["contig_id"]
            start = int(row["start"])
            end = int(row["end"])

            if start < 1 or end < start:
                raise ValueError(
                    f"Invalid prophage coordinates: {row}"
                )

            if end - start + 1 != int(row["region_length"]):
                raise ValueError(
                    f"Prophage length mismatch: {row}"
                )

            if row["length_check"] != "MATCH":
                raise ValueError(
                    f"Prophage length validation failed: {row}"
                )

            prophages[contig].append({
                "start": start,
                "end": end,
                "provirus_id": row["provirus_id"]
            })

    total_regions = sum(len(x) for x in prophages.values())

    unique_ids = [
        region["provirus_id"]
        for regions in prophages.values()
        for region in regions
    ]

    if len(unique_ids) != len(set(unique_ids)):
        raise ValueError("Duplicate prophage IDs detected.")

    logger.info("Total prophage regions: %d", total_regions)
    logger.info(
        "Unique prophage-containing contigs: %d",
        len(prophages)
    )

    # Prepare intervals for efficient overlap searching.
    interval_index = {}

    for contig, intervals in prophages.items():

        intervals.sort(key=lambda x: x["start"])

        starts = [x["start"] for x in intervals]

        prefix_max_end = []
        current_max = 0

        for interval in intervals:

            current_max = max(
                current_max,
                interval["end"]
            )

            prefix_max_end.append(current_max)

        interval_index[contig] = (
            intervals,
            starts,
            prefix_max_end
        )

    return prophages, interval_index, total_regions


# ==================================================
# 6. PARSE BAKTA GFF3 CDS FEATURES
# ==================================================

def load_bakta_cds():

    cds_records = []
    gff_contigs = set()

    with open(GFF3_FILE) as handle:

        for line in handle:

            if line.startswith("##FASTA"):
                break

            if line.startswith("#") or not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                raise ValueError(
                    f"Malformed GFF3 record: {line[:150]}"
                )

            (
                contig,
                source,
                feature,
                start,
                end,
                score,
                strand,
                phase,
                attributes_string
            ) = fields

            gff_contigs.add(contig)

            if feature != "CDS":
                continue

            attributes = parse_attributes(attributes_string)

            gene_id = attributes.get("ID")

            if not gene_id:
                raise ValueError(
                    "CDS feature without GFF3 ID."
                )

            start = int(start)
            end = int(end)

            if start < 1 or end < start:
                raise ValueError(
                    f"Invalid CDS coordinates: {gene_id}"
                )

            cds_records.append({
                "gene_id": gene_id,
                "contig_id": contig,
                "start": start,
                "end": end,
                "strand": strand,
                "source": source,
                "product": attributes.get("product", ""),
                "attributes": attributes_string
            })

    ids = [x["gene_id"] for x in cds_records]

    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate CDS IDs detected in GFF3.")

    logger.info(
        "Total CDS features extracted from GFF3: %d",
        len(cds_records)
    )

    logger.info(
        "Unique GFF3 contigs: %d",
        len(gff_contigs)
    )

    return cds_records, gff_contigs


# ==================================================
# 7. IDENTIFY PROPHAGE-OVERLAPPING CDS
# ==================================================

def filter_overlapping_cds(
    cds_records,
    interval_index
):

    retained = []
    excluded = []

    for gene in cds_records:

        contig = gene["contig_id"]
        overlaps = []

        if contig in interval_index:

            intervals, starts, prefix_max_end = (
                interval_index[contig]
            )

            i = bisect_right(
                starts,
                gene["end"]
            ) - 1

            while (
                i >= 0
                and prefix_max_end[i] >= gene["start"]
            ):

                region = intervals[i]

                # 1-based inclusive overlap condition.
                if (
                    gene["start"] <= region["end"]
                    and gene["end"] >= region["start"]
                ):

                    overlaps.append(
                        region["provirus_id"]
                    )

                i -= 1

        if overlaps:

            gene["overlapping_provirus_ids"] = sorted(
                set(overlaps)
            )

            excluded.append(gene)

        else:

            retained.append(gene)

    logger.info(
        "CDS overlapping prophage regions: %d",
        len(excluded)
    )

    logger.info(
        "Retained non-overlapping CDS: %d",
        len(retained)
    )

    if len(retained) + len(excluded) != len(cds_records):
        raise ValueError("CDS filtering count reconciliation failed.")

    return retained, excluded


# ==================================================
# 8. VALIDATE PROTEIN FASTA IDS
# ==================================================

def load_and_validate_proteins(cds_records):

    proteins = {}

    for header, sequence in read_fasta(PROTEIN_FASTA):

        protein_id = header.split()[0]

        if protein_id in proteins:
            raise ValueError(
                f"Duplicate protein FASTA ID: {protein_id}"
            )

        proteins[protein_id] = (
            header,
            sequence
        )

    gff_ids = {
        gene["gene_id"]
        for gene in cds_records
    }

    fasta_ids = set(proteins)

    missing = gff_ids - fasta_ids
    extra = fasta_ids - gff_ids

    logger.info(
        "Unique GFF3 CDS IDs: %d",
        len(gff_ids)
    )

    logger.info(
        "Unique protein FASTA IDs: %d",
        len(fasta_ids)
    )

    logger.info(
        "Missing protein IDs: %d",
        len(missing)
    )

    logger.info(
        "Extra protein IDs: %d",
        len(extra)
    )

    if missing or extra:

        raise ValueError(
            "GFF3 and protein FASTA IDs do not match exactly. "
            f"Missing: {len(missing)}, Extra: {len(extra)}"
        )

    logger.info("GFF3 and protein FASTA ID validation PASSED.")

    return proteins


# ==================================================
# 9. WRITE FILTERED PROTEIN FASTA
# ==================================================

def write_filtered_fasta(retained, proteins):

    written_ids = set()

    with open(FILTERED_FASTA, "w") as out:

        for gene in retained:

            gene_id = gene["gene_id"]

            if gene_id in written_ids:
                raise ValueError(
                    f"Duplicate retained gene ID: {gene_id}"
                )

            written_ids.add(gene_id)

            header, sequence = proteins[gene_id]

            out.write(f">{header}\n")

            for i in range(0, len(sequence), 80):

                out.write(
                    sequence[i:i + 80] + "\n"
                )

    expected_ids = {
        gene["gene_id"]
        for gene in retained
    }

    if written_ids != expected_ids:
        raise ValueError(
            "Filtered FASTA and retained CDS IDs do not match."
        )

    logger.info(
        "Filtered protein FASTA records written: %d",
        len(written_ids)
    )

    return len(written_ids)


# ==================================================
# 10. WRITE RETAINED AND EXCLUDED METADATA
# ==================================================

def write_metadata(retained, excluded):

    fields = [
        "gene_id",
        "contig_id",
        "start",
        "end",
        "strand",
        "source",
        "product",
        "attributes"
    ]

    with open(RETAINED_TSV, "w", newline="") as out:

        writer = csv.DictWriter(
            out,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()

        for gene in retained:

            writer.writerow({
                key: gene[key]
                for key in fields
            })

    excluded_fields = fields + [
        "overlapping_provirus_ids"
    ]

    with open(EXCLUDED_TSV, "w", newline="") as out:

        writer = csv.DictWriter(
            out,
            fieldnames=excluded_fields,
            delimiter="\t"
        )

        writer.writeheader()

        for gene in excluded:

            row = {
                key: gene[key]
                for key in fields
            }

            row["overlapping_provirus_ids"] = ";".join(
                gene["overlapping_provirus_ids"]
            )

            writer.writerow(row)

    logger.info("Retained and excluded metadata tables saved.")


# ==================================================
# 11. CONTIG-LEVEL FILTERING SUMMARY
# ==================================================

def write_contig_summary(
    cds_records,
    retained,
    excluded,
    prophages,
    gff_contigs
):

    total_counts = Counter(
        gene["contig_id"]
        for gene in cds_records
    )

    retained_counts = Counter(
        gene["contig_id"]
        for gene in retained
    )

    excluded_counts = Counter(
        gene["contig_id"]
        for gene in excluded
    )

    all_contigs = sorted(
        gff_contigs | set(prophages)
    )

    fields = [
        "contig_id",
        "prophage_regions",
        "total_CDS",
        "excluded_CDS",
        "retained_CDS"
    ]

    with open(CONTIG_TSV, "w", newline="") as out:

        writer = csv.DictWriter(
            out,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()

        for contig in all_contigs:

            writer.writerow({
                "contig_id": contig,
                "prophage_regions": len(
                    prophages.get(contig, [])
                ),
                "total_CDS": total_counts[contig],
                "excluded_CDS": excluded_counts[contig],
                "retained_CDS": retained_counts[contig]
            })

    logger.info("Contig-level filtering summary saved.")


# ==================================================
# 12. WRITE FILTERING STATISTICS
# ==================================================

def write_statistics(
    total_regions,
    prophages,
    cds_records,
    retained,
    excluded,
    proteins,
    fasta_count
):

    lines = [
        "STAGE 10 - STEP 2: PROPHAGE-OVERLAP GENE FILTERING",
        "=" * 65,
        "",
        f"Run date/time: {datetime.now().isoformat()}",
        "",
        "INPUT FILES",
        str(PROPHAGE_CSV.resolve()),
        str(GFF3_FILE.resolve()),
        str(PROTEIN_FASTA.resolve()),
        "",
        "INPUT COUNTS",
        f"Total prophage regions: {total_regions}",
        f"Prophage-containing contigs: {len(prophages)}",
        f"Total Bakta CDS features: {len(cds_records)}",
        f"Unique protein FASTA IDs: {len(proteins)}",
        "",
        "FILTERING RESULTS",
        f"Excluded overlapping CDS: {len(excluded)}",
        f"Retained non-overlapping CDS: {len(retained)}",
        f"Filtered FASTA records: {fasta_count}",
        "",
        "VALIDATION",
        "Prophage coordinate and length validation: PASSED",
        "GFF3 CDS ID uniqueness: PASSED",
        "GFF3/protein FASTA ID matching: PASSED",
        "Retained CDS/filtered FASTA matching: PASSED",
        "CDS count reconciliation: PASSED",
        "",
        "METHOD",
        "Feature type filtered: CDS only",
        "Coordinate convention: 1-based inclusive",
        "Overlap rule: gene_start <= prophage_end AND "
        "gene_end >= prophage_start",
        "Genes overlapping one or more prophage regions "
        "are excluded once.",
        "",
        "OUTPUT FILES",
        str(FILTERED_FASTA.resolve()),
        str(RETAINED_TSV.resolve()),
        str(EXCLUDED_TSV.resolve()),
        str(CONTIG_TSV.resolve()),
        str(STATS_TXT.resolve()),
        "",
        "Filtering completed successfully."
    ]

    with open(STATS_TXT, "w") as out:

        out.write("\n".join(lines) + "\n")

    logger.info("Filtering statistics saved.")


# ==================================================
# 13. MAIN WORKFLOW
# ==================================================

def main():

    logger.info("=" * 65)
    logger.info("STAGE 10 - STEP 2: STARTING FILTERING")
    logger.info("Project directory: %s", ROOT)
    logger.info("Output directory: %s", OUTDIR)
    logger.info("=" * 65)

    validate_inputs()

    prophages, interval_index, total_regions = (
        load_prophage_coordinates()
    )

    cds_records, gff_contigs = load_bakta_cds()

    # Confirm that every prophage contig exists in Bakta GFF3.
    missing_contigs = set(prophages) - gff_contigs

    if missing_contigs:

        raise ValueError(
            "Prophage contigs missing from Bakta GFF3: "
            f"{len(missing_contigs)}"
        )

    logger.info(
        "All prophage-containing contigs found in Bakta GFF3."
    )

    retained, excluded = filter_overlapping_cds(
        cds_records,
        interval_index
    )

    proteins = load_and_validate_proteins(
        cds_records
    )

    fasta_count = write_filtered_fasta(
        retained,
        proteins
    )

    write_metadata(retained, excluded)

    write_contig_summary(
        cds_records,
        retained,
        excluded,
        prophages,
        gff_contigs
    )

    write_statistics(
        total_regions,
        prophages,
        cds_records,
        retained,
        excluded,
        proteins,
        fasta_count
    )

    logger.info("=" * 65)
    logger.info("FILTERING COMPLETED SUCCESSFULLY")
    logger.info("Retained proteins: %d", fasta_count)
    logger.info("Results: %s", OUTDIR)
    logger.info("Log: %s", LOG_FILE)
    logger.info("=" * 65)


if __name__ == "__main__":

    try:
        main()

    except Exception:

        logger.exception("FILTERING FAILED")
        raise
