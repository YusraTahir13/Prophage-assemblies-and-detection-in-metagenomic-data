#!/usr/bin/env python3

"""
STEP 25: GENERATE COMPATIBLE READ QUALITY TSV

Sample: D02_T2
Input: Host-removed ONT FASTQ

Output columns:
read_id, length, quality

Read ID, length and average quality are extracted
using the official NanoPlot/NanoGet FASTQ parsing
and ave_qual calculation method.

No read filtering or downsampling occurs here.
"""

import gzip
import logging
import math
import os
import sys
from pathlib import Path

from Bio import SeqIO


# ==========================================
# CONFIGURATION
# ==========================================

PROJECT = Path("/mnt/d/Metagenomics/D02_T2_pilot")

INPUT_FASTQ = (
    PROJECT
    / "results/host_removal_ONT_long_reads"
    / "reads_ERR14838507.fastq.gz"
)

OUTDIR = (
    PROJECT
    / "results/long_read_subsampling/ERR14838507/metadata"
)

OUTPUT_TSV = OUTDIR / "read_qual_ERR14838507.tsv"

SUMMARY_FILE = (
    OUTDIR / "read_qual_ERR14838507_summary.txt"
)

LOGDIR = PROJECT / "logs"


# ==========================================
# NANOPLOT / NANOMETRICS QUALITY METHOD
# ==========================================

ERROR_TABLE = [
    10 ** (q / -10)
    for q in range(129)
]


def average_quality(qualities):
    """
    Same average basecall quality calculation
    as the official NanoPlot/NanoGet helper.
    """

    if not qualities:
        raise ValueError("Read has no quality scores.")

    if any(q < 0 or q > 128 for q in qualities):
        raise ValueError("Quality score outside supported range.")

    mean_error_probability = (
        sum(ERROR_TABLE[q] for q in qualities)
        / len(qualities)
    )

    return -10 * math.log10(mean_error_probability)


# ==========================================
# MAIN PROCESS
# ==========================================

def main():

    if not INPUT_FASTQ.is_file():
        raise FileNotFoundError(INPUT_FASTQ)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    LOGDIR.mkdir(parents=True, exist_ok=True)

    if OUTPUT_TSV.exists() or SUMMARY_FILE.exists():
        raise FileExistsError(
            "Output already exists. Refusing to overwrite."
        )

    temp_file = OUTPUT_TSV.with_name(
        OUTPUT_TSV.name + ".tmp"
    )

    if temp_file.exists():
        raise FileExistsError(
            f"Temporary output already exists: {temp_file}"
        )

    read_count = 0
    total_bases = 0

    logging.info("STEP 25: READ QUALITY TABLE GENERATION")
    logging.info("Sample: D02_T2")
    logging.info("Input FASTQ: %s", INPUT_FASTQ)
    logging.info("Output TSV: %s", OUTPUT_TSV)
    logging.info("No filtering or selection applied.")

    try:

        with gzip.open(INPUT_FASTQ, "rt") as fastq, \
             open(temp_file, "w", encoding="utf-8") as output:

            output.write("read_id\tlength\tquality\n")

            for record in SeqIO.parse(fastq, "fastq"):

                read_id = record.id
                length = len(record)

                qualities = record.letter_annotations[
                    "phred_quality"
                ]

                if not read_id or length == 0:
                    raise ValueError(
                        f"Invalid FASTQ record: {read_id}"
                    )

                if len(qualities) != length:
                    raise ValueError(
                        f"Sequence/quality mismatch: {read_id}"
                    )

                quality = average_quality(qualities)

                output.write(
                    f"{read_id}\t{length}\t{quality}\n"
                )

                read_count += 1
                total_bases += length

                if read_count % 500000 == 0:
                    logging.info(
                        "Processed reads: %s | Bases: %s",
                        f"{read_count:,}",
                        f"{total_bases:,}"
                    )

        if read_count == 0:
            raise ValueError("No FASTQ reads were processed.")

        os.replace(temp_file, OUTPUT_TSV)

        summary = [
            "STEP 25: READ QUALITY TABLE SUMMARY",
            "Sample: D02_T2",
            f"Input FASTQ: {INPUT_FASTQ}",
            f"Total reads: {read_count}",
            f"Total bases: {total_bases}",
            f"Total yield (Gb): {total_bases / 1e9:.9f}",
            f"Output TSV: {OUTPUT_TSV}",
            "Columns: read_id, length, quality",
            "Quality method: NanoPlot/NanoGet ave_qual",
            "Read filtering: None",
            "Downsampling: Not performed"
        ]

        SUMMARY_FILE.write_text(
            "\n".join(summary) + "\n",
            encoding="utf-8"
        )

        logging.info("SUCCESS: TSV GENERATED")
        logging.info("Total reads: %s", f"{read_count:,}")
        logging.info("Total bases: %s", f"{total_bases:,}")
        logging.info("Output: %s", OUTPUT_TSV)
        logging.info("Summary: %s", SUMMARY_FILE)

    except Exception:

        if temp_file.exists():
            temp_file.unlink()

        logging.exception("STEP 25 FAILED")
        raise


if __name__ == "__main__":

    run_id = __import__("datetime").datetime.now().strftime(
        "%Y%m%d_%H%M%S"
    )

    log_file = (
        LOGDIR / f"25_read_quality_table_{run_id}.log"
    )

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(sys.stdout)
        ]
    )

    main()
