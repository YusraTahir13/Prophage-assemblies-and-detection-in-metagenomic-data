
#!/usr/bin/env python3

"""
STEP 36: Reproducible random ONT read subsampling.

A fixed NumPy random seed is used to make selection reproducible.
FASTQ extraction will be performed separately using seqtk.

Target ONT yield: 2 GB (2,000,000,000 bases).
"""

import sys
import logging
from pathlib import Path
from datetime import datetime

import numpy as np


# ============================================================
# PROJECT CONFIGURATION
# ============================================================

PROJECT = Path("/mnt/d/Metagenomics/D02_T2_pilot")
SAMPLE = "ERR14838507"

METADATA_FILE = (
    PROJECT / "results/long_read_subsampling/ERR14838507/metadata"
    / "read_qual_ERR14838507.tsv"
)

SOURCE_FASTQ = (
    PROJECT / "results/host_removal_ONT_long_reads"
    / "reads_ERR14838507.fastq.gz"
)

OUTDIR = (
    PROJECT / "results/long_read_subsampling_2GB"
    / "ERR14838507"
)

OUTPUT_IDS = OUTDIR / "selected_read_ids.txt"
SUMMARY_FILE = OUTDIR / "subsampling_summary.txt"

LOGDIR = PROJECT / "logs"

# Target ONT yield: 2 GB
TARGET_BASES = 2_000_000_000

# Reproducibility
RANDOM_SEED = 42

# Previously validated metadata statistics
EXPECTED_READ_COUNT = 6_309_145
EXPECTED_TOTAL_BASES = 31_892_219_489


# ============================================================
# LOGGING
# ============================================================

RUN_ID = datetime.now().strftime("%Y%m%d_%H%M%S")

LOGDIR.mkdir(parents=True, exist_ok=True)
OUTDIR.mkdir(parents=True, exist_ok=True)

LOG_FILE = LOGDIR / f"36_ont_subsampling_{RUN_ID}.log"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    handlers=[
        logging.FileHandler(LOG_FILE),
        logging.StreamHandler(sys.stdout),
    ],
)

logger = logging.getLogger(__name__)


# ============================================================
# MAIN WORKFLOW
# ============================================================

def main():

    logger.info("=" * 65)
    logger.info("STEP 36: REPRODUCIBLE ONT RANDOM READ SUBSAMPLING")
    logger.info("=" * 65)

    logger.info("Sample: %s", SAMPLE)
    logger.info("Metadata input: %s", METADATA_FILE)
    logger.info("Source FASTQ: %s", SOURCE_FASTQ)
    logger.info("Target bases: %s", f"{TARGET_BASES:,}")
    logger.info("Random seed: %s", RANDOM_SEED)
    logger.info("Output IDs: %s", OUTPUT_IDS)
    logger.info("Summary: %s", SUMMARY_FILE)
    logger.info("Log: %s", LOG_FILE)

    # --------------------------------------------------------
    # Input validation
    # --------------------------------------------------------

    if not METADATA_FILE.is_file():
        raise FileNotFoundError(f"Metadata not found: {METADATA_FILE}")

    if not SOURCE_FASTQ.is_file():
        raise FileNotFoundError(f"Source FASTQ not found: {SOURCE_FASTQ}")

    if OUTPUT_IDS.exists():
        raise FileExistsError(
            f"Output already exists; refusing to overwrite: {OUTPUT_IDS}"
        )

    if SUMMARY_FILE.exists():
        raise FileExistsError(
            f"Summary already exists; refusing to overwrite: {SUMMARY_FILE}"
        )

    logger.info("Input validation: PASS")

    # --------------------------------------------------------
    # Load metadata
    # --------------------------------------------------------

    logger.info("Loading read IDs and read lengths...")

    read_ids, lengths = np.loadtxt(
        METADATA_FILE,
        dtype=str,
        delimiter="\t",
        skiprows=1,
        usecols=(0, 1),
        unpack=True,
    )

    lengths = lengths.astype(np.int64)

    total_reads = len(read_ids)
    total_bases = int(np.sum(lengths, dtype=np.int64))

    logger.info("Metadata loading: COMPLETE")
    logger.info("Input reads: %s", f"{total_reads:,}")
    logger.info("Input bases: %s", f"{total_bases:,}")

    if total_reads != EXPECTED_READ_COUNT:
        raise ValueError(
            f"Unexpected read count: {total_reads:,}; "
            f"expected {EXPECTED_READ_COUNT:,}"
        )

    if total_bases != EXPECTED_TOTAL_BASES:
        raise ValueError(
            f"Unexpected total bases: {total_bases:,}; "
            f"expected {EXPECTED_TOTAL_BASES:,}"
        )

    if np.any(lengths <= 0):
        raise ValueError("Zero or negative read length detected.")

    logger.info("Metadata validation: PASS")

    # --------------------------------------------------------
    # Reproducible random selection
    # --------------------------------------------------------

    logger.info("Starting random read selection...")
    logger.info("NumPy version: %s", np.__version__)
    logger.info("Random seed: %s", RANDOM_SEED)
    logger.info("Quality filtering: NONE")

    np.random.seed(RANDOM_SEED)

    indices = np.random.permutation(len(lengths))

    selected_indices = []
    running_total = 0

    for idx in indices:

        read_length = int(lengths[idx])

        if running_total + read_length <= TARGET_BASES:
            selected_indices.append(idx)
            running_total += read_length

        if running_total == TARGET_BASES:
            break

    selected_read_ids = read_ids[selected_indices]

    selected_count = len(selected_read_ids)
    shortfall = TARGET_BASES - running_total

    logger.info("Random selection: COMPLETE")
    logger.info("Selected reads: %s", f"{selected_count:,}")
    logger.info("Selected bases: %s", f"{running_total:,}")
    logger.info("Target bases: %s", f"{TARGET_BASES:,}")
    logger.info("Difference below target: %s", f"{shortfall:,}")

    # --------------------------------------------------------
    # Write selected read IDs
    # --------------------------------------------------------

    temporary_ids = OUTPUT_IDS.with_suffix(".txt.tmp")

    logger.info("Writing selected read IDs...")

    with open(temporary_ids, "w") as output_handle:
        for read_id in selected_read_ids:
            output_handle.write(f"{read_id}\n")

    temporary_ids.replace(OUTPUT_IDS)

    logger.info("Selected read IDs saved successfully.")

    # --------------------------------------------------------
    # Write summary
    # --------------------------------------------------------

    summary = [
        "STEP 36: REPRODUCIBLE ONT RANDOM READ SUBSAMPLING",
        "=" * 60,
        f"Sample: {SAMPLE}",
        f"Metadata input: {METADATA_FILE}",
        f"Source FASTQ: {SOURCE_FASTQ}",
        "",
        "INPUT METADATA",
        f"Total reads: {total_reads:,}",
        f"Total bases: {total_bases:,}",
        "",
        "SUBSAMPLING RESULTS",
        f"Target bases: {TARGET_BASES:,}",
        f"Selected reads: {selected_count:,}",
        f"Selected bases: {running_total:,}",
        f"Difference below target: {shortfall:,}",
        f"Selected yield (Gb): {running_total / 1_000_000_000:.6f}",
        "",
        "METHOD",
        "Selection algorithm: NumPy random permutation",
        f"Random seed: {RANDOM_SEED}",
        f"NumPy version: {np.__version__}",
        "Selection rule: Do not exceed target bases",
        "Quality filtering: None",
        "Quality column: Not used for selection",
        "Selected ID order: Random selection order",
        "",
        "OUTPUT",
        f"Selected read IDs: {OUTPUT_IDS}",
        f"Log file: {LOG_FILE}",
        "",
        "NOTE",
        "Selected bases may be slightly below the target.",
        "FASTQ extraction will be performed separately in STEP 27.",
    ]

    with open(SUMMARY_FILE, "w") as summary_handle:
        summary_handle.write("\n".join(summary) + "\n")

    logger.info("Summary saved: %s", SUMMARY_FILE)

    logger.info("=" * 65)
    logger.info("STEP 36 COMPLETED SUCCESSFULLY")
    logger.info("=" * 65)


if __name__ == "__main__":

    try:
        main()

    except Exception:
        logger.exception("STEP 36 FAILED")
        sys.exit(1)

