#!/bin/bash

set -Eeuo pipefail

# Project paths
PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
INPUT="/mnt/d/Metagenomics/ERR14838507.fastq.gz"

OUTDIR="$PROJECT/qc/long_reads_raw"
LOG="$PROJECT/logs/13_longread_raw_nanoplot.log"

# Available CPU threads on this laptop
THREADS=2

# Create required directories
mkdir -p "$OUTDIR" "$PROJECT/logs"

# Save terminal output in log file
exec > >(tee -a "$LOG") 2>&1

echo "=========================================="
echo "LONG-READ RAW QUALITY CONTROL"
echo "=========================================="
echo "Start time: $(date)"
echo "Input FASTQ: $INPUT"
echo "Output directory: $OUTDIR"
echo "Threads: $THREADS"
echo

# Check input file
if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Input FASTQ file not found or empty."
    exit 1
fi

# Check NanoPlot availability
if ! command -v NanoPlot >/dev/null 2>&1; then
    echo "ERROR: NanoPlot is not installed in this environment."
    exit 1
fi

# Record NanoPlot version
echo "NanoPlot version:"
NanoPlot --version
echo

# Run NanoPlot on the complete raw FASTQ
echo "Starting initial long-read QC..."

NanoPlot \
    -t "$THREADS" \
    -o "$OUTDIR" \
    --tsv_stats \
    --fastq "$INPUT" \
    --plots dot

echo
echo "NanoPlot completed successfully."

echo "Generated output files:"
find "$OUTDIR" -maxdepth 1 -type f -printf '%f\n'

echo
echo "End time: $(date)"
echo "=========================================="
echo "RAW LONG-READ QC FINISHED"
echo "=========================================="

