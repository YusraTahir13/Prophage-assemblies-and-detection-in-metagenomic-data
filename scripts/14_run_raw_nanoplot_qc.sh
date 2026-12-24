#!/usr/bin/env bash

set -Eeuo pipefail

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
INPUT="/mnt/d/Metagenomics/ERR14838507.fastq.gz"

cd "$PROJECT"

RUN_ID=$(date +"%Y%m%d_%H%M%S")

OUTDIR="$PROJECT/qc/14_long_reads_raw_$RUN_ID"
LOGFILE="$PROJECT/logs/14_nanoplot_raw_$RUN_ID.log"

mkdir -p "$OUTDIR"

exec > >(tee -a "$LOGFILE") 2>&1

echo "=========================================="
echo "STEP 14: RAW LONG-READ QC USING NANOPLOT"
echo "=========================================="

echo "Start time: $(date)"
echo "Input FASTQ: $INPUT"
echo "Output directory: $OUTDIR"
echo "Log file: $LOGFILE"

if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Input FASTQ missing or empty."
    exit 1
fi

if ! command -v NanoPlot >/dev/null 2>&1; then
    echo "ERROR: NanoPlot not found."
    exit 1
fi

echo
echo "NanoPlot version:"
NanoPlot --version

echo
echo "Python version:"
python --version

echo
echo "Relevant package versions:"
conda list | grep -E '^(nanoplot|nanoplotter|plotly|pandas|narwhals|kaleido)[[:space:]]' || true

echo
echo "Input FASTQ SHA256:"
sha256sum "$INPUT"

echo
echo "Running raw NanoPlot QC..."
echo

NanoPlot \
    -t 2 \
    -o "$OUTDIR" \
    --tsv_stats \
    --fastq "$INPUT" \
    --plots dot

echo
echo "SUCCESS: NanoPlot completed successfully."
echo "End time: $(date)"
echo "Output directory: $OUTDIR"
echo "Log file: $LOGFILE"

echo "=========================================="

