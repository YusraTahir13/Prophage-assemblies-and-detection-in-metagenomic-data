#!/usr/bin/env bash
set -Eeuo pipefail

# ==========================================
# STEP 20: POST-HOST-REMOVAL LONG-READ QC
# USING NANOPLOT
# ==========================================

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

# Post-host-removal FASTQ
INPUT="${PROJECT}/results/host_removal_ONT_long_reads/reads_ERR14838507.fastq.gz"

# Timestamp
RUN_ID=$(date +"%Y%m%d_%H%M%S")

# Output directory
OUTDIR="${PROJECT}/qc/20_long_reads_host_removed_${RUN_ID}"

# Log directory
LOGDIR="${PROJECT}/logs"

# Log file
LOG="${LOGDIR}/20_nanoplot_host_removed_${RUN_ID}.log"

# Threads (matching Step 16)
THREADS=2

# ==========================================
# CREATE DIRECTORIES
# ==========================================

mkdir -p "${PROJECT}/qc"
mkdir -p "${LOGDIR}"

# Save terminal output and errors in log
exec > >(tee -a "$LOG") 2>&1

echo "=========================================="
echo "STEP 20: POST-HOST-REMOVAL LONG-READ QC"
echo "=========================================="

echo "Start time: $(date)"
echo "Run ID: $RUN_ID"

# ==========================================
# CHECK INPUT FASTQ
# ==========================================

echo ""
echo "Checking input FASTQ..."

if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Post-host-removal FASTQ not found or empty:"
    echo "$INPUT"
    exit 1
fi

echo "PASS: Input FASTQ found."
echo "Input: $INPUT"

# ==========================================
# CHECK GZIP INTEGRITY
# ==========================================

echo ""
echo "Checking gzip integrity..."

gzip -t "$INPUT"

echo "PASS: Gzip integrity check."

# ==========================================
# CHECK NANOPLOT
# ==========================================

echo ""
echo "Checking NanoPlot installation..."

if ! command -v NanoPlot >/dev/null 2>&1; then
    echo "ERROR: NanoPlot is not installed."
    exit 1
fi

echo "NanoPlot version:"
NanoPlot --version

# ==========================================
# PREVENT OVERWRITE
# ==========================================

if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output directory already exists:"
    echo "$OUTDIR"
    exit 1
fi

# ==========================================
# INPUT CHECKSUM
# ==========================================

echo ""
echo "Input FASTQ SHA256 checksum:"

sha256sum "$INPUT"

# ==========================================
# RUN NANOPLOT
# ==========================================

echo ""
echo "Running post-host-removal NanoPlot QC..."

mkdir -p "$OUTDIR"

NanoPlot \
    --fastq "$INPUT" \
    --outdir "$OUTDIR" \
    --tsv_stats \
    --plots dot \
    -t "$THREADS"

# ==========================================
# COMPLETION
# ==========================================

echo ""
echo "=========================================="
echo "SUCCESS: POST-HOST-REMOVAL NANOPLOT COMPLETED"
echo "=========================================="

echo "End time: $(date)"
echo "Input FASTQ: $INPUT"
echo "Output directory: $OUTDIR"
echo "Log file: $LOG"

echo "=========================================="
