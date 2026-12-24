
#!/usr/bin/env bash
set -Eeuo pipefail

# ==========================================
# STEP 16: FILTERED LONG-READ QC USING NANOPLOT
# ==========================================

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

# Fastplong filtered FASTQ
INPUT="${PROJECT}/cleaned_reads/filtered_long_reads_fastplong/ERR14838507.qc.fq.gz"

# Timestamp
RUN_ID=$(date +"%Y%m%d_%H%M%S")

# Output directory
OUTDIR="${PROJECT}/qc/16_long_reads_filtered_${RUN_ID}"

# Log directory
LOGDIR="${PROJECT}/logs"

# Log file
LOG="${LOGDIR}/16_nanoplot_filtered_${RUN_ID}.log"

# Threads
THREADS=2

# ==========================================
# CREATE DIRECTORIES
# ==========================================

mkdir -p "${PROJECT}/qc"
mkdir -p "${LOGDIR}"

# Save all terminal output and errors in log
exec > >(tee -a "$LOG") 2>&1

echo "=========================================="
echo "STEP 16: FILTERED LONG-READ QC USING NANOPLOT"
echo "=========================================="

echo "Start time: $(date)"
echo "Run ID: $RUN_ID"

# ==========================================
# CHECK INPUT FASTQ
# ==========================================

echo ""
echo "Checking input FASTQ..."

if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Filtered FASTQ not found or empty:"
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
echo "Running filtered NanoPlot QC..."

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
echo "SUCCESS: FILTERED NANOPLOT COMPLETED"
echo "=========================================="

echo "End time: $(date)"
echo "Input FASTQ: $INPUT"
echo "Output directory: $OUTDIR"
echo "Log file: $LOG"

echo "=========================================="

