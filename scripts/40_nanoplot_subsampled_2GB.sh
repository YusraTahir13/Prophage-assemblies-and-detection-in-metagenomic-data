
#!/usr/bin/env bash

# ============================================================
# STEP 40: NANOPLOT QC OF 2GB SUBSAMPLED ONT READS
# ============================================================

set -Eeuo pipefail

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
SAMPLE="ERR14838507"

INPUT="${PROJECT}/results/long_read_subsampling_2GB/${SAMPLE}/reads_ERR14838507_subsampled.fastq.gz"

THREADS=2

RUN_ID=$(date +"%Y%m%d_%H%M%S")

OUTDIR="${PROJECT}/qc/40_long_reads_subsampled_2GB_${RUN_ID}"

LOGDIR="${PROJECT}/logs"
LOG="${LOGDIR}/40_nanoplot_subsampled_2GB_${RUN_ID}.log"

mkdir -p "$LOGDIR"

exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "STEP 40: NANOPLOT QC OF 2GB SUBSAMPLED ONT READS"
echo "============================================================"
echo "Started: $(date)"
echo "Sample: ${SAMPLE}"
echo "Input FASTQ: ${INPUT}"
echo "Output directory: ${OUTDIR}"
echo "Threads: ${THREADS}"
echo "Log file: ${LOG}"
echo

# ------------------------------------------------------------
# 1. Input validation
# ------------------------------------------------------------

echo "[1/5] Checking input FASTQ..."

[[ -s "$INPUT" ]] || {
    echo "ERROR: Input FASTQ missing or empty."
    exit 1
}

echo "Input FASTQ: PASS"
echo

# ------------------------------------------------------------
# 2. Gzip integrity
# ------------------------------------------------------------

echo "[2/5] Checking gzip integrity..."

gzip -t "$INPUT"

echo "Gzip integrity: PASS"
echo

# ------------------------------------------------------------
# 3. NanoPlot installation
# ------------------------------------------------------------

echo "[3/5] Checking NanoPlot installation..."

command -v NanoPlot >/dev/null 2>&1 || {
    echo "ERROR: NanoPlot not found."
    exit 1
}

NanoPlot --version

echo

# ------------------------------------------------------------
# 4. Prevent overwrite and record checksum
# ------------------------------------------------------------

echo "[4/5] Checking output directory..."

[[ ! -e "$OUTDIR" ]] || {
    echo "ERROR: Output directory already exists."
    exit 1
}

echo "Output directory check: PASS"
echo

echo "Input FASTQ SHA256 checksum:"
sha256sum "$INPUT"

echo

# ------------------------------------------------------------
# 5. Run NanoPlot
# ------------------------------------------------------------

echo "[5/5] Running NanoPlot..."

mkdir -p "$OUTDIR"

NanoPlot \
    --fastq "$INPUT" \
    --outdir "$OUTDIR" \
    --tsv_stats \
    --plots dot \
    -t "$THREADS"

echo
echo "Generated output files:"
find "$OUTDIR" -maxdepth 1 -type f -printf '%f\n'

echo
echo "============================================================"
echo "STEP 40 COMPLETED SUCCESSFULLY"
echo "============================================================"
echo "Finished: $(date)"
echo "Input FASTQ: ${INPUT}"
echo "Output directory: ${OUTDIR}"
echo "Log file: ${LOG}"
echo "============================================================"

