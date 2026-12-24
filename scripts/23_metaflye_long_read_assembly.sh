#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Step 23: Full-depth ONT Metagenomic Assembly using MetaFlye
# ============================================================

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

# Host-removed ONT reads
INPUT="${PROJECT}/results/host_removal_ONT_long_reads/reads_ERR14838507.fastq.gz"

# Assembly output: Linux filesystem
OUT_PARENT="${HOME}/D02_T2_pilot_assembly/Long_Read_Assembly_metaFlye"
OUTDIR="${OUT_PARENT}/ERR14838507_deep"

# Project logs
LOGDIR="${PROJECT}/logs"

THREADS=3
EXPECTED_VERSION="2.9.2-b1786"

mkdir -p "$LOGDIR" "$OUT_PARENT"

TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOG="${LOGDIR}/23_metaflye_full_depth_${TIMESTAMP}.log"

# Capture complete output in timestamped log
exec > >(tee -a "$LOG") 2>&1

trap 'status=$?; echo "ERROR: MetaFlye failed. Exit status: $status"; echo "Check log: $LOG"' ERR

echo "============================================================"
echo "STEP 23: FULL-DEPTH METAFlyE ASSEMBLY"
echo "Started: $(date)"
echo "============================================================"

# Check input
if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Input FASTQ missing or empty: $INPUT"
    exit 1
fi

# Check Flye installation
command -v flye >/dev/null 2>&1 || {
    echo "ERROR: Flye executable not found."
    exit 1
}

FLYE_VERSION=$(flye --version)

if [[ "$FLYE_VERSION" != "$EXPECTED_VERSION" ]]; then
    echo "ERROR: Expected Flye $EXPECTED_VERSION"
    echo "Detected: $FLYE_VERSION"
    exit 1
fi

# Check FASTQ integrity
echo "Checking FASTQ integrity..."
gzip -t "$INPUT"

# Record system information
MEM_TOTAL_GIB=$(awk '/MemTotal:/ {printf "%.1f", $2/1048576}' /proc/meminfo)
MEM_AVAILABLE_GIB=$(awk '/MemAvailable:/ {printf "%.1f", $2/1048576}' /proc/meminfo)

echo "Flye version: $FLYE_VERSION"
echo "Input: $INPUT"
echo "Output: $OUTDIR"
echo "Threads: $THREADS"
echo "Total RAM: ${MEM_TOTAL_GIB} GiB"
echo "Available RAM: ${MEM_AVAILABLE_GIB} GiB"
echo "Genome size: 200m"
echo "Assembly mode: --meta"
echo "Read mode: --nano-hq"

# Prevent overwriting existing output
if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output directory already exists: $OUTDIR"
    echo "Inspect existing results before rerunning."
    exit 1
fi

# Memory warning (64 GiB is a precautionary threshold,
# not a guaranteed minimum RAM requirement)
if awk "BEGIN {exit !($MEM_TOTAL_GIB < 64)}"; then
    echo "============================================================"
    echo "WARNING: Available system RAM is limited."
    echo "Full-depth MetaFlye may fail due to insufficient memory."
    echo "This is an experimental attempt."
    echo "============================================================"

    read -r -p "Type RUN to proceed despite memory risk: " CONFIRM

    if [[ "$CONFIRM" != "RUN" ]]; then
        echo "Assembly cancelled."
        exit 0
    fi
fi

echo "Starting MetaFlye assembly: $(date)"

# assembly command
flye \
    --nano-hq "$INPUT" \
    --out-dir "$OUTDIR" \
    --meta \
    --threads "$THREADS" \
    --genome-size 200m

# Verify assembly FASTA
if [[ ! -s "$OUTDIR/assembly.fasta" ]]; then
    echo "ERROR: assembly.fasta not found or empty."
    exit 1
fi

echo "============================================================"
echo "FULL-DEPTH METAFlyE ASSEMBLY COMPLETED"
echo "Finished: $(date)"
echo "Assembly: $OUTDIR/assembly.fasta"
echo "Output directory: $OUTDIR"
echo "Execution log: $LOG"
echo "============================================================"

