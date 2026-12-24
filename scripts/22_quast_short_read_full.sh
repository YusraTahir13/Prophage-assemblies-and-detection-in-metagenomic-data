#!/usr/bin/env bash
set -Eeuo pipefail

# Project directory
PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

# Input MEGAHIT assembly
INPUT="${PROJECT}/assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa"

# QUAST output directory
OUTDIR="${PROJECT}/assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/QUAST_Short_Read_Full"

# Log directory
LOGDIR="${PROJECT}/logs"

# Create required directories
mkdir -p "$LOGDIR"
mkdir -p "$(dirname "$OUTDIR")"

# Timestamped log file
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOG="${LOGDIR}/22_quast_short_read_full_${TIMESTAMP}.log"

# Save terminal output to log
exec > >(tee -a "$LOG") 2>&1

echo "================================================"
echo "STEP 22: Full QUAST Short-Read Assembly Analysis"
echo "Started: $(date)"
echo "================================================"

# Verify input FASTA
if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Input FASTA not found or empty:"
    echo "$INPUT"
    exit 1
fi

# Verify QUAST availability
if ! command -v quast.py >/dev/null 2>&1; then
    echo "ERROR: quast.py not found."
    echo "Please activate the QUAST environment."
    exit 1
fi

echo ""
echo "Python version:"
python --version

echo ""
echo "QUAST version:"
quast.py --version

echo ""
echo "Input FASTA:"
echo "$INPUT"

echo ""
echo "Output directory:"
echo "$OUTDIR"

# Run full QUAST analysis
quast.py \
    -o "$OUTDIR" \
    "$INPUT" \
    --threads 2 \
    --plots-format pdf

echo ""
echo "Checking generated reports..."

for FILE in report.html report.txt report.tsv report.pdf icarus.html quast.log; do
    if [[ -s "${OUTDIR}/${FILE}" ]]; then
        echo "${FILE}: PASS"
    else
        echo "${FILE}: MISSING"
    fi
done

echo ""
echo "Generated output files:"
find "$OUTDIR" -maxdepth 2 -type f | sort

echo ""
echo "================================================"
echo "STEP 22 COMPLETED"
echo "================================================"
echo "Finished: $(date)"
echo "Input FASTA: $INPUT"
echo "Output directory: $OUTDIR"
echo "Log file: $LOG"
echo "================================================"
