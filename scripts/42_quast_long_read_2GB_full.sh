
#!/usr/bin/env bash

set -Eeuo pipefail

# ============================================================
# STEP 42: FULL QUAST ANALYSIS OF 2GB LONG-READ ASSEMBLY
# ============================================================

# Project directory
PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

SAMPLE="ERR14838507"

# Input MetaFlye assembly
INPUT="${PROJECT}/assemblies/subsampled_2GB_metaflye/assembly.fasta"

# Full QUAST output directory
OUTDIR="${PROJECT}/assemblies/subsampled_2GB_metaflye/QUAST_Long_Read_2GB_Full"

# Log directory
LOGDIR="${PROJECT}/logs"

# Number of threads
THREADS=2

# Timestamped log
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
LOG="${LOGDIR}/42_quast_long_read_2GB_full_${TIMESTAMP}.log"

# Create log directory
mkdir -p "$LOGDIR"

# Save complete terminal output to log
exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "STEP 42: FULL QUAST ANALYSIS OF 2GB LONG-READ ASSEMBLY"
echo "============================================================"
echo "Started: $(date)"
echo "Sample: ${SAMPLE}"
echo "Input FASTA: ${INPUT}"
echo "Output directory: ${OUTDIR}"
echo "Threads: ${THREADS}"
echo "Log file: ${LOG}"
echo

# ------------------------------------------------------------
# 1. Input validation
# ------------------------------------------------------------

echo "[1/6] Checking input assembly..."

[[ -s "$INPUT" ]] || {
    echo "ERROR: Input FASTA missing or empty."
    exit 1
}

echo "Input FASTA: PASS"
echo

# ------------------------------------------------------------
# 2. Check QUAST installation
# ------------------------------------------------------------

echo "[2/6] Checking QUAST installation..."

command -v quast.py >/dev/null 2>&1 || {
    echo "ERROR: quast.py not found."
    exit 1
}

python --version
quast.py --version

echo

# ------------------------------------------------------------
# 3. Prevent accidental overwrite
# ------------------------------------------------------------

echo "[3/6] Checking output directory..."

[[ ! -e "$OUTDIR" ]] || {
    echo "ERROR: Output directory already exists."
    echo "Existing results will not be overwritten."
    exit 1
}

echo "Output directory check: PASS"
echo

# ------------------------------------------------------------
# 4. Record input checksum
# ------------------------------------------------------------

echo "[4/6] Recording input SHA256 checksum..."

sha256sum "$INPUT"

echo

# ------------------------------------------------------------
# 5. Run full QUAST analysis
# ------------------------------------------------------------

echo "[5/6] Running full QUAST analysis..."

quast.py \
    -o "$OUTDIR" \
    "$INPUT" \
    --threads "$THREADS" \
    --plots-format pdf

echo
echo "QUAST analysis completed."
echo

# ------------------------------------------------------------
# 6. Verify generated reports
# ------------------------------------------------------------

echo "[6/6] Checking generated reports..."

for FILE in report.html report.txt report.tsv quast.log; do
    if [[ -s "${OUTDIR}/${FILE}" ]]; then
        echo "${FILE}: PASS"
    else
        echo "WARNING: ${FILE} missing or empty."
    fi
done

echo
echo "Generated output files:"
find "$OUTDIR" -maxdepth 2 -type f -printf '%P\n'

echo
echo "============================================================"
echo "STEP 42 COMPLETED"
echo "============================================================"
echo "Finished: $(date)"
echo "Input FASTA: ${INPUT}"
echo "Output directory: ${OUTDIR}"
echo "Log file: ${LOG}"
echo "============================================================"

