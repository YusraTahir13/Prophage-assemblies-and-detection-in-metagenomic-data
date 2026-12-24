
#!/usr/bin/env bash

# ============================================================
# STEP 39: Single 2GB ONT MetaFlye metagenomic assembly
# ============================================================

set -Eeuo pipefail

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
SAMPLE="ERR14838507"

cd "$PROJECT"

# ------------------------------------------------------------
# Input FASTQ
# ------------------------------------------------------------

INPUT="results/long_read_subsampling_2GB/${SAMPLE}/reads_ERR14838507_subsampled.fastq.gz"

# Verification summary from STEP 38
VERIFICATION_SUMMARY="results/long_read_subsampling_2GB/${SAMPLE}/verification_summary.txt"

# ------------------------------------------------------------
# Assembly output
# ------------------------------------------------------------

OUTDIR="assemblies/subsampled_2GB_metaflye"

# ------------------------------------------------------------
# MetaFlye parameters
# ------------------------------------------------------------

THREADS=2
GENOME_SIZE="200m"
READ_MODE="--nano-hq"

# ------------------------------------------------------------
# Log file
# ------------------------------------------------------------

RUN_ID=$(date +"%Y%m%d_%H%M%S")
LOGDIR="logs"
LOG_FILE="${LOGDIR}/39_metaflye_2GB_${RUN_ID}.log"

mkdir -p "$LOGDIR"

exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "STEP 39: SINGLE 2GB ONT METAFLYE ASSEMBLY"
echo "============================================================"
echo "Started: $(date)"
echo "Sample: ${SAMPLE}"
echo "Input FASTQ: ${INPUT}"
echo "Output directory: ${OUTDIR}"
echo "Threads: ${THREADS}"
echo "Genome size: ${GENOME_SIZE}"
echo "Read mode: ${READ_MODE}"
echo "Log file: ${LOG_FILE}"
echo

# ------------------------------------------------------------
# 1. Check input and verification
# ------------------------------------------------------------

echo "[1/6] Checking input files and verification..."

[[ -s "$INPUT" ]] || {
    echo "ERROR: Input FASTQ missing or empty: $INPUT"
    exit 1
}

[[ -s "$VERIFICATION_SUMMARY" ]] || {
    echo "ERROR: STEP 38 verification summary not found."
    exit 1
}

grep -q "STEP 38 STATUS: SUCCESSFUL" "$VERIFICATION_SUMMARY" || {
    echo "ERROR: STEP 38 verification was not successful."
    exit 1
}

echo "Verified 2GB FASTQ: PASS"
echo "STEP 38 verification summary: PASS"
echo

# ------------------------------------------------------------
# 2. Check required software
# ------------------------------------------------------------

echo "[2/6] Checking Flye..."

FLYE="$(command -v flye || true)"

[[ -n "$FLYE" && -x "$FLYE" ]] || {
    echo "ERROR: Flye executable not found in PATH."
    exit 1
}

echo "Flye executable: ${FLYE}"
echo "Flye version:"
flye --version
echo

# ------------------------------------------------------------
# 3. Check FASTQ integrity and output directory
# ------------------------------------------------------------

echo "[3/6] Checking FASTQ integrity and output directory..."

gzip -t "$INPUT"

echo "Input FASTQ gzip integrity: PASS"

if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output directory already exists:"
    echo "$OUTDIR"
    echo "Please check the existing assembly before running again."
    exit 1
fi

mkdir -p "$(dirname "$OUTDIR")"

echo "Output directory check: PASS"
echo

# ------------------------------------------------------------
# 4. Run MetaFlye assembly
# ------------------------------------------------------------

echo "[4/6] Running MetaFlye assembly..."
echo "This step may take several hours."
echo

flye \
    "$READ_MODE" \
    "$INPUT" \
    --out-dir "$OUTDIR" \
    --meta \
    --threads "$THREADS" \
    --genome-size "$GENOME_SIZE"

echo
echo "MetaFlye assembly command completed."
echo

# ------------------------------------------------------------
# 5. Validate assembly output files
# ------------------------------------------------------------

echo "[5/6] Validating assembly output files..."

ASSEMBLY="${OUTDIR}/assembly.fasta"
ASSEMBLY_INFO="${OUTDIR}/assembly_info.txt"
ASSEMBLY_GRAPH="${OUTDIR}/assembly_graph.gfa"

for FILE in "$ASSEMBLY" "$ASSEMBLY_INFO" "$ASSEMBLY_GRAPH"; do
    [[ -s "$FILE" ]] || {
        echo "ERROR: Expected assembly output missing or empty:"
        echo "$FILE"
        exit 1
    }
done

echo "assembly.fasta: PASS"
echo "assembly_info.txt: PASS"
echo "assembly_graph.gfa: PASS"
echo

# ------------------------------------------------------------
# 6. Final summary
# ------------------------------------------------------------

echo "[6/6] Saving final assembly summary..."

cat > "${OUTDIR}/assembly_summary.txt" <<EOF
STEP 39: SINGLE 2GB ONT METAFLYE ASSEMBLY
============================================================

Sample: ${SAMPLE}

INPUT
FASTQ: ${INPUT}
Verification summary: ${VERIFICATION_SUMMARY}

ASSEMBLY PARAMETERS
Flye mode: ${READ_MODE}
Metagenomic mode: --meta
Threads: ${THREADS}
Genome size: ${GENOME_SIZE}

OUTPUT FILES
Assembly FASTA: ${ASSEMBLY}
Assembly information: ${ASSEMBLY_INFO}
Assembly graph: ${ASSEMBLY_GRAPH}

STATUS
Input FASTQ integrity: PASS
STEP 38 verification: PASS
Assembly FASTA: PASS
Assembly information: PASS
Assembly graph: PASS

STEP 39 STATUS: SUCCESSFUL
Execution date: $(date)
Log file: ${LOG_FILE}
EOF

echo "Assembly summary: ${OUTDIR}/assembly_summary.txt"

echo
echo "============================================================"
echo "STEP 39 COMPLETED SUCCESSFULLY"
echo "Finished: $(date)"
echo "============================================================"

