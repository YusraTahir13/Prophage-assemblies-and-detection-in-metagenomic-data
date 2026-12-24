
#!/usr/bin/env bash

# ============================================================
# STEP 37: Extract 2GB subsampled ONT reads using seqtk
# ============================================================

set -Eeuo pipefail

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
SAMPLE="ERR14838507"

INPUT_FASTQ="${PROJECT}/results/host_removal_ONT_long_reads/reads_ERR14838507.fastq.gz"

OUTDIR="${PROJECT}/results/long_read_subsampling_2GB/${SAMPLE}"
IDS_FILE="${OUTDIR}/selected_read_ids.txt"

OUTPUT_FASTQ="${OUTDIR}/reads_ERR14838507_subsampled.fastq.gz"
SUMMARY_FILE="${OUTDIR}/extraction_summary.txt"

SEQTK="$(command -v seqtk || true)"

LOGDIR="${PROJECT}/logs"

EXPECTED_READS=395514
EXPECTED_BASES=1999999560

RUN_ID=$(date +"%Y%m%d_%H%M%S")
LOG_FILE="${LOGDIR}/37_ont_extraction_${RUN_ID}.log"

TMP_FASTQ="${OUTDIR}/reads_ERR14838507_subsampled.tmp.fastq.gz"

mkdir -p "$LOGDIR" "$OUTDIR"

exec > >(tee -a "$LOG_FILE") 2>&1

cleanup() {
    rm -f "$TMP_FASTQ"
}

on_error() {
    status=$?
    echo "ERROR: STEP 37 failed."
    echo "Command: ${BASH_COMMAND}"
    echo "Exit status: ${status}"
    exit "$status"
}

trap cleanup EXIT
trap on_error ERR

echo "============================================================"
echo "STEP 37: ONT SUBSAMPLED FASTQ EXTRACTION"
echo "============================================================"
echo "Started: $(date)"
echo "Sample: ${SAMPLE}"
echo "Input FASTQ: ${INPUT_FASTQ}"
echo "Selected IDs: ${IDS_FILE}"
echo "Output FASTQ: ${OUTPUT_FASTQ}"
echo "Log file: ${LOG_FILE}"
echo

# ------------------------------------------------------------
# 1. Input validation
# ------------------------------------------------------------

echo "[1/6] Checking input files..."

[[ -s "$INPUT_FASTQ" ]] || {
    echo "ERROR: Input FASTQ missing or empty."
    exit 1
}

[[ -s "$IDS_FILE" ]] || {
    echo "ERROR: Selected read-ID file missing or empty."
    exit 1
}

[[ -n "$SEQTK" && -x "$SEQTK" ]] || {
    echo "ERROR: seqtk executable not found."
    exit 1
}

[[ ! -e "$OUTPUT_FASTQ" ]] || {
    echo "ERROR: Output FASTQ already exists. Refusing to overwrite."
    exit 1
}

[[ ! -e "$SUMMARY_FILE" ]] || {
    echo "ERROR: Summary already exists. Refusing to overwrite."
    exit 1
}

gzip -t "$INPUT_FASTQ"
echo "Input FASTQ gzip integrity: PASS"

echo "seqtk version:"
"$SEQTK" 2>&1 | head -n 2 || true

echo "Input validation: PASS"
echo

# ------------------------------------------------------------
# 2. Validate selected ID count
# ------------------------------------------------------------

echo "[2/6] Checking selected read IDs..."

SELECTED_ID_COUNT=$(wc -l < "$IDS_FILE")
SELECTED_ID_COUNT=$(echo "$SELECTED_ID_COUNT" | tr -d ' ')

echo "Selected IDs: ${SELECTED_ID_COUNT}"

[[ "$SELECTED_ID_COUNT" -eq "$EXPECTED_READS" ]] || {
    echo "ERROR: Selected ID count does not match STEP 36."
    exit 1
}

echo "Selected ID count validation: PASS"
echo

# ------------------------------------------------------------
# 3. Extract reads using seqtk subseq
# ------------------------------------------------------------

echo "[3/6] Extracting selected ONT reads..."

"$SEQTK" subseq "$INPUT_FASTQ" "$IDS_FILE" | gzip -c > "$TMP_FASTQ"

echo "FASTQ extraction completed."
echo

# ------------------------------------------------------------
# 4. Validate output gzip integrity
# ------------------------------------------------------------

echo "[4/6] Checking extracted FASTQ integrity..."

gzip -t "$TMP_FASTQ"

echo "Extracted FASTQ gzip integrity: PASS"
echo

# ------------------------------------------------------------
# 5. Validate read count and total bases
# ------------------------------------------------------------

echo "[5/6] Validating extracted FASTQ statistics..."

read OUTPUT_READS OUTPUT_BASES < <(
    "$SEQTK" size "$TMP_FASTQ" | awk '{print $(NF-1), $NF}'
)

echo "Extracted reads: ${OUTPUT_READS}"
echo "Extracted bases: ${OUTPUT_BASES}"

[[ "$OUTPUT_READS" -eq "$EXPECTED_READS" ]] || {
    echo "ERROR: Extracted read count does not match expected count."
    exit 1
}

[[ "$OUTPUT_BASES" -eq "$EXPECTED_BASES" ]] || {
    echo "ERROR: Extracted base count does not match STEP 36."
    exit 1
}

echo "Read count validation: PASS"
echo "Total bases validation: PASS"
echo

# ------------------------------------------------------------
# 6. Save final output and summary
# ------------------------------------------------------------

echo "[6/6] Saving final output..."

mv "$TMP_FASTQ" "$OUTPUT_FASTQ"

SEQTK_VERSION=$("$SEQTK" 2>&1 | sed -n '2p' || true)

cat > "$SUMMARY_FILE" <<EOF
STEP 37: ONT SUBSAMPLED FASTQ EXTRACTION
============================================================

Sample: ${SAMPLE}

INPUT
Source FASTQ: ${INPUT_FASTQ}
Selected read IDs: ${IDS_FILE}

EXTRACTION
Method: seqtk subseq
seqtk version: ${SEQTK_VERSION}
Selected IDs: ${SELECTED_ID_COUNT}

OUTPUT
Extracted FASTQ: ${OUTPUT_FASTQ}
Extracted reads: ${OUTPUT_READS}
Extracted bases: ${OUTPUT_BASES}
Extracted yield (Gb): $(awk -v b="$OUTPUT_BASES" 'BEGIN {printf "%.6f", b/1000000000}')

VALIDATION
Input gzip integrity: PASS
Output gzip integrity: PASS
Read count validation: PASS
Total bases validation: PASS

STEP 37 STATUS: SUCCESSFUL
Execution date: $(date)
Log file: ${LOG_FILE}
EOF

echo "Output FASTQ: ${OUTPUT_FASTQ}"
echo "Summary: ${SUMMARY_FILE}"

echo
echo "============================================================"
echo "STEP 37 COMPLETED SUCCESSFULLY"
echo "Finished: $(date)"
echo "============================================================"

