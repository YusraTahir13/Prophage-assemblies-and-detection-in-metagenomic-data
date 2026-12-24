
#!/usr/bin/env bash

# ============================================================
# STEP 38: Independent verification of 2GB subsampled ONT FASTQ
# ============================================================

set -Eeuo pipefail

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
SAMPLE="ERR14838507"

OUTDIR="${PROJECT}/results/long_read_subsampling_2GB/${SAMPLE}"

INPUT_FASTQ="${PROJECT}/results/host_removal_ONT_long_reads/reads_ERR14838507.fastq.gz"
IDS_FILE="${OUTDIR}/selected_read_ids.txt"
SUBSAMPLED_FASTQ="${OUTDIR}/reads_ERR14838507_subsampled.fastq.gz"

SEQTK="$(command -v seqtk || true)"

SUMMARY_FILE="${OUTDIR}/verification_summary.txt"
LOGDIR="${PROJECT}/logs"

EXPECTED_READS=395514
EXPECTED_BASES=1999999560

RUN_ID=$(date +"%Y%m%d_%H%M%S")
LOG_FILE="${LOGDIR}/38_ont_verification_2GB_${RUN_ID}.log"

mkdir -p "$LOGDIR"

exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "STEP 38: ONT 2GB SUBSAMPLED FASTQ VERIFICATION"
echo "============================================================"
echo "Started: $(date)"
echo "Sample: ${SAMPLE}"
echo

# ------------------------------------------------------------
# 1. Check input files
# ------------------------------------------------------------

echo "[1/6] Checking files..."

for FILE in "$INPUT_FASTQ" "$IDS_FILE" "$SUBSAMPLED_FASTQ"; do
    [[ -s "$FILE" ]] || {
        echo "ERROR: Missing or empty file: $FILE"
        exit 1
    }
done

[[ -n "$SEQTK" && -x "$SEQTK" ]] || {
    echo "ERROR: seqtk executable not found in PATH."
    exit 1
}

echo "All required files: PASS"
echo "seqtk executable: ${SEQTK}"
echo

# ------------------------------------------------------------
# 2. Check gzip integrity
# ------------------------------------------------------------

echo "[2/6] Checking gzip integrity..."

gzip -t "$INPUT_FASTQ"
gzip -t "$SUBSAMPLED_FASTQ"

echo "Source FASTQ gzip: PASS"
echo "Subsampled FASTQ gzip: PASS"
echo

# ------------------------------------------------------------
# 3. Check read count and total bases
# ------------------------------------------------------------

echo "[3/6] Checking FASTQ statistics..."

read ACTUAL_READS ACTUAL_BASES < <(
    "$SEQTK" size "$SUBSAMPLED_FASTQ" | awk '{print $(NF-1), $NF}'
)

echo "Expected reads: ${EXPECTED_READS}"
echo "Observed reads: ${ACTUAL_READS}"
echo "Expected bases: ${EXPECTED_BASES}"
echo "Observed bases: ${ACTUAL_BASES}"

[[ "$ACTUAL_READS" -eq "$EXPECTED_READS" ]] || {
    echo "ERROR: Read count mismatch."
    exit 1
}

[[ "$ACTUAL_BASES" -eq "$EXPECTED_BASES" ]] || {
    echo "ERROR: Base count mismatch."
    exit 1
}

echo "FASTQ statistics: PASS"
echo

# ------------------------------------------------------------
# 4. Check selected ID count and uniqueness
# ------------------------------------------------------------

echo "[4/6] Checking selected read IDs..."

ID_COUNT=$(wc -l < "$IDS_FILE")
UNIQUE_ID_COUNT=$(sort -u "$IDS_FILE" | wc -l)

echo "Selected IDs: ${ID_COUNT}"
echo "Unique selected IDs: ${UNIQUE_ID_COUNT}"

[[ "$ID_COUNT" -eq "$EXPECTED_READS" ]] || {
    echo "ERROR: Selected ID count mismatch."
    exit 1
}

[[ "$UNIQUE_ID_COUNT" -eq "$EXPECTED_READS" ]] || {
    echo "ERROR: Duplicate IDs found."
    exit 1
}

echo "Selected ID uniqueness: PASS"
echo

# ------------------------------------------------------------
# 5. Compare extracted FASTQ IDs with selected IDs
# ------------------------------------------------------------

echo "[5/6] Comparing extracted FASTQ IDs..."

TMP_EXTRACTED_IDS=$(mktemp)
TMP_SORTED_SELECTED=$(mktemp)
TMP_SORTED_EXTRACTED=$(mktemp)

trap 'rm -f "$TMP_EXTRACTED_IDS" "$TMP_SORTED_SELECTED" "$TMP_SORTED_EXTRACTED"' EXIT

gzip -cd "$SUBSAMPLED_FASTQ" | awk 'NR % 4 == 1 {
    sub(/^@/, "")
    split($0, a, /[[:space:]]/)
    print a[1]
}' > "$TMP_EXTRACTED_IDS"

sort "$IDS_FILE" > "$TMP_SORTED_SELECTED"
sort "$TMP_EXTRACTED_IDS" > "$TMP_SORTED_EXTRACTED"

EXTRACTED_ID_COUNT=$(wc -l < "$TMP_EXTRACTED_IDS")
UNIQUE_EXTRACTED_COUNT=$(sort -u "$TMP_EXTRACTED_IDS" | wc -l)

echo "Extracted FASTQ IDs: ${EXTRACTED_ID_COUNT}"
echo "Unique extracted IDs: ${UNIQUE_EXTRACTED_COUNT}"

[[ "$EXTRACTED_ID_COUNT" -eq "$EXPECTED_READS" ]] || {
    echo "ERROR: Extracted ID count mismatch."
    exit 1
}

[[ "$UNIQUE_EXTRACTED_COUNT" -eq "$EXPECTED_READS" ]] || {
    echo "ERROR: Duplicate extracted IDs found."
    exit 1
}

if ! cmp -s "$TMP_SORTED_SELECTED" "$TMP_SORTED_EXTRACTED"; then
    echo "ERROR: Selected IDs and extracted FASTQ IDs do not match."
    exit 1
fi

echo "Selected IDs vs extracted FASTQ IDs: EXACT MATCH"
echo

# ------------------------------------------------------------
# 6. Save verification summary
# ------------------------------------------------------------

echo "[6/6] Saving verification summary..."

cat > "$SUMMARY_FILE" <<EOF
STEP 38: ONT 2GB SUBSAMPLED FASTQ VERIFICATION
============================================================

Sample: ${SAMPLE}

FILES
Source FASTQ: ${INPUT_FASTQ}
Selected IDs: ${IDS_FILE}
Subsampled FASTQ: ${SUBSAMPLED_FASTQ}

RESULTS
Expected reads: ${EXPECTED_READS}
Observed reads: ${ACTUAL_READS}
Expected bases: ${EXPECTED_BASES}
Observed bases: ${ACTUAL_BASES}

ID VERIFICATION
Selected ID count: ${ID_COUNT}
Unique selected IDs: ${UNIQUE_ID_COUNT}
Extracted ID count: ${EXTRACTED_ID_COUNT}
Unique extracted IDs: ${UNIQUE_EXTRACTED_COUNT}
Selected and extracted IDs: EXACT MATCH

VALIDATION
Source gzip integrity: PASS
Subsampled gzip integrity: PASS
Read count: PASS
Total bases: PASS
Selected ID uniqueness: PASS
Extracted ID uniqueness: PASS
Selected vs extracted IDs: PASS

STEP 38 STATUS: SUCCESSFUL
Execution date: $(date)
Log file: ${LOG_FILE}
EOF

echo "Summary: ${SUMMARY_FILE}"

echo
echo "============================================================"
echo "STEP 38 COMPLETED SUCCESSFULLY"
echo "Finished: $(date)"
echo "============================================================"

