
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 46_long_read_depth.sh
# Project: D02_T2_pilot
# Purpose: Calculate long-read contig depth for binning
# Tool: jgi_summarize_bam_contig_depths (MetaBAT2)
# ============================================================

PROJECT_ROOT="/mnt/d/Metagenomics/D02_T2_pilot"
SAMPLE="ERR14838507"

BAM="$PROJECT_ROOT/assembly_mapping/long_read/ERR14838507_lr.bam"

OUT_DIR="$PROJECT_ROOT/assembly_mapping/long_read"

DEPTH="$OUT_DIR/ERR14838507.fa.depth.txt"
PAIRED="$OUT_DIR/ERR14838507.fa.paired.txt"
VERSION_FILE="$OUT_DIR/46_long_read_depth_versions.txt"
LOG="$PROJECT_ROOT/logs/46_long_read_depth.log"

cd "$PROJECT_ROOT"

exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "Long-read depth calculation started"
echo "Date: $(date)"
echo "Sample: $SAMPLE"
echo "============================================================"

# -------------------- STEP 1: CHECK INPUT --------------------

echo
echo "STEP 1: Checking input BAM"

[[ -s "$BAM" ]] || {
    echo "ERROR: BAM missing or empty: $BAM"
    exit 1
}

ls -lh "$BAM"

# -------------------- STEP 2: CHECK TOOL ----------------------

echo
echo "STEP 2: Checking depth calculation tool"

command -v jgi_summarize_bam_contig_depths >/dev/null 2>&1 || {
    echo "ERROR: jgi_summarize_bam_contig_depths not found."
    exit 1
}

TOOL_INFO="$(jgi_summarize_bam_contig_depths --help 2>&1 || true)"

echo "$TOOL_INFO" | sed -n '1p'

# -------------------- STEP 3: PREVENT OVERWRITE --------------

echo
echo "STEP 3: Checking output files"

for FILE in "$DEPTH" "$VERSION_FILE"; do
    [[ -s "$FILE" ]] || {
        echo "ERROR: Expected output missing or empty:"
        echo "$FILE"
        exit 1
    }

    ls -lh "$FILE"
done

if [[ -s "$PAIRED" ]]; then
    echo "Paired-contig file generated:"
    ls -lh "$PAIRED"
else
    echo "No paired-contig file produced."
    echo "Expected for single-end ONT data when no paired contigs are reported."
fi

# -------------------- STEP 4: CALCULATE DEPTH ----------------

echo
echo "STEP 4: Calculating contig depth and paired-contig data"

jgi_summarize_bam_contig_depths \
    --outputDepth "$DEPTH" \
    --pairedContigs "$PAIRED" \
    --minContigLength 1000 \
    --minContigDepth 1 \
    --percentIdentity 50 \
    "$BAM"

echo "Depth calculation completed."

# -------------------- STEP 5: RECORD VERSION -----------------

echo
echo "STEP 5: Recording tool version and parameters"

{
    echo "Project: D02_T2_pilot"
    echo "Script: 46_long_read_depth.sh"
    echo "Sample: $SAMPLE"
    echo "Date: $(date)"
    echo
    echo "Tool version:"
    echo "$TOOL_INFO" | sed -n '1p'
    echo
    echo "Input BAM: $BAM"
    echo "Minimum contig length: 1000"
    echo "Minimum contig depth: 1"
    echo "Percent identity: 50"
} > "$VERSION_FILE"

cat "$VERSION_FILE"

# -------------------- STEP 6: VERIFY OUTPUTS -----------------

echo
echo "STEP 6: Verifying output files"

for FILE in "$DEPTH" "$PAIRED" "$VERSION_FILE"; do
    [[ -s "$FILE" ]] || {
        echo "ERROR: Expected output missing or empty:"
        echo "$FILE"
        exit 1
    }

    ls -lh "$FILE"
done

echo
echo "============================================================"
echo "Long-read depth calculation completed"
echo "Depth file: $DEPTH"
echo "Paired-contig file: optional for ONT data"
echo "Version record: $VERSION_FILE"
echo "Log: $LOG"
echo "============================================================"

