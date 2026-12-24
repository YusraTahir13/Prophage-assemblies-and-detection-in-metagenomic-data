
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script 15: Fastplong long-read quality filtering
# ============================================================

# Project directory
PROJECT_DIR="/mnt/d/Metagenomics/D02_T2_pilot"

# Check input argument
if [[ $# -ne 1 ]]; then
    echo "Usage: bash scripts/15_fastplong_qc.sh /path/to/input.fastq.gz"
    exit 1
fi

INPUT=$(realpath "$1")

if [[ ! -f "$INPUT" ]]; then
    echo "ERROR: Input FASTQ file not found: $INPUT"
    exit 1
fi

# Check Fastplong version
VERSION=$(fastplong --version 2>&1)

if [[ "$VERSION" != "fastplong 0.3.0" ]]; then
    echo "ERROR: Fastplong 0.3.0 is required."
    echo "Detected version: $VERSION"
    exit 1
fi

# Extract sample name
FILE=$(basename "$INPUT")
SAMPLE="$FILE"

case "$SAMPLE" in
    *.fastq.gz) SAMPLE="${SAMPLE%.fastq.gz}" ;;
    *.fq.gz)    SAMPLE="${SAMPLE%.fq.gz}" ;;
    *.fastq)    SAMPLE="${SAMPLE%.fastq}" ;;
    *.fq)       SAMPLE="${SAMPLE%.fq}" ;;
esac

# Output directories
OUT_DIR="$PROJECT_DIR/cleaned_reads/filtered_long_reads_fastplong"
REPORT_DIR="$OUT_DIR/reports"
LOG_DIR="$PROJECT_DIR/logs"

# Create only the new output directories
mkdir -p "$REPORT_DIR"

# Output files
OUTPUT="$OUT_DIR/${SAMPLE}.qc.fq.gz"
HTML="$REPORT_DIR/${SAMPLE}.qc.html"
JSON="$REPORT_DIR/${SAMPLE}.qc.json"

# Single combined log file
LOG_FILE="$LOG_DIR/15_fastplong.log"

# Processing manifest
MANIFEST="$OUT_DIR/processing_manifest.tsv"

# Prevent overwriting existing results
if [[ -e "$OUTPUT" || -e "$HTML" || -e "$JSON" ]]; then
    echo "ERROR: Output already exists for sample $SAMPLE."
    echo "Inspect existing results before rerunning."
    exit 1
fi

# Start processing and record metadata
{
    echo
    echo "============================================================"
    echo "SCRIPT 15: FASTPLONG LONG-READ QUALITY FILTERING"
    echo "============================================================"
    echo "Sample: $SAMPLE"
    echo "Input FASTQ: $INPUT"
    echo "Output FASTQ: $OUTPUT"
    echo "Fastplong version: $VERSION"
    echo "Minimum read length: 500 bp"
    echo "Qualified quality threshold: Q10"
    echo "Adapter trimming: Disabled"
    echo "Start time: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "============================================================"
} >> "$LOG_FILE"

# Create manifest header
if [[ ! -f "$MANIFEST" ]]; then
    printf "Sample\tInput\tOutput\tVersion\tStatus\tRun_ID\n" > "$MANIFEST"
fi

RUN_ID=$(date '+%Y%m%d_%H%M%S')

# Run Fastplong
if fastplong \
    -i "$INPUT" \
    -o "$OUTPUT" \
    --length_required 500 \
    --qualified_quality_phred 10 \
    --json "$JSON" \
    --html "$HTML" \
    --disable_adapter_trimming \
    >> "$LOG_FILE" 2>&1
then
    if [[ -s "$OUTPUT" && -s "$HTML" && -s "$JSON" ]]; then
        STATUS="SUCCESS"
    else
        STATUS="FAILED"
    fi
else
    STATUS="FAILED"
fi

# Record final status
{
    echo
    echo "Sample: $SAMPLE"
    echo "Status: $STATUS"
    echo "End time: $(date '+%Y-%m-%d %H:%M:%S')"

    if [[ "$STATUS" == "SUCCESS" ]]; then
        echo "Filtered FASTQ: $OUTPUT"
        echo "HTML report: $HTML"
        echo "JSON report: $JSON"
    else
        echo "Processing failed. Check the Fastplong output above."
    fi

    echo "============================================================"
} >> "$LOG_FILE"

# Remove incomplete output files if processing failed
if [[ "$STATUS" == "FAILED" ]]; then
    rm -f "$OUTPUT" "$HTML" "$JSON"
fi

# Update manifest
printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$SAMPLE" "$INPUT" "$OUTPUT" "$VERSION" "$STATUS" "$RUN_ID" \
    >> "$MANIFEST"

if [[ "$STATUS" != "SUCCESS" ]]; then
    echo "Fastplong processing FAILED. Check logs/15_fastplong.log"
    exit 1
fi

echo "Fastplong processing completed successfully!"
echo "Sample: $SAMPLE"
echo "Filtered reads: $OUTPUT"
echo "Reports: $REPORT_DIR"
echo "Log: $LOG_FILE"

