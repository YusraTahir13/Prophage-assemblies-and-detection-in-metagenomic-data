
#!/usr/bin/env bash

set -Eeuo pipefail

# ============================================================
# Script 18: Host Removal FASTQ Extraction
# Sample: ERR14838507
#
# Uses the already-generated SAM file.
# Does NOT run Minimap2 alignment again.
# Extracts unmapped reads:
# samtools fastq -n -f 4
# ============================================================

# Project paths
PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
SAMPLE="ERR14838507"
THREADS=3

SCRIPTDIR="${PROJECT}/scripts"
LOGDIR="${PROJECT}/logs"

OUTDIR="${PROJECT}/results/host_removal_ONT_long_reads"

SAM="${OUTDIR}/${SAMPLE}.host_alignment.sam"

FINAL_FASTQ="${OUTDIR}/reads_${SAMPLE}.fastq.gz"

REPORT="${OUTDIR}/18_${SAMPLE}_host_removal_fastq_extraction_summary.txt"

MINIMAP2="${HOME}/minimap2-v2.26/minimap2"

# Timestamped log
RUN_ID=$(date +%Y%m%d_%H%M%S)

LOG="${LOGDIR}/18_${SAMPLE}_host_removal_fastq_extraction_${RUN_ID}.log"

# Temporary output
TMP_FASTQ="${OUTDIR}/.reads_${SAMPLE}.fastq.gz.tmp"

# ============================================================
# Check required directories and files
# ============================================================

if [[ ! -d "$SCRIPTDIR" ]]; then
    echo "ERROR: Scripts directory not found: $SCRIPTDIR"
    exit 1
fi

if [[ ! -d "$LOGDIR" ]]; then
    echo "ERROR: Logs directory not found: $LOGDIR"
    exit 1
fi

if [[ ! -d "$OUTDIR" ]]; then
    echo "ERROR: Results directory not found: $OUTDIR"
    exit 1
fi

if [[ ! -s "$SAM" ]]; then
    echo "ERROR: SAM file missing or empty: $SAM"
    exit 1
fi

if ! command -v samtools >/dev/null 2>&1; then
    echo "ERROR: samtools is not available in PATH."
    exit 1
fi

if [[ ! -x "$MINIMAP2" ]]; then
    echo "ERROR: Minimap2 executable not found: $MINIMAP2"
    exit 1
fi

if [[ -e "$FINAL_FASTQ" ]]; then
    echo "ERROR: Output FASTQ already exists:"
    echo "$FINAL_FASTQ"
    echo "Move or rename the existing file before rerunning."
    exit 1
fi

if [[ -e "$REPORT" ]]; then
    echo "ERROR: Summary report already exists:"
    echo "$REPORT"
    echo "Move or rename the existing report before rerunning."
    exit 1
fi

# ============================================================
# Start logging
# ============================================================

exec > >(tee -a "$LOG") 2>&1

cleanup() {
    rm -f "$TMP_FASTQ"
}

trap cleanup EXIT

echo "============================================================"
echo "SCRIPT 18: HOST REMOVAL FASTQ EXTRACTION"
echo "============================================================"

echo "Sample:       $SAMPLE"
echo "Project:      $PROJECT"
echo "Input SAM:    $SAM"
echo "Output FASTQ: $FINAL_FASTQ"
echo "Summary:      $REPORT"
echo "Log:          $LOG"
echo "Threads:      $THREADS"

echo
echo "Start time: $(date)"

# ============================================================
# Software versions
# ============================================================

SAMTOOLS_VERSION=$(samtools --version | head -n 1)
MINIMAP2_VERSION=$("$MINIMAP2" --version)

echo
echo "Software versions:"
echo "$SAMTOOLS_VERSION"
echo "Minimap2: $MINIMAP2_VERSION"

# ============================================================
# Step 1: Count SAM alignment records
# One SAM scan for all alignment-record categories.
# ============================================================

echo
echo "Step 1: Counting SAM alignment records..."

COUNTS=$(samtools view "$SAM" | awk '
BEGIN {
    total=0
    mapped=0
    unmapped=0
    primary=0
    secondary=0
    supplementary=0
    primary_mapped=0
    primary_unmapped=0
}
{
    flag=$2
    total++

    is_unmapped = int(flag / 4) % 2
    is_secondary = int(flag / 256) % 2
    is_supplementary = int(flag / 2048) % 2

    if (is_unmapped)
        unmapped++
    else
        mapped++

    if (is_secondary)
        secondary++

    if (is_supplementary)
        supplementary++

    if (!is_secondary && !is_supplementary) {
        primary++

        if (is_unmapped)
            primary_unmapped++
        else
            primary_mapped++
    }
}
END {
    printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", \
    total, mapped, unmapped, primary, secondary, \
    supplementary, primary_mapped, primary_unmapped
}')

IFS=$'\t' read -r \
    TOTAL_RECORDS \
    MAPPED_RECORDS \
    UNMAPPED_RECORDS \
    PRIMARY_RECORDS \
    SECONDARY_RECORDS \
    SUPPLEMENTARY_RECORDS \
    PRIMARY_MAPPED \
    PRIMARY_UNMAPPED <<< "$COUNTS"

echo "Total alignment records: $TOTAL_RECORDS"
echo "Mapped records:          $MAPPED_RECORDS"
echo "Unmapped records:        $UNMAPPED_RECORDS"
echo "Primary records:         $PRIMARY_RECORDS"
echo "Secondary records:       $SECONDARY_RECORDS"
echo "Supplementary records:   $SUPPLEMENTARY_RECORDS"

# ============================================================
# Step 2: Extract unmapped reads
# ============================================================

echo
echo "Step 2: Extracting unmapped reads from SAM..."

samtools fastq \
    --threads "$THREADS" \
    -n \
    -f 4 \
    "$SAM" | gzip -c > "$TMP_FASTQ"

# ============================================================
# Step 3: Validate compressed FASTQ and count reads
# This single decompression pass checks the gzip stream and
# verifies that FASTQ has complete four-line records.
# ============================================================

echo
echo "Step 3: Validating extracted FASTQ..."

FASTQ_READS=$(gzip -cd "$TMP_FASTQ" | awk '
END {
    if (NR % 4 != 0) {
        print "ERROR: FASTQ line count is not divisible by 4." > "/dev/stderr"
        exit 1
    }
    print NR / 4
}')

if [[ -z "$FASTQ_READS" ]]; then
    echo "ERROR: Could not determine FASTQ read count."
    exit 1
fi

mv "$TMP_FASTQ" "$FINAL_FASTQ"

echo "FASTQ validation: PASSED"
echo "Extracted FASTQ reads: $FASTQ_READS"

# ============================================================
# Step 4: Calculate percentages
# ============================================================

if (( TOTAL_RECORDS > 0 )); then
    MAPPED_PERCENT=$(awk -v a="$MAPPED_RECORDS" -v b="$TOTAL_RECORDS" \
        'BEGIN {printf "%.2f", (a/b)*100}')

    UNMAPPED_PERCENT=$(awk -v a="$UNMAPPED_RECORDS" -v b="$TOTAL_RECORDS" \
        'BEGIN {printf "%.2f", (a/b)*100}')
else
    MAPPED_PERCENT="NA"
    UNMAPPED_PERCENT="NA"
fi

# ============================================================
# Step 5: Generate summary report
# ============================================================

echo
echo "Step 4: Generating summary report..."

{
    echo "============================================================"
    echo "HOST REMOVAL FASTQ EXTRACTION SUMMARY"
    echo "============================================================"
    echo
    echo "Sample: $SAMPLE"
    echo "Date: $(date)"
    echo
    echo "INPUT FILES"
    echo "SAM: $SAM"
    echo
    echo "OUTPUT FILES"
    echo "Extracted FASTQ: $FINAL_FASTQ"
    echo "Summary report: $REPORT"
    echo "Log file: $LOG"
    echo
    echo "SOFTWARE VERSIONS"
    echo "$SAMTOOLS_VERSION"
    echo "Minimap2: $MINIMAP2_VERSION"
    echo
    echo "SAM ALIGNMENT RECORD COUNTS"
    echo "Total records: $TOTAL_RECORDS"
    echo "Mapped records: $MAPPED_RECORDS (${MAPPED_PERCENT}%)"
    echo "Unmapped records: $UNMAPPED_RECORDS (${UNMAPPED_PERCENT}%)"
    echo "Primary records: $PRIMARY_RECORDS"
    echo "Primary mapped records: $PRIMARY_MAPPED"
    echo "Primary unmapped records: $PRIMARY_UNMAPPED"
    echo "Secondary records: $SECONDARY_RECORDS"
    echo "Supplementary records: $SUPPLEMENTARY_RECORDS"
    echo
    echo "EXTRACTED FASTQ"
    echo "FASTQ reads: $FASTQ_READS"
    echo "Gzip/FASTQ validation: PASSED"
    echo
    echo "EXTRACTION METHOD"
    echo "samtools fastq --threads $THREADS -n -f 4"
    echo
    echo "IMPORTANT NOTES"
    echo "Counts above are SAM alignment-record counts, not necessarily"
    echo "unique original read counts."
    echo "samtools fastq default filtering excludes secondary and"
    echo "supplementary records from FASTQ output."
    echo "Unmapped-record extraction alone does not prove that all"
    echo "extracted reads are free of human-derived sequence."
    echo "A positive-control alignment should be performed separately"
    echo "to verify the reference and alignment setup."
    echo
    echo "============================================================"
    echo "END OF REPORT"
    echo "============================================================"
} > "$REPORT"

# ============================================================
# Step 6: Final status
# ============================================================

echo
echo "============================================================"
echo "SCRIPT 18 COMPLETED SUCCESSFULLY"
echo "============================================================"

echo "Extracted FASTQ: $FINAL_FASTQ"
echo "Summary report:  $REPORT"
echo "Log file:        $LOG"

echo
echo "Finish time: $(date)"

