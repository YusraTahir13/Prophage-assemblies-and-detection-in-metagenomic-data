
#!/usr/bin/env bash

set -Eeuo pipefail

# ==================================================
# 1. PROJECT CONFIGURATION
# ==================================================

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

SAMPLE="ERR14838507"

INPUT="${PROJECT}/cleaned_reads/filtered_long_reads_fastplong/${SAMPLE}.qc.fq.gz"

REF="${PROJECT}/references/hg38/hg38.fa"

OUTDIR="${PROJECT}/results/host_removal_ONT_long_reads"

LOG="${PROJECT}/logs/17_host_removal.log"

THREADS=3

MINIMAP2="${HOME}/minimap2-v2.26/minimap2"


# ==================================================
# 2. CHECK EXISTING PARENT FOLDERS
# ==================================================

[[ -d "${PROJECT}/scripts" ]] || {
    echo "ERROR: scripts folder does not exist."
    exit 1
}

[[ -d "${PROJECT}/results" ]] || {
    echo "ERROR: results folder does not exist."
    exit 1
}

[[ -d "${PROJECT}/logs" ]] || {
    echo "ERROR: logs folder does not exist."
    exit 1
}

mkdir -p "$OUTDIR"

exec > >(tee -a "$LOG") 2>&1

trap 'echo "ERROR: Script failed at line $LINENO. Check the log and output files."' ERR


# ==================================================
# 3. CHECK INPUT, REFERENCE AND SOFTWARE
# ==================================================

echo "=========================================="
echo "HOST REMOVAL: ${SAMPLE}"
echo "=========================================="

date

[[ -s "$INPUT" ]] || {
    echo "ERROR: Input FASTQ missing or empty."
    exit 1
}

[[ -s "$REF" ]] || {
    echo "ERROR: Reference FASTA missing or empty."
    exit 1
}

[[ -x "$MINIMAP2" ]] || {
    echo "ERROR: Minimap2 executable not found."
    exit 1
}

command -v samtools >/dev/null 2>&1 || {
    echo "ERROR: Samtools not found."
    exit 1
}

gzip -t "$INPUT"

MINIMAP2_VERSION=$("$MINIMAP2" --version)

SAMTOOLS_VERSION=$(samtools --version | sed -n '1p')

echo "Input: $INPUT"
echo "Reference: $REF"
echo "Output folder: $OUTDIR"
echo "Threads: $THREADS"

echo "Minimap2 version: $MINIMAP2_VERSION"
echo "Samtools version: $SAMTOOLS_VERSION"

echo "Available disk space:"
df -h "$OUTDIR"


# ==================================================
# 4. DEFINE OUTPUT FILES
# ==================================================

SAM="${OUTDIR}/${SAMPLE}.host_alignment.sam"

OUT_FASTQ="${OUTDIR}/reads_${SAMPLE}.fastq"

FINAL_FASTQ="${OUTDIR}/reads_${SAMPLE}.fastq.gz"

FLAGSTAT="${OUTDIR}/${SAMPLE}.flagstat.txt"

MAPPING_STATS="${OUTDIR}/${SAMPLE}.mapping_stats.txt"

COUNTS="${OUTDIR}/${SAMPLE}.read_counts.tsv"

VERSIONS="${OUTDIR}/${SAMPLE}.versions.txt"


# ==================================================
# 5. PREVENT ACCIDENTAL OVERWRITING
# ==================================================

for FILE in "$SAM" "$OUT_FASTQ" "$FINAL_FASTQ" \
            "$FLAGSTAT" "$MAPPING_STATS" "$COUNTS" "$VERSIONS"
do
    if [[ -e "$FILE" ]]; then
        echo "ERROR: Output file already exists:"
        echo "$FILE"
        echo "Inspect existing files before rerunning."
        exit 1
    fi
done


# ==================================================
# 6. COUNT INPUT READS
# ==================================================

count_fastq() {
    gzip -cd "$1" | awk '
    END {
        if (NR % 4 != 0) {
            print "ERROR: Invalid FASTQ format" > "/dev/stderr"
            exit 1
        }
        print NR/4
    }'
}

INPUT_READS=$(count_fastq "$INPUT")

echo "Total input reads: $INPUT_READS"


# ==================================================
# 7. MINIMAP2 HOST ALIGNMENT
# ==================================================

echo "Starting Minimap2 alignment..."

"$MINIMAP2" \
    -x map-ont \
    -t "$THREADS" \
    -a \
    "$REF" \
    "$INPUT" \
    > "$SAM"

[[ -s "$SAM" ]] || {
    echo "ERROR: SAM file is empty."
    exit 1
}

echo "Alignment completed."
echo "Permanent SAM saved: $SAM"


# ==================================================
# 8. GENERATE ALIGNMENT STATISTICS
# ==================================================

echo "Generating flagstat statistics..."

samtools flagstat "$SAM" > "$FLAGSTAT"

echo "Generating detailed mapping statistics..."

samtools stats "$SAM" > "$MAPPING_STATS"


# ==================================================
# 9. COUNT PRIMARY ALIGNMENT RECORDS
# ==================================================

# Exclude secondary (0x100) and supplementary (0x800)
# records when counting primary records.

TOTAL_PRIMARY=$(samtools view -c -F 2304 "$SAM")

MAPPED_PRIMARY=$(samtools view -c -F 2308 "$SAM")

UNMAPPED_PRIMARY=$(samtools view -c -f 4 -F 2304 "$SAM")


# ==================================================
# 10. EXTRACT UNMAPPED READS
# ==================================================

echo "Extracting unmapped reads..."

samtools fastq \
    --threads "$THREADS" \
    -n \
    -f 4 \
    "$SAM" \
    > "$OUT_FASTQ"


# ==================================================
# 11. COMPRESS AND VALIDATE FINAL FASTQ
# ==================================================

gzip "$OUT_FASTQ"

gzip -t "$FINAL_FASTQ"

OUTPUT_READS=$(count_fastq "$FINAL_FASTQ")

REMOVED_READS=$((INPUT_READS - OUTPUT_READS))

if (( INPUT_READS > 0 )); then
    MAPPING_PERCENT=$(awk -v m="$MAPPED_PRIMARY" -v t="$TOTAL_PRIMARY" \
        'BEGIN { if (t > 0) printf "%.2f", (m/t)*100; else print "0.00" }')
else
    MAPPING_PERCENT="0.00"
fi


# ==================================================
# 12. SAVE READ COUNT SUMMARY
# ==================================================

{
    printf "Metric\tReads\n"
    printf "Input_reads\t%s\n" "$INPUT_READS"
    printf "Total_primary_records\t%s\n" "$TOTAL_PRIMARY"
    printf "Mapped_primary_records\t%s\n" "$MAPPED_PRIMARY"
    printf "Unmapped_primary_records\t%s\n" "$UNMAPPED_PRIMARY"
    printf "Retained_FASTQ_reads\t%s\n" "$OUTPUT_READS"
    printf "Removed_reads\t%s\n" "$REMOVED_READS"
    printf "Mapping_percentage\t%s%%\n" "$MAPPING_PERCENT"
} > "$COUNTS"


# ==================================================
# 13. SAVE SOFTWARE AND PARAMETER INFORMATION
# ==================================================

{
    echo "Sample: $SAMPLE"
    echo "Input FASTQ: $INPUT"
    echo "Reference FASTA: $REF"
    echo "Minimap2 version: $MINIMAP2_VERSION"
    echo "Samtools version: $SAMTOOLS_VERSION"
    echo "Minimap2 preset: map-ont"
    echo "Alignment format: SAM"
    echo "Threads: $THREADS"
    echo "SAM retained permanently: Yes"
} > "$VERSIONS"


# ==================================================
# 14. COMPLETION SUMMARY
# ==================================================

echo "=========================================="
echo "HOST REMOVAL COMPLETED"
echo "=========================================="

echo "Input reads: $INPUT_READS"
echo "Primary mapped records: $MAPPED_PRIMARY"
echo "Primary unmapped records: $UNMAPPED_PRIMARY"
echo "Retained FASTQ reads: $OUTPUT_READS"
echo "Removed reads: $REMOVED_READS"
echo "Primary mapping percentage: ${MAPPING_PERCENT}%"

echo "------------------------------------------"
echo "PERMANENT SAM:"
echo "$SAM"

echo "FINAL UNMAPPED FASTQ:"
echo "$FINAL_FASTQ"

echo "READ COUNT SUMMARY:"
echo "$COUNTS"

echo "LOG FILE:"
echo "$LOG"

echo "SAM file has NOT been deleted."

date

echo "HOST REMOVAL FINISHED SUCCESSFULLY."

