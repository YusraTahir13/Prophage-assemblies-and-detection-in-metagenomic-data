
#!/usr/bin/env bash

# ============================================================
# Script: 43_short_read_mapping.sh
# Project: D02_T2_pilot
# Stage: 5 - Short-read to assembly mapping
#
# Reference rules:
# bwa_index_setup
# bwa_index
# bwa_align
# bam_idx
#
# Sample: ERR14836067
#
# Input:
#   MEGAHIT assembly FASTA
#   Host-cleaned paired-end R1 and R2 reads
#
# Output:
#   Copied assembly
#   Five BWA index files
#   Sorted BAM
#   BAM index (.bai)
#   Software version record
#   Execution log
#
# Software:
#   BWA: locally installed version
#   Samtools: locally installed version
#
# Threads: 3 (adapted to available resources)
# ============================================================

set -euo pipefail

# Project directory
PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
cd "$PROJECT"

# Input files
ASSEMBLY="assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa"

R1="results/host_removal/ERR14836067_cleaned_1.fastq.gz"
R2="results/host_removal/ERR14836067_cleaned_2.fastq.gz"

# Sample information
SAMPLE="ERR14836067"

# Output directories
OUTDIR="assembly_mapping/short_read"
INDEXDIR="${OUTDIR}/index"
LOGDIR="logs"

# Output files
ASSEMBLY_COPY="${INDEXDIR}/${SAMPLE}.fa"
BAM="${OUTDIR}/${SAMPLE}.bam"
BAI="${BAM}.bai"

VERSION_FILE="${OUTDIR}/43_short_read_mapping_versions.txt"
LOG="${LOGDIR}/43_short_read_mapping.log"

# Available threads
THREADS=3

# Create output directories
mkdir -p "$INDEXDIR" "$LOGDIR"

# Save terminal output to log
exec > >(tee -a "$LOG") 2>&1

echo "=========================================="
echo "Short-read mapping started"
echo "Date: $(date)"
echo "Sample: $SAMPLE"
echo "Threads: $THREADS"
echo "=========================================="

# Check input files
for FILE in "$ASSEMBLY" "$R1" "$R2"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Input missing or empty: $FILE"
        exit 1
    fi
done

# Check software availability
for TOOL in bwa samtools; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: $TOOL not found in PATH"
        exit 1
    fi
done

# Prevent accidental overwrite of existing results
if [[ -e "$BAM" || -e "$BAI" ]]; then
    echo "ERROR: BAM or BAI already exists."
    echo "Inspect existing outputs before rerunning."
    exit 1
fi

# STEP 1: Copy assembly
echo ""
echo "STEP 1: Copy assembly"

cp "$ASSEMBLY" "$ASSEMBLY_COPY"

# STEP 2: Generate BWA index
echo ""
echo "STEP 2: BWA indexing"

bwa index "$ASSEMBLY_COPY"

# STEP 3: Map paired-end reads and sort BAM
echo ""
echo "STEP 3: BWA-MEM alignment and Samtools sorting"

bwa mem -t "$THREADS" "$ASSEMBLY_COPY" "$R1" "$R2" \
    | samtools sort --threads "$THREADS" > "$BAM"

# STEP 4: Index sorted BAM
echo ""
echo "STEP 4: Samtools BAM indexing"

samtools index -@ "$THREADS" "$BAM"

# STEP 5: Record software versions
echo ""
echo "STEP 5: Record software versions"

{
    echo "Project: D02_T2_pilot"
    echo "Script: 43_short_read_mapping.sh"
    echo "Sample: $SAMPLE"
    echo "Date: $(date)"
    echo ""
    echo "BWA version:"
    bwa 2>&1 | sed -n '1,3p'
    echo ""
    echo "Samtools version:"
    samtools --version | head -n 2
    echo ""
    echo "HTSlib version:"
    samtools --version | sed -n '3p'
    echo ""
    echo "Threads: $THREADS"
    echo "Alignment: bwa mem -t 3"
    echo "Sorting: samtools sort --threads 3"
    echo "Indexing: samtools index -@ 3"
} > "$VERSION_FILE"

echo ""
echo "=========================================="
echo "Short-read mapping completed"
echo "BAM: $BAM"
echo "BAI: $BAI"
echo "Versions: $VERSION_FILE"
echo "Log: $LOG"
echo "Date: $(date)"
echo "=========================================="

