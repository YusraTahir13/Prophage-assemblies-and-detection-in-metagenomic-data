
#!/usr/bin/env bash

# ============================================================
# Script: 44_short_read_depth.sh
# Project: D02_T2_pilot
# Purpose: Calculate short-read contig depth using MetaBAT2
#
# Reference workflow:
# Bhattlab Snakemake and Nextflow binning workflows
#
# Software:
# jgi_summarize_bam_contig_depths (MetaBAT2 2.15)
#
# Input:
#   assembly_mapping/short_read/ERR14836067.bam
#   assembly_mapping/short_read/ERR14836067.bam.bai
#   assembly_mapping/short_read/index/ERR14836067.fa
#
# Parameters:
#   --percentIdentity 50
#   --minContigLength 1000
#   --minContigDepth 1
#
# Outputs:
#   assembly_mapping/short_read/ERR14836067.fa.depth.txt
#   assembly_mapping/short_read/ERR14836067.fa.paired.txt
#
# Log:
#   logs/44_short_read_depth.log
#
# Threads:
#   Not applicable (tool does not provide a threads option)
# ============================================================

set -Eeuo pipefail

# Identify project directory from script location
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$PROJECT_ROOT"

# Define input files
SAMPLE="ERR14836067"

BAM="assembly_mapping/short_read/${SAMPLE}.bam"
BAI="${BAM}.bai"

ASSEMBLY="assemblies/Short_Read_Assembly_MEGAHIT/${SAMPLE}/${SAMPLE}.contigs.fa"
REFERENCE="assembly_mapping/short_read/index/${SAMPLE}.fa"

# Define output files
OUT_DIR="assembly_mapping/short_read"

DEPTH_OUT="${OUT_DIR}/${SAMPLE}.fa.depth.txt"
PAIRED_OUT="${OUT_DIR}/${SAMPLE}.fa.paired.txt"

# Define log
LOG="logs/44_short_read_depth.log"

# Save terminal output to log and display it
exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "SHORT-READ CONTIG DEPTH CALCULATION"
echo "============================================================"
echo "Date: $(date)"
echo "Sample: $SAMPLE"
echo "Project: $PROJECT_ROOT"
echo

# Check required input files
echo "STEP 1: Check input files"

for FILE in "$BAM" "$BAI" "$ASSEMBLY" "$REFERENCE"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing or empty input: $FILE"
        exit 1
    fi
    echo "FOUND: $FILE"
done

# Check BAM integrity
echo
echo "STEP 2: Check BAM integrity"

samtools quickcheck -v "$BAM"
echo "BAM quickcheck passed."

# Verify reference assembly identity
echo
echo "STEP 3: Verify reference assembly"

if ! cmp -s "$ASSEMBLY" "$REFERENCE"; then
    echo "ERROR: Original and mapping reference FASTA differ."
    exit 1
fi

echo "Original and mapping reference FASTA are identical."

# Check software
echo
echo "STEP 4: Check software"

if ! command -v jgi_summarize_bam_contig_depths >/dev/null 2>&1; then
    echo "ERROR: jgi_summarize_bam_contig_depths not found."
    exit 1
fi

TOOL_INFO="$(jgi_summarize_bam_contig_depths --help 2>&1 || true)"
printf '%s\n' "$TOOL_INFO" | sed -n '1p'

echo "Executable: $(command -v jgi_summarize_bam_contig_depths)"
echo "Samtools version:"
samtools --version | sed -n '1,2p'

# Prevent accidental overwrite
echo
echo "STEP 5: Check output files"

if [[ -e "$DEPTH_OUT" || -e "$PAIRED_OUT" ]]; then
    echo "ERROR: An output file already exists."
    echo "Please inspect existing files before rerunning."
    exit 1
fi

# Calculate contig depth
echo
echo "STEP 6: Calculate contig depth"

echo "Percent identity: 50"
echo "Minimum contig length: 1000 bp"
echo "Minimum contig depth: 1"
echo "Input BAM: $BAM"
echo

jgi_summarize_bam_contig_depths \
    --outputDepth "$DEPTH_OUT" \
    --pairedContigs "$PAIRED_OUT" \
    --minContigLength 1000 \
    --minContigDepth 1 \
    "$BAM" \
    --percentIdentity 50

# Verify outputs
echo
echo "STEP 7: Verify output files"

for FILE in "$DEPTH_OUT" "$PAIRED_OUT"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Output missing or empty: $FILE"
        exit 1
    fi
    ls -lh "$FILE"
done

echo
echo "============================================================"
echo "SHORT-READ DEPTH CALCULATION COMPLETED"
echo "Date: $(date)"
echo "Depth output: $DEPTH_OUT"
echo "Paired contigs: $PAIRED_OUT"
echo "Log: $LOG"
echo "============================================================"

