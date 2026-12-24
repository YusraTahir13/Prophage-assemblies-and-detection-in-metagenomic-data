
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 47_short_read_binning.sh
# Project: D02_T2_pilot
# Purpose: Independent short-read assembly binning
#
# Tools:
#   MetaBAT2 2.15
#   MaxBin2 2.2.7
#   CONCOCT 1.1.0
#
# File paths and thread counts adapted for this project.
#
# CPU allocation: 1 thread per tool
# Tools run sequentially.
# ============================================================

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$PROJECT_ROOT"

SAMPLE="ERR14836067"

# Input files
CONTIGS="assemblies/Short_Read_Assembly_MEGAHIT/${SAMPLE}/${SAMPLE}.contigs.fa"
BAM="assembly_mapping/short_read/${SAMPLE}.bam"
DEPTH="assembly_mapping/short_read/${SAMPLE}.fa.depth.txt"

# Output directories
OUTDIR="binning/short_read"
METABAT_DIR="${OUTDIR}/metabat"
MAXBIN_DIR="${OUTDIR}/maxbin"
CONCOCT_DIR="${OUTDIR}/concoct"

THREADS=1
LOG="logs/47_short_read_binning.log"

# Create output directories
mkdir -p logs "$METABAT_DIR" "$MAXBIN_DIR" "$CONCOCT_DIR"

# Record terminal output and errors in log
exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "SHORT-READ BINNING STARTED"
echo "Date: $(date)"
echo "Sample: $SAMPLE"
echo "Threads per tool: $THREADS"
echo "============================================================"

# ------------------------------------------------------------
# STEP 1: Check input files
# ------------------------------------------------------------

echo
echo "STEP 1: Checking input files"

for FILE in "$CONTIGS" "$BAM" "${BAM}.bai" "$DEPTH"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing or empty input: $FILE"
        exit 1
    fi
    ls -lh "$FILE"
done

# ------------------------------------------------------------
# STEP 2: Check required software
# ------------------------------------------------------------

echo
echo "STEP 2: Checking software availability"

for TOOL in metabat2 run_MaxBin.pl cut_up_fasta.py \
            concoct_coverage_table.py concoct \
            merge_cutup_clustering.py extract_fasta_bins.py; do

    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: Required tool not found: $TOOL"
        exit 1
    fi

    echo "FOUND: $TOOL"
done

# ------------------------------------------------------------
# STEP 3: Prevent accidental overwrite
# ------------------------------------------------------------

echo
echo "STEP 3: Checking output directories"

for DIR in "$METABAT_DIR" "$MAXBIN_DIR" "$CONCOCT_DIR"; do

    EXISTING_FILE="$(find "$DIR" -mindepth 1 -print -quit)"

    if [[ -n "$EXISTING_FILE" ]]; then
        echo "ERROR: Output directory is not empty: $DIR"
        echo "Please inspect existing results before running."
        exit 1
    fi
done

# ------------------------------------------------------------
# STEP 4: MetaBAT2 binning
#
# Original Bhattlab parameters:
# --seed 1
# --unbinned
# --inFile
# --outFile
# --abdFile
#
# Thread count adapted to 1.
# ------------------------------------------------------------

echo
echo "STEP 4: MetaBAT2 binning started"

metabat2 \
    --seed 1 \
    -t "$THREADS" \
    --unbinned \
    --inFile "$CONTIGS" \
    --outFile "${METABAT_DIR}/metabat_bins" \
    --abdFile "$DEPTH"

echo "MetaBAT2 completed."

# ------------------------------------------------------------
# STEP 5: MaxBin2 binning
#
# Abundance file generated using:
# Column 1 = Contig ID
# Column 4 = Sample coverage
#
# ------------------------------------------------------------

echo
echo "STEP 5: MaxBin2 binning started"

cut -f 1,4 "$DEPTH" | tail -n +2 \
    > "${MAXBIN_DIR}/abundance.txt"

if [[ ! -s "${MAXBIN_DIR}/abundance.txt" ]]; then
    echo "ERROR: MaxBin abundance file is empty."
    exit 1
fi

run_MaxBin.pl \
    -contig "$CONTIGS" \
    -out "${MAXBIN_DIR}/maxbin" \
    -abund "${MAXBIN_DIR}/abundance.txt" \
    -thread "$THREADS"

echo "MaxBin2 completed."

# ------------------------------------------------------------
# STEP 6: CONCOCT binning
#
# Step 6A: Cut assembly into 10 kb subcontigs
# Step 6B: Generate coverage table from BAM
# Step 6C: Run CONCOCT clustering
# Step 6D: Merge subcontig clusters
# Step 6E: Extract original contig bins
#
# ------------------------------------------------------------

echo
echo "STEP 6: CONCOCT binning started"

mkdir -p "${CONCOCT_DIR}/concoct_bins"

(
    cd "$CONCOCT_DIR"

    echo "6A: Creating 10 kb subcontigs"

    cut_up_fasta.py "$PROJECT_ROOT/$CONTIGS" \
        -c 10000 \
        -o 0 \
        --merge_last \
        -b contigs.bed \
        > contigs_10K.fa

    echo "6B: Generating coverage table"

    concoct_coverage_table.py \
        contigs.bed \
        "$PROJECT_ROOT/$BAM" \
        > coverage_table.tsv

    echo "6C: Running CONCOCT"

    concoct \
        --composition_file contigs_10K.fa \
        --coverage_file coverage_table.tsv \
        -b concoct_output \
        --threads "$THREADS"

    echo "6D: Merging clustering results"

    merge_cutup_clustering.py \
        concoct_output_clustering_gt1000.csv \
        > clustering_merged.csv

    echo "6E: Extracting original contig bins"

    extract_fasta_bins.py \
        "$PROJECT_ROOT/$CONTIGS" \
        clustering_merged.csv \
        --output_path concoct_bins/
)

echo "CONCOCT completed."

# ------------------------------------------------------------
# STEP 7: Verify important output files
# ------------------------------------------------------------

echo
echo "STEP 7: Output verification"

for FILE in \
    "${METABAT_DIR}/metabat_bins"* \
    "${MAXBIN_DIR}/abundance.txt" \
    "${CONCOCT_DIR}/contigs_10K.fa" \
    "${CONCOCT_DIR}/contigs.bed" \
    "${CONCOCT_DIR}/coverage_table.tsv" \
    "${CONCOCT_DIR}/concoct_output_clustering_gt1000.csv" \
    "${CONCOCT_DIR}/clustering_merged.csv"; do

    if [[ -f "$FILE" && -s "$FILE" ]]; then
        ls -lh "$FILE"
    fi
done

echo
echo "MetaBAT2 bin files:"
find "$METABAT_DIR" -maxdepth 1 -type f -name '*.fa' -print

echo
echo "MaxBin2 output files:"
find "$MAXBIN_DIR" -maxdepth 1 -type f -print

echo
echo "CONCOCT bin files:"
find "$CONCOCT_DIR/concoct_bins" -maxdepth 1 -type f -print

# ------------------------------------------------------------
# FINAL
# ------------------------------------------------------------

echo
echo "============================================================"
echo "SHORT-READ BINNING SCRIPT FINISHED"
echo "Date: $(date)"
echo "Output directory: $OUTDIR"
echo "Log file: $LOG"
echo "============================================================"

