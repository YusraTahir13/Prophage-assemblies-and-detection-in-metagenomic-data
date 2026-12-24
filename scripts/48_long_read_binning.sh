
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 48_long_read_binning.sh
# Project: D02_T2_pilot
# Purpose: Independent long-read assembly binning
#
# Tools:
#   MetaBAT2 2.15
#   MaxBin2 2.2.7
#   CONCOCT 1.1.0
#
# Project adaptations:
#   - Input/output paths
#   - THREADS=1 (3 CPU cores available)
#   - Logging, version record and file checks
#
# Tools run sequentially.
# ============================================================

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$PROJECT_ROOT"

SAMPLE="ERR14838507"
THREADS=1

# Input files
CONTIGS="assemblies/subsampled_2GB_metaflye/assembly.fasta"
BAM="assembly_mapping/long_read/${SAMPLE}_lr.bam"
DEPTH="assembly_mapping/long_read/${SAMPLE}.fa.depth.txt"

# Output directories
OUTDIR="binning/long_read"
METABAT_DIR="${OUTDIR}/metabat"
MAXBIN_DIR="${OUTDIR}/maxbin"
CONCOCT_DIR="${OUTDIR}/concoct"
CONCOCT_BINS="${CONCOCT_DIR}/concoct_bins"

# Log and version record
LOG="logs/48_long_read_binning.log"
VERSION_FILE="${OUTDIR}/48_long_read_binning_versions.txt"

mkdir -p logs "$METABAT_DIR" "$MAXBIN_DIR" "$CONCOCT_DIR"

# Save terminal output and errors in log
exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "LONG-READ BINNING STARTED"
echo "Date: $(date)"
echo "Sample: $SAMPLE"
echo "Threads per tool: $THREADS"
echo "============================================================"

# STEP 1: Check input files
echo
echo "STEP 1: Checking input files"

for FILE in "$CONTIGS" "$BAM" "$DEPTH"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Input file missing or empty: $FILE"
        exit 1
    fi
    ls -lh "$FILE"
done

# STEP 2: Check required software
echo
echo "STEP 2: Checking required tools"

for TOOL in \
    metabat2 \
    run_MaxBin.pl \
    cut_up_fasta.py \
    concoct_coverage_table.py \
    concoct \
    merge_cutup_clustering.py \
    extract_fasta_bins.py
do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: Required tool not found: $TOOL"
        exit 1
    fi
    echo "$TOOL: $(command -v "$TOOL")"
done

# STEP 3: Prevent accidental overwrite
echo
echo "STEP 3: Checking output directories"

for DIR in "$METABAT_DIR" "$MAXBIN_DIR" "$CONCOCT_DIR"; do
    EXISTING_FILE="$(find "$DIR" -mindepth 1 -print -quit)"
    if [[ -n "$EXISTING_FILE" ]]; then
        echo "ERROR: Output directory is not empty: $DIR"
        echo "Existing item: $EXISTING_FILE"
        echo "Stopping to avoid overwriting previous results."
        exit 1
    fi
done

# STEP 4: Record installed tool versions
echo
echo "STEP 4: Recording software versions"

{
    echo "Project: D02_T2_pilot"
    echo "Script: 48_long_read_binning.sh"
    echo "Sample: $SAMPLE"
    echo "Date: $(date)"
    echo
    echo "Conda environment:"
    echo "${CONDA_DEFAULT_ENV:-not_recorded}"
    echo
    echo "Installed package versions:"
    if command -v conda >/dev/null 2>&1; then
        conda list | grep -Ei '^(metabat2|maxbin2|concoct|das_tool)[[:space:]]' || true
    else
        echo "Conda command not available"
    fi
} > "$VERSION_FILE"

cat "$VERSION_FILE"

# STEP 5: MetaBAT2 binning
echo
echo "STEP 5: Running MetaBAT2"

metabat2 \
    --seed 1 \
    -t "$THREADS" \
    --unbinned \
    --inFile "$CONTIGS" \
    --outFile "${METABAT_DIR}/metabat_bins" \
    --abdFile "$DEPTH"

# STEP 6: MaxBin2 binning
echo
echo "STEP 6: Preparing abundance file for MaxBin2"

cut -f 1,4 "$DEPTH" | tail -n +2 > "${MAXBIN_DIR}/abundance.txt"

if [[ ! -s "${MAXBIN_DIR}/abundance.txt" ]]; then
    echo "ERROR: MaxBin2 abundance file is missing or empty."
    exit 1
fi

echo "Running MaxBin2"

run_MaxBin.pl \
    -contig "$CONTIGS" \
    -out "${MAXBIN_DIR}/maxbin" \
    -abund "${MAXBIN_DIR}/abundance.txt" \
    -thread "$THREADS"

# STEP 7: CONCOCT binning
echo
echo "STEP 7: Running CONCOCT"

mkdir -p "$CONCOCT_BINS"

(
    cd "$CONCOCT_DIR"

    cut_up_fasta.py \
        "$PROJECT_ROOT/$CONTIGS" \
        -c 10000 \
        -o 0 \
        --merge_last \
        -b contigs.bed > contigs_10K.fa

    concoct_coverage_table.py \
        contigs.bed \
        "$PROJECT_ROOT/$BAM" > coverage_table.tsv

    concoct \
        --composition_file contigs_10K.fa \
        --coverage_file coverage_table.tsv \
        -b concoct_output \
        --threads "$THREADS"

    merge_cutup_clustering.py \
        concoct_output_clustering_gt1000.csv > clustering_merged.csv

    extract_fasta_bins.py \
        "$PROJECT_ROOT/$CONTIGS" \
        clustering_merged.csv \
        --output_path concoct_bins/
)

# STEP 8: Verify generated outputs
echo
echo "STEP 8: Verifying binning outputs"

# MetaBAT2: require at least one numbered, non-empty bin
METABAT_BIN="$(find "$METABAT_DIR" -regextype posix-extended \
    -maxdepth 1 -type f \
    -regex '.*/metabat_bins\.[0-9]+\.fa' \
    -size +0c -print -quit)"

if [[ -z "$METABAT_BIN" ]]; then
    echo "ERROR: No numbered MetaBAT2 bin FASTA files found."
    exit 1
fi
echo "MetaBAT2 bin example: $METABAT_BIN"

# MaxBin2: require at least one non-empty bin
MAXBIN_BIN="$(find "$MAXBIN_DIR" -maxdepth 1 -type f \
    -name 'maxbin.[0-9][0-9][0-9].fasta' \
    -size +0c -print -quit)"

if [[ -z "$MAXBIN_BIN" ]]; then
    echo "ERROR: No MaxBin2 bin FASTA files found."
    exit 1
fi
echo "MaxBin2 bin example: $MAXBIN_BIN"

# CONCOCT: require at least one non-empty bin
CONCOCT_BIN="$(find "$CONCOCT_BINS" -maxdepth 1 -type f \
    -name '*.fa' -size +0c -print -quit)"

if [[ -z "$CONCOCT_BIN" ]]; then
    echo "ERROR: No CONCOCT bin FASTA files found."
    exit 1
fi
echo "CONCOCT bin example: $CONCOCT_BIN"

# Check important CONCOCT intermediate files
for FILE in \
    "${CONCOCT_DIR}/contigs_10K.fa" \
    "${CONCOCT_DIR}/contigs.bed" \
    "${CONCOCT_DIR}/coverage_table.tsv" \
    "${CONCOCT_DIR}/concoct_output_clustering_gt1000.csv" \
    "${CONCOCT_DIR}/clustering_merged.csv"
do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Expected CONCOCT intermediate file missing or empty: $FILE"
        exit 1
    fi
    ls -lh "$FILE"
done

echo
echo "============================================================"
echo "LONG-READ BINNING COMPLETED"
echo "MetaBAT2 output: $METABAT_DIR"
echo "MaxBin2 output: $MAXBIN_DIR"
echo "CONCOCT output: $CONCOCT_DIR"
echo "Version record: $VERSION_FILE"
echo "Log: $LOG"
echo "============================================================"

