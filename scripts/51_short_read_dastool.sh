
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 51_short_read_dastool.sh
# Project: D02_T2_pilot
# Purpose: Consolidate MetaBAT2, MaxBin2 and CONCOCT bins
# DAS Tool version: 1.1.6
# Threads: 1 (adapted for available CPU resources)
# ============================================================

PROJECT_ROOT="$(pwd)"
THREADS=1

# Input assembly
ASSEMBLY="${PROJECT_ROOT}/assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa"

# Input contig-to-bin TSV files
METABAT_TSV="${PROJECT_ROOT}/bins/short_read/metabat.tsv"
MAXBIN_TSV="${PROJECT_ROOT}/bins/short_read/maxbin.tsv"
CONCOCT_TSV="${PROJECT_ROOT}/bins/short_read/concoct.tsv"

# Output locations
OUTPUT_DIR="${PROJECT_ROOT}/binning/short_read/dastool"
OUTPUT_BASE="${OUTPUT_DIR}/short_read_dastool"

LOG_DIR="${PROJECT_ROOT}/logs"
LOG="${LOG_DIR}/51_short_read_dastool.log"
VERSION_FILE="${LOG_DIR}/51_short_read_dastool_versions.txt"

mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG") 2>&1

trap 'status=$?; echo "ERROR: Script stopped at line $LINENO (exit status $status)."; echo "Check log: $LOG"; exit "$status"' ERR

echo "============================================================"
echo "SHORT-READ DAS TOOL CONSOLIDATION"
echo "Project: D02_T2_pilot"
echo "Start time: $(date)"
echo "============================================================"

# STEP 1: Check required software.
echo "STEP 1: Checking software"

for TOOL in DAS_Tool diamond prodigal; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: Required software not found: $TOOL"
        echo "Please activate das-tool-env."
        exit 1
    fi
done

echo "DAS Tool:"
DAS_Tool --version

echo "DIAMOND:"
diamond version

echo "Prodigal:"
prodigal -v 2>&1 || true

# STEP 2: Check input files.
echo "STEP 2: Checking input files"

for FILE in \
    "$ASSEMBLY" \
    "$METABAT_TSV" \
    "$MAXBIN_TSV" \
    "$CONCOCT_TSV"
do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing or empty input: $FILE"
        exit 1
    fi
    ls -lh "$FILE"
done

# STEP 3: Validate TSV structure.
echo "STEP 3: Validating TSV files"

for FILE in "$METABAT_TSV" "$MAXBIN_TSV" "$CONCOCT_TSV"; do
    if ! awk -F '\t' \
        'NF != 2 || $1 == "" || $2 == "" {exit 1}' "$FILE"; then
        echo "ERROR: Invalid TSV format: $FILE"
        exit 1
    fi
done

echo "All three TSV files passed format validation."

# STEP 4: Prevent accidental overwrite.
echo "STEP 4: Checking output directory"

if [[ -d "$OUTPUT_DIR" ]] &&
   [[ -n "$(find "$OUTPUT_DIR" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
    echo "ERROR: Output directory already contains files:"
    echo "$OUTPUT_DIR"
    echo "Existing outputs will not be overwritten."
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# STEP 5: Record software versions and input information.
echo "STEP 5: Recording software versions"

{
    echo "Project: D02_T2_pilot"
    echo "Script: 51_short_read_dastool.sh"
    echo "Date: $(date)"
    echo
    echo "DAS Tool:"
    DAS_Tool --version 2>&1
    echo
    echo "DIAMOND:"
    diamond version 2>&1
    echo
    echo "Prodigal:"
    prodigal -v 2>&1 || true
    echo
    echo "Threads: $THREADS"
    echo "Assembly: $ASSEMBLY"
    echo "MetaBAT2 TSV: $METABAT_TSV"
    echo "MaxBin2 TSV: $MAXBIN_TSV"
    echo "CONCOCT TSV: $CONCOCT_TSV"
} > "$VERSION_FILE"

# STEP 6: Run DAS Tool consolidation.
# Command pattern follows Bhattlab Nextflow workflow.
# Paths and thread allocation are adapted for this project.

echo "STEP 6: Running DAS Tool"

echo "Input methods: MetaBAT2, MaxBin2, CONCOCT"
echo "Search engine: DIAMOND"
echo "Threads: $THREADS"

DAS_Tool \
    -i "${METABAT_TSV},${MAXBIN_TSV},${CONCOCT_TSV}" \
    -l metabat,maxbin,concoct \
    -c "$ASSEMBLY" \
    -o "$OUTPUT_BASE" \
    --search_engine=diamond \
    --threads="$THREADS" \
    --write_bins \
    --write_unbinned

# STEP 7: Verify generated outputs.
echo "STEP 7: Checking DAS Tool outputs"

OUTPUT_COUNT="$(find "$OUTPUT_DIR" \
    -type f \
    ! -name "$(basename "$VERSION_FILE")" \
    -size +0c | wc -l)"

if [[ "$OUTPUT_COUNT" -eq 0 ]]; then
    echo "ERROR: No non-empty DAS Tool output files found."
    exit 1
fi

echo "Non-empty DAS Tool output files: $OUTPUT_COUNT"

find "$OUTPUT_DIR" -type f -printf '%p\t%s bytes\n' | sort

echo "============================================================"
echo "SHORT-READ DAS TOOL COMPLETED"
echo "Output directory: $OUTPUT_DIR"
echo "Version record: $VERSION_FILE"
echo "Log file: $LOG"
echo "End time: $(date)"
echo "============================================================"

