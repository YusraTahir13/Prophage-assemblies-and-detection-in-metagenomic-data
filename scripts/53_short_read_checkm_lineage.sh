#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 53_short_read_checkm_lineage.sh
# Purpose: CheckM lineage-specific MAG quality assessment
# Environment: das-tool-env
# CheckM version: 1.2.2
# Threads: 1
# Input: 47 final short-read MAGs
# ============================================================

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

BIN_DIR="$PROJECT_ROOT/binning/short_read/checkm_input"
OUTPUT_DIR="$PROJECT_ROOT/binning/short_read/checkm_lineage"
REPORT="$OUTPUT_DIR/short_read_checkm.tsv"

LOG_DIR="$PROJECT_ROOT/logs"
LOG_FILE="$LOG_DIR/53_short_read_checkm_lineage.log"
VERSION_FILE="$LOG_DIR/53_short_read_checkm_lineage_versions.txt"

THREADS=1

mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "SHORT-READ CHECKM LINEAGE ANALYSIS"
echo "Start time: $(date)"
echo "============================================================"

# STEP 1: Verify Conda environment
if [[ "${CONDA_DEFAULT_ENV:-}" != "das-tool-env" ]]; then
    echo "ERROR: Activate das-tool-env first."
    exit 1
fi

# STEP 2: Verify CheckM installation and version
if ! command -v checkm >/dev/null 2>&1; then
    echo "ERROR: CheckM command not found."
    exit 1
fi

CHECKM_VERSION=$(conda list | awk '$1=="checkm-genome" {print $2; exit}')

if [[ "$CHECKM_VERSION" != "1.2.2" ]]; then
    echo "ERROR: Expected CheckM 1.2.2; found ${CHECKM_VERSION:-unknown}."
    exit 1
fi

# STEP 3: Verify CheckM database
if [[ -z "${CHECKM_DATA_PATH:-}" ]]; then
    echo "ERROR: CHECKM_DATA_PATH is not set."
    exit 1
fi

if [[ ! -s "$CHECKM_DATA_PATH/hmms/phylo.hmm" ]]; then
    echo "ERROR: CheckM reference database not found."
    exit 1
fi

# STEP 4: Verify the 47 MAG input symlinks
if [[ ! -d "$BIN_DIR" ]]; then
    echo "ERROR: CheckM input directory not found."
    exit 1
fi

mapfile -d '' BIN_FILES < <(
    find "$BIN_DIR" -maxdepth 1 -type l -name '*.fa' -print0
)

BIN_COUNT="${#BIN_FILES[@]}"

echo "Input directory: $BIN_DIR"
echo "MAG symlinks found: $BIN_COUNT"

if [[ "$BIN_COUNT" -ne 47 ]]; then
    echo "ERROR: Expected 47 MAGs; found $BIN_COUNT."
    exit 1
fi

for bin in "${BIN_FILES[@]}"; do
    if [[ ! -s "$bin" ]]; then
        echo "ERROR: Missing, broken or empty MAG: $bin"
        exit 1
    fi
done

if [[ -e "$BIN_DIR/unbinned.fa" ]]; then
    echo "ERROR: unbinned.fa must not be included."
    exit 1
fi

# STEP 5: Protect previous results and prevent overwrite
if [[ -d "$OUTPUT_DIR" ]] && \
   [[ -n "$(find "$OUTPUT_DIR" -mindepth 1 -print -quit)" ]]; then
    echo "ERROR: Output directory already contains files."
    echo "Inspect existing results before running again."
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# STEP 6: Record versions and input information
{
    echo "Project: D02_T2_pilot"
    echo "Script: 53_short_read_checkm_lineage.sh"
    echo "Date: $(date)"
    echo "Conda environment: $CONDA_DEFAULT_ENV"
    echo "CheckM version: $CHECKM_VERSION"
    echo "CheckM database: $CHECKM_DATA_PATH"
    echo "Threads: $THREADS"
    echo "Input directory: $BIN_DIR"
    echo "Input MAG count: $BIN_COUNT"
    echo "Output directory: $OUTPUT_DIR"
    echo "Report: $REPORT"
    echo "Unbinned FASTA: Excluded"
    echo "Marker plots: Not included"
} > "$VERSION_FILE"

# STEP 7: Run CheckM lineage_wf
echo ""
echo "STEP 7: Running CheckM lineage_wf"

checkm lineage_wf \
    -t "$THREADS" \
    -x fa \
    --tab_table \
    -f "$REPORT" \
    "$BIN_DIR" \
    "$OUTPUT_DIR"

# STEP 8: Verify final report
if [[ ! -s "$REPORT" ]]; then
    echo "ERROR: CheckM TSV report missing or empty."
    exit 1
fi

echo ""
echo "CheckM report generated:"
ls -lh "$REPORT"

# STEP 9: Final output summary
echo ""
echo "CheckM output files:"
find "$OUTPUT_DIR" -maxdepth 2 -type f \
    -printf '%p\t%s bytes\n' | sort | head -50

echo ""
echo "============================================================"
echo "SHORT-READ CHECKM LINEAGE ANALYSIS COMPLETED"
echo "MAGs processed: $BIN_COUNT"
echo "Report: $REPORT"
echo "Version record: $VERSION_FILE"
echo "Log: $LOG_FILE"
echo "End time: $(date)"
echo "============================================================"
