
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 54_short_read_checkm_47_reduced.sh
# Purpose: CheckM quality assessment of 47 short-read MAGs
# CheckM: 1.2.2
# Mode: Reduced reference tree
# Environment: das-tool-env
# Threads: 1
# ============================================================

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

BIN_DIR="$PROJECT_ROOT/binning/short_read/checkm_input"
OUTPUT_DIR="$PROJECT_ROOT/binning/short_read/checkm_reduced"

REPORT="$OUTPUT_DIR/short_read_checkm_reduced.tsv"

LOG_DIR="$PROJECT_ROOT/logs"
LOG_FILE="$LOG_DIR/54_short_read_checkm_47_reduced.log"
VERSION_FILE="$LOG_DIR/54_short_read_checkm_47_reduced_versions.txt"
TIME_FILE="$LOG_DIR/54_short_read_checkm_47_reduced_time.txt"

THREADS=1
EXPECTED_BINS=47

mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "SHORT-READ CHECKM: 47 MAGs, REDUCED TREE"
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

CHECKM_VERSION="$(conda list | awk '$1=="checkm-genome" {print $2; exit}')"

if [[ "$CHECKM_VERSION" != "1.2.2" ]]; then
    echo "ERROR: Expected CheckM 1.2.2; found ${CHECKM_VERSION:-unknown}."
    exit 1
fi

# STEP 3: Verify CheckM reference database
if [[ -z "${CHECKM_DATA_PATH:-}" ]]; then
    echo "ERROR: CHECKM_DATA_PATH is not set."
    exit 1
fi

if [[ ! -s "$CHECKM_DATA_PATH/hmms/phylo.hmm" ]]; then
    echo "ERROR: CheckM reference database not found."
    exit 1
fi

# STEP 4: Verify input directory and MAG symlinks
if [[ ! -d "$BIN_DIR" ]]; then
    echo "ERROR: Input directory not found: $BIN_DIR"
    exit 1
fi

mapfile -d '' BIN_FILES < <(
    find "$BIN_DIR" -maxdepth 1 -type l -name '*.fa' -print0
)

BIN_COUNT="${#BIN_FILES[@]}"

echo "Input directory: $BIN_DIR"
echo "MAG symlinks found: $BIN_COUNT"

if [[ "$BIN_COUNT" -ne "$EXPECTED_BINS" ]]; then
    echo "ERROR: Expected $EXPECTED_BINS MAGs; found $BIN_COUNT."
    exit 1
fi

for bin in "${BIN_FILES[@]}"; do
    if [[ ! -s "$bin" ]]; then
        echo "ERROR: Missing, broken or empty MAG: $bin"
        exit 1
    fi
done

if [[ -e "$BIN_DIR/unbinned.fa" ]]; then
    echo "ERROR: unbinned.fa must not be included in CheckM input."
    exit 1
fi

# STEP 5: Protect existing results
if [[ -e "$OUTPUT_DIR" ]] && \
   [[ -n "$(find "$OUTPUT_DIR" -mindepth 1 -print -quit)" ]]; then
    echo "ERROR: Output directory already contains files:"
    echo "$OUTPUT_DIR"
    echo "Inspect existing results before running again."
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# STEP 6: Record software, settings and input information
{
    echo "Project: D02_T2_pilot"
    echo "Script: 54_short_read_checkm_47_reduced.sh"
    echo "Date: $(date)"
    echo "Conda environment: $CONDA_DEFAULT_ENV"
    echo "CheckM version: $CHECKM_VERSION"
    echo "CheckM data path: $CHECKM_DATA_PATH"
    echo "CheckM mode: Reduced tree (--reduced_tree)"
    echo "Threads: $THREADS"
    echo "Input directory: $BIN_DIR"
    echo "Input MAG count: $BIN_COUNT"
    echo "Output directory: $OUTPUT_DIR"
    echo "Report: $REPORT"
    echo "Unbinned FASTA: Excluded"
    echo "Marker plots: Not included"
    echo ""
    echo "CheckM command:"
    echo "checkm lineage_wf -r -t $THREADS -x fa --tab_table -f $REPORT $BIN_DIR $OUTPUT_DIR"
} > "$VERSION_FILE"

echo ""
echo "STEP 7: Running CheckM lineage_wf with reduced tree"
echo "MAGs: $BIN_COUNT"
echo "Threads: $THREADS"
echo "Output: $OUTPUT_DIR"

# STEP 8: Run CheckM and record resource usage
/usr/bin/time -v -o "$TIME_FILE" \
    checkm lineage_wf \
        --reduced_tree \
        -t "$THREADS" \
        -x fa \
        --tab_table \
        -f "$REPORT" \
        "$BIN_DIR" \
        "$OUTPUT_DIR"

# STEP 9: Verify final report
if [[ ! -s "$REPORT" ]]; then
    echo "ERROR: CheckM report missing or empty."
    exit 1
fi

echo ""
echo "CheckM report generated:"
ls -lh "$REPORT"

echo ""
echo "CheckM report MAG rows:"
awk 'END {print NR-1}' "$REPORT"

echo ""
echo "============================================================"
echo "SHORT-READ CHECKM REDUCED-TREE COMPLETED"
echo "MAGs processed: $BIN_COUNT"
echo "Report: $REPORT"
echo "Version record: $VERSION_FILE"
echo "Log: $LOG_FILE"
echo "Resource record: $TIME_FILE"
echo "End time: $(date)"
echo "============================================================"

