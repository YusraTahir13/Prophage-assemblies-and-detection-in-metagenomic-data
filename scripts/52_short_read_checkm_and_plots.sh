
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 52_short_read_checkm_and_plots.sh
# Purpose:
#   1. CheckM lineage-specific quality assessment
#   2. Generate individual marker-position PNG plots
#
# Environment: das-tool-env
# CheckM version: 1.2.2
# Threads: 1
# ============================================================

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

BIN_DIR="$PROJECT_ROOT/binning/short_read/dastool/short_read_dastool_DASTool_bins"

OUTPUT_DIR="$PROJECT_ROOT/binning/short_read/checkm"
REPORT="$OUTPUT_DIR/short_read_checkm.tsv"
PLOT_DIR="$OUTPUT_DIR/marker_plots"

LOG_DIR="$PROJECT_ROOT/logs"
LOG_FILE="$LOG_DIR/52_short_read_checkm_and_plots.log"
VERSION_FILE="$LOG_DIR/52_short_read_checkm_and_plots_versions.txt"

THREADS=1

mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "SHORT-READ CHECKM ANALYSIS AND MARKER PLOTS"
echo "Start time: $(date)"
echo "============================================================"

# STEP 1: Check Conda environment
if [[ "${CONDA_DEFAULT_ENV:-}" != "das-tool-env" ]]; then
    echo "ERROR: Activate das-tool-env first."
    exit 1
fi

# STEP 2: Check CheckM installation and version
if ! command -v checkm >/dev/null 2>&1; then
    echo "ERROR: CheckM command not found."
    exit 1
fi

CHECKM_VERSION=$(conda list | awk '$1=="checkm-genome" {print $2; exit}')

if [[ "$CHECKM_VERSION" != "1.2.2" ]]; then
    echo "ERROR: Expected CheckM 1.2.2; found ${CHECKM_VERSION:-unknown}."
    exit 1
fi

# Verify marker_plot command is available
if ! checkm marker_plot -h >/dev/null 2>&1; then
    echo "ERROR: CheckM marker_plot command is unavailable."
    exit 1
fi

# STEP 3: Check CheckM database
if [[ -z "${CHECKM_DATA_PATH:-}" ]]; then
    echo "ERROR: CHECKM_DATA_PATH is not set."
    exit 1
fi

if [[ ! -s "$CHECKM_DATA_PATH/hmms/phylo.hmm" ]]; then
    echo "ERROR: CheckM reference database not found."
    exit 1
fi

# STEP 4: Check input bins
if [[ ! -d "$BIN_DIR" ]]; then
    echo "ERROR: Input bin directory not found: $BIN_DIR"
    exit 1
fi

BIN_COUNT=$(find "$BIN_DIR" -maxdepth 1 -type f \
    -name '*.fa' ! -name 'unbinned.fa' -size +0c | wc -l)

echo "Input bin directory: $BIN_DIR"
echo "Non-empty final bin FASTA files: $BIN_COUNT"

if [[ "$BIN_COUNT" -ne 47 ]]; then
    echo "ERROR: Expected 47 bins; found $BIN_COUNT."
    exit 1
fi

# STEP 5: Prevent accidental overwrite
if [[ -d "$OUTPUT_DIR" ]] && \
   [[ -n "$(find "$OUTPUT_DIR" -mindepth 1 -print -quit)" ]]; then
    echo "ERROR: Output directory already contains files:"
    echo "$OUTPUT_DIR"
    echo "Inspect existing results before running again."
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

# STEP 6: Record versions and input information
{
    echo "Project: D02_T2_pilot"
    echo "Script: 52_short_read_checkm_and_plots.sh"
    echo "Date: $(date)"
    echo "Conda environment: $CONDA_DEFAULT_ENV"
    echo "CheckM version: $CHECKM_VERSION"
    echo "CheckM database: $CHECKM_DATA_PATH"
    echo "Threads: $THREADS"
    echo "Input bins: $BIN_DIR"
    echo "Input bin count: $BIN_COUNT"
    echo "Output directory: $OUTPUT_DIR"
    echo "Report: $REPORT"
    echo "Plot directory: $PLOT_DIR"
} > "$VERSION_FILE"

# STEP 7: CheckM lineage-specific quality assessment
echo ""
echo "STEP 7: Running CheckM lineage_wf"

checkm lineage_wf \
    -t "$THREADS" \
    -x fa \
    --tab_table \
    -f "$REPORT" \
    "$BIN_DIR" \
    "$OUTPUT_DIR"

# STEP 8: Verify CheckM report
if [[ ! -s "$REPORT" ]]; then
    echo "ERROR: CheckM TSV report missing or empty."
    exit 1
fi

echo ""
echo "CheckM report generated:"
ls -lh "$REPORT"

# STEP 9: Generate marker-position plots
echo ""
echo "STEP 9: Running CheckM marker_plot"

mkdir -p "$PLOT_DIR"

checkm marker_plot \
    "$OUTPUT_DIR" \
    "$BIN_DIR" \
    "$PLOT_DIR" \
    -x fa \
    --image_type png \
    --dpi 300

# STEP 10: Verify generated plots
PLOT_COUNT=$(find "$PLOT_DIR" -type f -name '*.png' | wc -l)

echo ""
echo "Marker-position PNG files generated: $PLOT_COUNT"

if [[ "$PLOT_COUNT" -eq 0 ]]; then
    echo "WARNING: No PNG plots generated."
    echo "CheckM report is available; inspect marker_plot output."
else
    find "$PLOT_DIR" -type f -name '*.png' \
        -printf '%p\t%s bytes\n' | sort
fi

# STEP 11: Final output summary
echo ""
echo "CheckM output files:"
find "$OUTPUT_DIR" -maxdepth 2 -type f \
    -printf '%p\t%s bytes\n' | sort | head -50

echo ""
echo "============================================================"
echo "SHORT-READ CHECKM ANALYSIS FINISHED"
echo "Report: $REPORT"
echo "Marker plots: $PLOT_DIR"
echo "Version record: $VERSION_FILE"
echo "Log: $LOG_FILE"
echo "End time: $(date)"
echo "============================================================"
