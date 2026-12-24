#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 57_prepare_long_read_checkm_input.sh
# Purpose: Prepare 39 Long-read DAS Tool MAGs for CheckM
# CheckM: Not executed in this script
# ============================================================

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

SOURCE_DIR="$PROJECT_ROOT/binning/long_read/dastool/long_read_dastool_DASTool_bins"
INPUT_DIR="$PROJECT_ROOT/binning/long_read/checkm_input"
LOG_DIR="$PROJECT_ROOT/logs"
LOG_FILE="$LOG_DIR/57_prepare_long_read_checkm_input.log"

EXPECTED_BINS=39

mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================================"
echo "LONG-READ CHECKM INPUT PREPARATION"
echo "Start: $(date)"
echo "============================================================"

# STEP 1: Verify source directory
if [[ ! -d "$SOURCE_DIR" ]]; then
    echo "ERROR: DAS Tool bin directory not found."
    exit 1
fi

# STEP 2: Collect refined MAG FASTA files
mapfile -d '' BIN_FILES < <(
    find "$SOURCE_DIR" -maxdepth 1 -type f \
        -name '*.fa' ! -name 'unbinned.fa' -print0
)

BIN_COUNT="${#BIN_FILES[@]}"

echo "Source directory: $SOURCE_DIR"
echo "Refined MAG FASTAs: $BIN_COUNT"

if [[ "$BIN_COUNT" -ne "$EXPECTED_BINS" ]]; then
    echo "ERROR: Expected $EXPECTED_BINS MAGs; found $BIN_COUNT."
    exit 1
fi

# STEP 3: Verify every source FASTA
for bin in "${BIN_FILES[@]}"; do
    if [[ ! -s "$bin" ]]; then
        echo "ERROR: Missing or empty FASTA: $bin"
        exit 1
    fi
done

# STEP 4: Exclude unbinned FASTA
if [[ -e "$INPUT_DIR/unbinned.fa" ]]; then
    echo "ERROR: unbinned.fa must not be in CheckM input."
    exit 1
fi

# STEP 5: Protect existing input directory
if [[ -e "$INPUT_DIR" ]] && \
   [[ -n "$(find "$INPUT_DIR" -mindepth 1 -print -quit)" ]]; then
    echo "ERROR: Input directory already contains files."
    echo "Inspect before making changes: $INPUT_DIR"
    exit 1
fi

mkdir -p "$INPUT_DIR"

# STEP 6: Create symlinks
for bin in "${BIN_FILES[@]}"; do
    ln -s "$bin" "$INPUT_DIR/$(basename "$bin")"
done

# STEP 7: Verify symlinks
mapfile -d '' LINKS < <(
    find "$INPUT_DIR" -maxdepth 1 -type l -name '*.fa' -print0
)

LINK_COUNT="${#LINKS[@]}"

if [[ "$LINK_COUNT" -ne "$EXPECTED_BINS" ]]; then
    echo "ERROR: Expected $EXPECTED_BINS symlinks; found $LINK_COUNT."
    exit 1
fi

for link in "${LINKS[@]}"; do
    if [[ ! -s "$link" ]]; then
        echo "ERROR: Broken or empty symlink: $link"
        exit 1
    fi
done

echo ""
echo "STEP 8: Final verification"
echo "Input directory: $INPUT_DIR"
echo "Valid MAG symlinks: $LINK_COUNT"
echo "Unbinned FASTA: Excluded"
echo "Original DAS Tool files: Untouched"
echo "CheckM: NOT RUN"

echo ""
ls -lh "$INPUT_DIR"

echo ""
echo "LONG-READ CHECKM INPUT PREPARATION COMPLETED"
echo "End: $(date)"
echo "Log: $LOG_FILE"
echo "============================================================"
