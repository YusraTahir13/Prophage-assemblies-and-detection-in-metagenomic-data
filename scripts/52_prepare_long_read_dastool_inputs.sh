
#!/usr/bin/env bash

set -Eeuo pipefail

# ============================================================
# Script: 52_prepare_long_read_dastool_inputs.sh
# Project: D02_T2_pilot
# Sample: ERR14838507
# Purpose: Prepare filtered long-read DAS Tool input bins
# ============================================================

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

LOG_DIR="${PROJECT_ROOT}/logs"
OUTPUT_DIR="${PROJECT_ROOT}/bins/long_read"
LOG="${LOG_DIR}/52_prepare_long_read_dastool_inputs.log"

METABAT_SOURCE="${PROJECT_ROOT}/binning/long_read/metabat"
MAXBIN_SOURCE="${PROJECT_ROOT}/binning/long_read/maxbin"
CONCOCT_SOURCE="${PROJECT_ROOT}/binning/long_read/concoct/concoct_bins"

METABAT_DEST="${OUTPUT_DIR}/metabat_input"
MAXBIN_DEST="${OUTPUT_DIR}/maxbin_input"
CONCOCT_DEST="${OUTPUT_DIR}/concoct_input"

mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG") 2>&1

trap 'status=$?; echo "ERROR: Script stopped at line $LINENO (exit status $status)."; echo "Check log: $LOG"; exit "$status"' ERR

echo "============================================================"
echo "Long-read DAS Tool input preparation"
echo "Project: D02_T2_pilot"
echo "Sample: ERR14838507"
echo "Start time: $(date)"
echo "============================================================"

# STEP 1: Verify source directories.

for DIR in "$METABAT_SOURCE" "$MAXBIN_SOURCE" "$CONCOCT_SOURCE"; do
    if [[ ! -d "$DIR" ]]; then
        echo "ERROR: Source directory missing: $DIR"
        exit 1
    fi
done

# STEP 2: Count and validate source FASTA bins BEFORE creating links.

METABAT_COUNT=0
MAXBIN_COUNT=0
CONCOCT_COUNT=0

echo
echo "STEP 1: Validating MetaBAT2 source bins"

for FILE in "$METABAT_SOURCE"/metabat_bins.*.fa; do
    [[ -f "$FILE" ]] || continue
    BASENAME="$(basename "$FILE")"

    if [[ "$BASENAME" =~ ^metabat_bins\.[0-9]+\.fa$ ]]; then
        [[ -s "$FILE" ]] || {
            echo "ERROR: Empty MetaBAT2 bin: $FILE"
            exit 1
        }
        ((METABAT_COUNT+=1))
    fi
done

echo "MetaBAT2 numbered bins: $METABAT_COUNT"

echo
echo "STEP 2: Validating MaxBin2 source bins"

for FILE in "$MAXBIN_SOURCE"/maxbin.*.fasta; do
    [[ -f "$FILE" ]] || continue
    BASENAME="$(basename "$FILE")"

    if [[ "$BASENAME" =~ ^maxbin\.[0-9]+\.fasta$ ]]; then
        [[ -s "$FILE" ]] || {
            echo "ERROR: Empty MaxBin2 bin: $FILE"
            exit 1
        }
        ((MAXBIN_COUNT+=1))
    fi
done

echo "MaxBin2 numbered bins: $MAXBIN_COUNT"

echo
echo "STEP 3: Validating CONCOCT source bins"

for FILE in "$CONCOCT_SOURCE"/*.fa; do
    [[ -f "$FILE" ]] || continue
    BASENAME="$(basename "$FILE")"

    if [[ "$BASENAME" =~ ^[0-9]+\.fa$ ]]; then
        [[ -s "$FILE" ]] || {
            echo "ERROR: Empty CONCOCT bin: $FILE"
            exit 1
        }
        ((CONCOCT_COUNT+=1))
    fi
done

echo "CONCOCT numbered bins: $CONCOCT_COUNT"

# STEP 3: Confirm expected source counts.

echo
echo "STEP 4: Checking expected bin counts"

if [[ "$METABAT_COUNT" -ne 98 ||
      "$MAXBIN_COUNT" -ne 28 ||
      "$CONCOCT_COUNT" -ne 76 ]]; then
    echo "ERROR: Source bin counts do not match expected values."
    echo "Expected: MetaBAT2=98, MaxBin2=28, CONCOCT=76"
    echo "No symlinks have been created."
    exit 1
fi

echo "All three source counts verified."

# STEP 4: Check destination folders before making changes.

for DIR in "$METABAT_DEST" "$MAXBIN_DEST" "$CONCOCT_DEST"; do
    if [[ -d "$DIR" ]] && [[ -n "$(find "$DIR" -mindepth 1 -print -quit)" ]]; then
        echo "ERROR: Destination is not empty: $DIR"
        echo "No existing files will be overwritten."
        exit 1
    fi
done

# STEP 5: Create destination folders.

echo
echo "STEP 5: Creating Long-read input directories"

mkdir -p "$METABAT_DEST" "$MAXBIN_DEST" "$CONCOCT_DEST"

# STEP 6: Create MetaBAT2 symlinks.

echo
echo "STEP 6: Creating MetaBAT2 symlinks"

for FILE in "$METABAT_SOURCE"/metabat_bins.*.fa; do
    [[ -f "$FILE" ]] || continue
    BASENAME="$(basename "$FILE")"

    if [[ "$BASENAME" =~ ^metabat_bins\.[0-9]+\.fa$ ]]; then
        ln -s "$(realpath "$FILE")" "$METABAT_DEST/$BASENAME"
    fi
done

# STEP 7: Create MaxBin2 symlinks.

echo
echo "STEP 7: Creating MaxBin2 symlinks"

for FILE in "$MAXBIN_SOURCE"/maxbin.*.fasta; do
    [[ -f "$FILE" ]] || continue
    BASENAME="$(basename "$FILE")"

    if [[ "$BASENAME" =~ ^maxbin\.[0-9]+\.fasta$ ]]; then
        ln -s "$(realpath "$FILE")" "$MAXBIN_DEST/$BASENAME"
    fi
done

# STEP 8: Create CONCOCT symlinks.

echo
echo "STEP 8: Creating CONCOCT symlinks"

for FILE in "$CONCOCT_SOURCE"/*.fa; do
    [[ -f "$FILE" ]] || continue
    BASENAME="$(basename "$FILE")"

    if [[ "$BASENAME" =~ ^[0-9]+\.fa$ ]]; then
        ln -s "$(realpath "$FILE")" "$CONCOCT_DEST/$BASENAME"
    fi
done

# STEP 9: Verify every symlink and its target.

echo
echo "STEP 9: Verifying symlinks"

for DIR in "$METABAT_DEST" "$MAXBIN_DEST" "$CONCOCT_DEST"; do
    while IFS= read -r -d '' LINK; do
        if [[ ! -L "$LINK" || ! -s "$LINK" ]]; then
            echo "ERROR: Invalid or broken symlink: $LINK"
            exit 1
        fi
    done < <(find "$DIR" -maxdepth 1 -type l -print0)
done

# STEP 10: Verify final symlink counts.

FINAL_METABAT=$(find "$METABAT_DEST" -maxdepth 1 -type l | wc -l)
FINAL_MAXBIN=$(find "$MAXBIN_DEST" -maxdepth 1 -type l | wc -l)
FINAL_CONCOCT=$(find "$CONCOCT_DEST" -maxdepth 1 -type l | wc -l)

if [[ "$FINAL_METABAT" -ne 98 ||
      "$FINAL_MAXBIN" -ne 28 ||
      "$FINAL_CONCOCT" -ne 76 ]]; then
    echo "ERROR: Final symlink count verification failed."
    exit 1
fi

TOTAL=$((FINAL_METABAT + FINAL_MAXBIN + FINAL_CONCOCT))

echo
echo "============================================================"
echo "LONG-READ DAS TOOL INPUT PREPARATION COMPLETED"
echo "MetaBAT2 symlinks: $FINAL_METABAT"
echo "MaxBin2 symlinks:  $FINAL_MAXBIN"
echo "CONCOCT symlinks:  $FINAL_CONCOCT"
echo "Total symlinks:    $TOTAL"
echo "Input directory:   $OUTPUT_DIR"
echo "Log file:          $LOG"
echo "End time:          $(date)"
echo "============================================================"

