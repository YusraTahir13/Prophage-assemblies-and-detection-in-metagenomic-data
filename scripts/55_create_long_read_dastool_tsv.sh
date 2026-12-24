#!/usr/bin/env bash

set -Eeuo pipefail

# ============================================================
# Script: 55_create_long_read_dastool_tsv.sh
# Project: D02_T2_pilot
# Purpose: Generate Long-read DAS Tool contig-to-bin TSV files
# Helper: Fasta_to_Contig2Bin.sh
# ============================================================

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

OUTPUT_DIR="${PROJECT_ROOT}/bins/long_read"
LOG_DIR="${PROJECT_ROOT}/logs"
LOG="${LOG_DIR}/55_create_long_read_dastool_tsv.log"

METABAT_INPUT="${OUTPUT_DIR}/metabat_input"
MAXBIN_INPUT="${OUTPUT_DIR}/maxbin_input"
CONCOCT_INPUT="${OUTPUT_DIR}/concoct_input"

METABAT_TSV="${OUTPUT_DIR}/metabat.tsv"
MAXBIN_TSV="${OUTPUT_DIR}/maxbin.tsv"
CONCOCT_TSV="${OUTPUT_DIR}/concoct.tsv"

mkdir -p "$LOG_DIR"
exec > >(tee -a "$LOG") 2>&1

TEMP_FILES=()

cleanup() {
    for FILE in "${TEMP_FILES[@]}"; do
        [[ -n "$FILE" ]] && rm -f "$FILE"
    done
}

trap cleanup EXIT
trap 'status=$?; echo "ERROR: Script stopped at line $LINENO (exit status $status)."; echo "Check log: $LOG"; exit "$status"' ERR

echo "============================================================"
echo "Long-read DAS Tool TSV generation"
echo "Project: D02_T2_pilot"
echo "Start time: $(date)"
echo "============================================================"

# STEP 1: Verify project directories and helper.

if [[ ! -d "$OUTPUT_DIR" ]]; then
    echo "ERROR: Long-read DAS Tool directory not found."
    exit 1
fi

for DIR in "$METABAT_INPUT" "$MAXBIN_INPUT" "$CONCOCT_INPUT"; do
    if [[ ! -d "$DIR" ]]; then
        echo "ERROR: Input directory missing: $DIR"
        exit 1
    fi
done

if ! command -v Fasta_to_Contig2Bin.sh >/dev/null 2>&1; then
    echo "ERROR: Fasta_to_Contig2Bin.sh not found."
    echo "Activate das-tool-env and try again."
    exit 1
fi

HELPER="$(command -v Fasta_to_Contig2Bin.sh)"

echo "DAS Tool helper: $HELPER"

# STEP 2: Verify input FASTA files and expected counts.

verify_inputs() {
    local DIR="$1"
    local EXT="$2"
    local EXPECTED="$3"
    local COUNT=0

    for FILE in "$DIR"/*."$EXT"; do
        [[ -f "$FILE" ]] || continue

        if [[ -s "$FILE" ]]; then
            ((COUNT+=1))
        else
            echo "ERROR: Empty input FASTA: $FILE"
            return 1
        fi
    done

    if [[ "$COUNT" -eq 0 ]]; then
        echo "ERROR: No .$EXT FASTA files found in $DIR"
        return 1
    fi

    if [[ "$COUNT" -ne "$EXPECTED" ]]; then
        echo "ERROR: Unexpected FASTA count in $DIR"
        echo "Expected: $EXPECTED"
        echo "Found: $COUNT"
        return 1
    fi

    echo "Input FASTA files in $DIR: $COUNT"
}

echo
echo "STEP 1: Checking MetaBAT2 inputs"
verify_inputs "$METABAT_INPUT" "fa" 98

echo
echo "STEP 2: Checking MaxBin2 inputs"
verify_inputs "$MAXBIN_INPUT" "fasta" 28

echo
echo "STEP 3: Checking CONCOCT inputs"
verify_inputs "$CONCOCT_INPUT" "fa" 76

# STEP 3: Prevent overwriting existing TSV files.

for FILE in "$METABAT_TSV" "$MAXBIN_TSV" "$CONCOCT_TSV"; do
    if [[ -e "$FILE" ]]; then
        echo "ERROR: Output already exists: $FILE"
        echo "Existing files will not be overwritten."
        exit 1
    fi
done

# STEP 4: Create temporary output files.

METABAT_TMP="$(mktemp "${OUTPUT_DIR}/.metabat.XXXXXX")"
MAXBIN_TMP="$(mktemp "${OUTPUT_DIR}/.maxbin.XXXXXX")"
CONCOCT_TMP="$(mktemp "${OUTPUT_DIR}/.concoct.XXXXXX")"

TEMP_FILES+=("$METABAT_TMP" "$MAXBIN_TMP" "$CONCOCT_TMP")

# STEP 5: Generate TSV files using DAS Tool helper.

echo
echo "STEP 4: Generating MetaBAT2 TSV"

"$HELPER" -e fa -i "$METABAT_INPUT" > "$METABAT_TMP"

echo
echo "STEP 5: Generating MaxBin2 TSV"

"$HELPER" -e fasta -i "$MAXBIN_INPUT" > "$MAXBIN_TMP"

echo
echo "STEP 6: Generating CONCOCT TSV"

"$HELPER" -e fa -i "$CONCOCT_INPUT" > "$CONCOCT_TMP"

# STEP 6: Validate TSV format and content.

validate_tsv() {
    local FILE="$1"
    local NAME="$2"

    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: $NAME TSV is empty."
        return 1
    fi

    if ! awk -F '\t' 'NF != 2 || $1 == "" || $2 == "" {exit 1}' "$FILE"; then
        echo "ERROR: Invalid TSV format in $NAME."
        return 1
    fi

    local DUPLICATES
    DUPLICATES="$(cut -f1 "$FILE" | sort | uniq -d | wc -l)"

    if [[ "$DUPLICATES" -ne 0 ]]; then
        echo "ERROR: Duplicate contig IDs found in $NAME TSV."
        echo "Duplicate count: $DUPLICATES"
        return 1
    fi

    echo "$NAME TSV validation passed."
    echo "Contig-to-bin mappings: $(wc -l < "$FILE")"
}

echo
echo "STEP 7: Validating generated TSV files"

validate_tsv "$METABAT_TMP" "MetaBAT2"
validate_tsv "$MAXBIN_TMP" "MaxBin2"
validate_tsv "$CONCOCT_TMP" "CONCOCT"

# STEP 7: Move validated files to final destinations.

echo
echo "STEP 8: Saving final TSV files"

mv "$METABAT_TMP" "$METABAT_TSV"
mv "$MAXBIN_TMP" "$MAXBIN_TSV"
mv "$CONCOCT_TMP" "$CONCOCT_TSV"

echo
echo "============================================================"
echo "LONG-READ DAS TOOL TSV GENERATION COMPLETED"
echo "MetaBAT2 TSV: $METABAT_TSV"
echo "MaxBin2 TSV:  $MAXBIN_TSV"
echo "CONCOCT TSV:  $CONCOCT_TSV"
echo "Log file:     $LOG"
echo "End time:     $(date)"
echo "============================================================"
