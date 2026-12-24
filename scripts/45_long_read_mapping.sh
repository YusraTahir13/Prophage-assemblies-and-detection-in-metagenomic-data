
#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Script: 45_long_read_mapping.sh
# Project: D02_T2_pilot
# Purpose: Map subsampled ONT reads to the long-read assembly
# Reference workflow: Bhattlab long-read alignment (minimap2)
# ============================================================

# -------------------- PROJECT SETTINGS ----------------------

PROJECT_ROOT="/mnt/d/Metagenomics/D02_T2_pilot"
SAMPLE="ERR14838507"

# Conservative allocation for a machine with 3 CPU cores.
# Samtools sort --threads specifies additional threads.
MINIMAP_THREADS=1
SORT_THREADS=1

# Input files
ASSEMBLY="$PROJECT_ROOT/assemblies/subsampled_2GB_metaflye/assembly.fasta"

READS="$PROJECT_ROOT/results/long_read_subsampling_2GB/ERR14838507/reads_ERR14838507_subsampled.fastq.gz"

# Output directories
OUT_DIR="$PROJECT_ROOT/assembly_mapping/long_read"
INDEX_DIR="$OUT_DIR/index"

# Reference copy used for mapping
REFERENCE="$INDEX_DIR/ERR14838507.fa"

# Output files
BAM="$OUT_DIR/ERR14838507_lr.bam"
BAI="${BAM}.bai"
FLAGSTAT="$OUT_DIR/ERR14838507_lr.flagstat.txt"
VERSION_FILE="$OUT_DIR/45_long_read_mapping_versions.txt"
LOG="$PROJECT_ROOT/logs/45_long_read_mapping.log"

# -------------------- INITIAL SETUP -------------------------

cd "$PROJECT_ROOT"

# Use the manually installed Minimap2 v2.26 if available.
if [[ -x "$HOME/minimap2-v2.26/minimap2" ]]; then
    export PATH="$HOME/minimap2-v2.26:$PATH"
fi

# Check required directories.
[[ -d "$OUT_DIR" ]] || {
    echo "ERROR: Output directory does not exist: $OUT_DIR"
    exit 1
}

[[ -d "$PROJECT_ROOT/logs" ]] || {
    echo "ERROR: Log directory does not exist."
    exit 1
}

# Create the reference subdirectory if it does not exist.
mkdir -p "$INDEX_DIR"

# Send terminal output to a log file as well.
exec > >(tee -a "$LOG") 2>&1

echo "============================================================"
echo "Long-read mapping started"
echo "Date: $(date)"
echo "Sample: $SAMPLE"
echo "============================================================"

# -------------------- STEP 1: CHECK INPUTS ------------------

echo
echo "STEP 1: Checking input files"

[[ -s "$ASSEMBLY" ]] || {
    echo "ERROR: Assembly file missing or empty: $ASSEMBLY"
    exit 1
}

[[ -s "$READS" ]] || {
    echo "ERROR: ONT reads file missing or empty: $READS"
    exit 1
}

echo "Assembly:"
ls -lh "$ASSEMBLY"

echo
echo "ONT reads:"
ls -lh "$READS"

# -------------------- STEP 2: CHECK SOFTWARE ----------------

echo
echo "STEP 2: Checking software"

command -v minimap2 >/dev/null 2>&1 || {
    echo "ERROR: minimap2 is not available in PATH."
    exit 1
}

command -v samtools >/dev/null 2>&1 || {
    echo "ERROR: samtools is not available in PATH."
    exit 1
}

MINIMAP_VERSION="$(minimap2 --version)"
SAMTOOLS_VERSION="$(samtools --version | sed -n '1,2p')"

echo "Minimap2 version: $MINIMAP_VERSION"
echo "$SAMTOOLS_VERSION"

echo "Minimap2 threads: $MINIMAP_THREADS"
echo "Samtools sort additional threads: $SORT_THREADS"

# -------------------- STEP 3: PREPARE REFERENCE --------------

echo
echo "STEP 3: Preparing reference assembly"

if [[ ! -s "$REFERENCE" ]]; then
    cp "$ASSEMBLY" "$REFERENCE"
    echo "Reference assembly copied to:"
    echo "$REFERENCE"
else
    echo "Reference copy already exists. Comparing with original..."

    if cmp -s "$ASSEMBLY" "$REFERENCE"; then
        echo "Reference copy is identical to the original assembly."
    else
        echo "ERROR: Reference copy differs from original assembly."
        echo "Please investigate before continuing."
        exit 1
    fi
fi

# -------------------- STEP 4: PREVENT OVERWRITING ------------

echo
echo "STEP 4: Checking whether output files already exist"

for FILE in "$BAM" "$BAI" "$FLAGSTAT" "$VERSION_FILE"; do
    if [[ -e "$FILE" ]]; then
        echo "ERROR: Output already exists:"
        echo "$FILE"
        echo "Stopping to prevent accidental overwriting."
        exit 1
    fi
done

# -------------------- STEP 5: MAP ONT READS ------------------

echo
echo "STEP 5: Mapping ONT reads to the assembly"

# Bhattlab workflow uses minimap2 with the map-ont preset,
# followed by coordinate sorting with samtools sort.

minimap2 \
    -t "$MINIMAP_THREADS" \
    -ax map-ont \
    "$REFERENCE" \
    "$READS" \
    | samtools sort --threads "$SORT_THREADS" > "$BAM"

echo "Mapping and sorting completed."

# -------------------- STEP 6: INDEX BAM ----------------------

echo
echo "STEP 6: Indexing sorted BAM"

samtools index -@ "$SORT_THREADS" "$BAM"

echo "BAM indexing completed."

# -------------------- STEP 7: CHECK BAM ----------------------

echo
echo "STEP 7: Checking BAM integrity"

samtools quickcheck -v "$BAM"

echo "BAM quickcheck completed."

# -------------------- STEP 8: MAPPING STATISTICS --------------

echo
echo "STEP 8: Generating mapping statistics"

samtools flagstat -@ "$SORT_THREADS" "$BAM" > "$FLAGSTAT"

cat "$FLAGSTAT"

# -------------------- STEP 9: RECORD VERSIONS -----------------

echo
echo "STEP 9: Recording software versions"

{
    echo "Project: D02_T2_pilot"
    echo "Script: 45_long_read_mapping.sh"
    echo "Sample: $SAMPLE"
    echo "Date: $(date)"
    echo
    echo "Minimap2 version:"
    minimap2 --version
    echo
    echo "Samtools version:"
    samtools --version | sed -n '1,2p'
    echo
    echo "Mapping preset: map-ont"
    echo "Minimap2 threads: $MINIMAP_THREADS"
    echo "Samtools sort additional threads: $SORT_THREADS"
} > "$VERSION_FILE"

cat "$VERSION_FILE"

# -------------------- STEP 10: VERIFY OUTPUTS ----------------

echo
echo "STEP 10: Verifying output files"

for FILE in "$BAM" "$BAI" "$FLAGSTAT" "$VERSION_FILE"; do
    [[ -s "$FILE" ]] || {
        echo "ERROR: Expected output missing or empty:"
        echo "$FILE"
        exit 1
    }

    ls -lh "$FILE"
done

echo
echo "============================================================"
echo "Long-read mapping completed successfully"
echo "Sample: $SAMPLE"
echo "BAM: $BAM"
echo "BAI: $BAI"
echo "Flagstat: $FLAGSTAT"
echo "Version record: $VERSION_FILE"
echo "Log: $LOG"
echo "============================================================"

