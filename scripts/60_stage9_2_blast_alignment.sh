
#!/bin/bash

# Stage 9.2: Short-read to Long-read BLAST alignment
# Project: D02_T2_pilot
# BLAST+: 2.2.31+

set -euo pipefail

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
cd "$PROJECT"

# Input files
QUERY="assemblies/Short_Read_Assembly_MEGAHIT/ERR14836067/ERR14836067.contigs.fa"

DB_PREFIX="results/Stage9_Fragmentation/BLAST_database/long_read_assembly_db"

# Output directory and file
OUTPUT_DIR="results/Stage9_Fragmentation/alignments"
OUTPUT_FILE="$OUTPUT_DIR/short_to_long_blast.tsv"

mkdir -p "$OUTPUT_DIR"
mkdir -p "logs"

echo "Stage 9.2: Starting BLAST alignment"
echo "BLAST+ version:"
blastn -version

# Check input files
if [[ ! -s "$QUERY" ]]; then
    echo "ERROR: Short-read assembly not found: $QUERY"
    exit 1
fi

if ! blastdbcmd -db "$DB_PREFIX" -info >/dev/null 2>&1; then
    echo "ERROR: Long-read BLAST database not found or invalid: $DB_PREFIX"
    exit 1
fi

echo "Short-read query: $QUERY"
echo "Long-read database: $DB_PREFIX"

# Run BLASTN alignment
blastn \
    -query "$QUERY" \
    -db "$DB_PREFIX" \
    -perc_identity 99 \
    -qcov_hsp_perc 90 \
    -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore qcovhsp" \
    -num_threads 3 \
    -out "$OUTPUT_FILE"

echo "Stage 9.2 completed successfully."
echo "Alignment output: $OUTPUT_FILE"
echo "Total alignment rows: $(wc -l < "$OUTPUT_FILE")"

