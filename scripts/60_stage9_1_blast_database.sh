
#!/bin/bash

# Stage 9.1: Prepare local BLAST database
# Project: D02_T2_pilot
# BLAST+: 2.2.31+

set -euo pipefail

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"
cd "$PROJECT"

REFERENCE="assemblies/subsampled_2GB_metaflye/assembly.fasta"
DB_DIR="results/Stage9_Fragmentation/BLAST_database"
DB_PREFIX="$DB_DIR/long_read_assembly_db"

mkdir -p "$DB_DIR"

echo "Stage 9.1: Starting BLAST database preparation"

# Check input
if [[ ! -s "$REFERENCE" ]]; then
    echo "ERROR: Reference FASTA not found: $REFERENCE"
    exit 1
fi

# Record software version
blastn -version | head -n 2

# Create nucleotide database
makeblastdb \
    -in "$REFERENCE" \
    -dbtype nucl \
    -out "$DB_PREFIX" \
    -title "Long_read_assembly"

# Verify database
blastdbcmd -db "$DB_PREFIX" -info

echo "Stage 9.1 completed successfully."
echo "Database prefix: $DB_PREFIX"

