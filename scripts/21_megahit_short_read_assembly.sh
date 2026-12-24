
#!/usr/bin/env bash

# ============================================================
# STEP 21: SHORT-READ MEGAHIT ASSEMBLY
# Sample: ERR14836067
# ============================================================

set -euo pipefail

PROJECT_DIR="/mnt/d/Metagenomics/D02_T2_pilot"
cd "$PROJECT_DIR"

SAMPLE="ERR14836067"

R1="results/host_removal/${SAMPLE}_cleaned_1.fastq.gz"
R2="results/host_removal/${SAMPLE}_cleaned_2.fastq.gz"

OUTDIR="/home/yusra/D02_T2_pilot_assembly/Short_Read_Assembly_MEGAHIT/${SAMPLE}"

THREADS=3

TIMESTAMP=$(date +"%Y%m%d_%H%M%S")
LOGFILE="logs/21_megahit_short_read_assembly_${TIMESTAMP}.log"

# Create output and log directories
mkdir -p "$(dirname "$OUTDIR")" logs

# Save terminal output to timestamped log
exec > >(tee -a "$LOGFILE") 2>&1

echo "=================================================="
echo "STEP 21: MEGAHIT SHORT-READ ASSEMBLY"
echo "Sample: $SAMPLE"
echo "Date: $(date)"
echo "=================================================="

# Check MEGAHIT
megahit --version

# Check input files
[[ -s "$R1" ]] || { echo "ERROR: R1 missing"; exit 1; }
[[ -s "$R2" ]] || { echo "ERROR: R2 missing"; exit 1; }

# Prevent overwriting existing output
if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output directory already exists. Refusing to overwrite."
    exit 1
fi

# MEGAHIT command: 
megahit \
    -1 "$R1" \
    -2 "$R2" \
    -o "$OUTDIR" \
    --out-prefix "$SAMPLE" \
    -t "$THREADS"

echo "=================================================="
echo "STEP 21 COMPLETED"
echo "Sample: $SAMPLE"
echo "Output: $OUTDIR"
echo "Log: $LOGFILE"
echo "Completed: $(date)"
echo "=================================================="

