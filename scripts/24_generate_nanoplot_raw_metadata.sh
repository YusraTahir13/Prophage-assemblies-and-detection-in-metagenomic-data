#!/usr/bin/env bash
set -Eeuo pipefail

# ==========================================
# STEP 24: NANOPLOT RAW PER-READ DATA
# D02_T2 POST-HOST-REMOVAL ONT READS
# ==========================================

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

INPUT="${PROJECT}/results/host_removal_ONT_long_reads/reads_ERR14838507.fastq.gz"

RESULT_ROOT="${PROJECT}/results/long_read_subsampling/ERR14838507"

RUN_ID=$(date +"%Y%m%d_%H%M%S")

OUTDIR="${RESULT_ROOT}/nanoplot_raw_${RUN_ID}"

LOGDIR="${PROJECT}/logs"

LOG="${LOGDIR}/24_nanoplot_raw_metadata_${RUN_ID}.log"

THREADS=2

# ==========================================
# CREATE LOG DIRECTORY
# ==========================================

mkdir -p "$LOGDIR"

exec > >(tee -a "$LOG") 2>&1

echo "=========================================="
echo "STEP 24: NANOPLOT RAW METADATA"
echo "Started: $(date)"
echo "Sample: D02_T2"
echo "=========================================="

# ==========================================
# CHECK INPUT
# ==========================================

if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Input FASTQ missing or empty."
    echo "$INPUT"
    exit 1
fi

echo "Input FASTQ: $INPUT"

# ==========================================
# CHECK GZIP INTEGRITY
# ==========================================

echo "Checking FASTQ gzip integrity..."

gzip -t "$INPUT"

echo "PASS: Input FASTQ integrity."

# ==========================================
# CHECK NANOPLOT VERSION
# ==========================================

if ! command -v NanoPlot >/dev/null 2>&1; then
    echo "ERROR: NanoPlot unavailable in active environment."
    exit 1
fi

VERSION=$(NanoPlot --version 2>&1)

echo "NanoPlot version: $VERSION"

if [[ "$VERSION" != *"1.41.6"* ]]; then
    echo "ERROR: Required NanoPlot version is 1.41.6."
    exit 1
fi

# ==========================================
# PREVENT OVERWRITE
# ==========================================

if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output already exists."
    exit 1
fi

mkdir -p "$OUTDIR"

# ==========================================
# RUN NANOPLOT
# ==========================================

echo "Running NanoPlot raw export..."

NanoPlot \
    --fastq "$INPUT" \
    --outdir "$OUTDIR" \
    --raw \
    --tsv_stats \
    --plots dot \
    -t "$THREADS"

# ==========================================
# VERIFY RAW OUTPUT
# ==========================================

RAW_TSV="${OUTDIR}/NanoPlot-data.tsv.gz"

if [[ ! -s "$RAW_TSV" ]]; then
    echo "ERROR: NanoPlot raw TSV not generated."
    exit 1
fi

gzip -t "$RAW_TSV"

echo "PASS: NanoPlot raw TSV integrity."

# ==========================================
# VERIFY COLUMNS AND READ COUNT
# ==========================================

python - "$RAW_TSV" <<'PY'
import gzip
import sys

path = sys.argv[1]

with gzip.open(path, "rt") as f:
    header = f.readline().rstrip("\n").split("\t")

    required = {"id", "quals", "lengths"}
    missing = required - set(header)

    if missing:
        raise SystemExit(
            f"ERROR: Required NanoPlot columns missing: {missing}"
        )

    count = sum(1 for _ in f)

print("NanoPlot columns:", header)
print("Per-read records:", f"{count:,}")
PY

# ==========================================
# SAVE RUN MANIFEST
# ==========================================

cat > "${OUTDIR}/run_manifest.txt" <<EOF
Sample: D02_T2
Run ID: ${RUN_ID}
Input FASTQ: ${INPUT}
NanoPlot version: ${VERSION}
Threads: ${THREADS}
Raw output: ${RAW_TSV}
Command: NanoPlot --fastq INPUT --raw --tsv_stats --plots dot -t 2
Target depth for next selection step: 6389934806 bp
EOF

# ==========================================
# COMPLETION
# ==========================================

echo "=========================================="
echo "SUCCESS: NANOPLOT RAW EXPORT COMPLETED"
echo "Output directory: $OUTDIR"
echo "Raw TSV: $RAW_TSV"
echo "Log: $LOG"
echo "Finished: $(date)"
echo "=========================================="

