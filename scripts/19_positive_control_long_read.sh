#!/usr/bin/env bash

set -Eeuo pipefail

# ==========================================
# SCRIPT 19: LONG-READ POSITIVE CONTROL
# ==========================================

PROJECT="/mnt/d/Metagenomics/D02_T2_pilot"

REF="$PROJECT/references/hg38/hg38.fa"
MINIMAP2="$HOME/minimap2-v2.26/minimap2"
THREADS=3

SAMPLE="ERR14838507"

OUT="$PROJECT/host_mapping_cross_validation/${SAMPLE}_long_read"

FASTQ="$OUT/synthetic_positive_control.fastq"
REGIONS="$OUT/candidate_regions.txt"
CANDIDATES="$OUT/candidate_sequences.fa"
SAM="$OUT/positive_control.sam"
REPORT="$OUT/positive_control_summary.txt"

mkdir -p "$OUT"

LOG="$PROJECT/logs/19_positive_control_long_read.log"
exec > >(tee -a "$LOG") 2>&1

echo "================================================"
echo "SCRIPT 19: HUMAN POSITIVE CONTROL ALIGNMENT"
echo "================================================"

echo "Sample: $SAMPLE"
echo "Reference: $REF"
echo "Output: $OUT"
echo "Threads: $THREADS"

# ------------------------------------------
# STEP 1: SOFTWARE AND INPUT CHECK
# ------------------------------------------

if [[ ! -s "$REF" ]]; then
    echo "ERROR: hg38 reference not found"
    exit 1
fi

if [[ ! -s "$REF.fai" ]]; then
    echo "ERROR: hg38 FASTA index not found"
    exit 1
fi

if [[ ! -x "$MINIMAP2" ]]; then
    echo "ERROR: Minimap2 executable not found"
    exit 1
fi

command -v samtools >/dev/null || {
    echo "ERROR: SAMtools not found"
    exit 1
}

echo ""
echo "Software versions:"
"$MINIMAP2" --version
samtools --version | head -n 1

TOTAL_REF=$(wc -l < "$REF.fai")

echo "Total hg38 reference sequences: $TOTAL_REF"

# ------------------------------------------
# STEP 2: GENERATE RANDOM REFERENCE REGIONS
# ------------------------------------------

echo ""
echo "Generating candidate human reference regions..."

python3 - "$REF.fai" "$REGIONS" <<'PY'
import sys
import random
import re

fai = sys.argv[1]
output = sys.argv[2]

random.seed(42)

contigs = []

with open(fai) as f:
    for line in f:
        fields = line.rstrip().split("\t")
        name = fields[0]
        length = int(fields[1])

        if length >= 5000:
            contigs.append((name, length))

primary = [
    (name, length)
    for name, length in contigs
    if re.fullmatch(
        r"(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y)",
        name
    )
]

if primary:
    contigs = primary

if not contigs:
    raise SystemExit("ERROR: No suitable reference sequences found")

with open(output, "w") as out:
    for i in range(2000):
        name, length = random.choice(contigs)
        start = random.randint(0, length - 5000)

        # SAMtools faidx coordinates are 1-based
        out.write(f"{name}:{start+1}-{start+5000}\n")

print("Candidate regions generated: 2000")
print("Region length: 5000 bp")
print("Reference contigs available:", len(contigs))
PY

# ------------------------------------------
# STEP 3: EXTRACT REFERENCE SEQUENCES
# ------------------------------------------

echo ""
echo "Extracting candidate sequences using SAMtools faidx..."

samtools faidx -r "$REGIONS" "$REF" > "$CANDIDATES"

# ------------------------------------------
# STEP 4: CREATE SYNTHETIC POSITIVE FASTQ
# ------------------------------------------

echo ""
echo "Selecting 50 valid human sequences..."

python3 - "$CANDIDATES" "$FASTQ" <<'PY'
import sys

source = sys.argv[1]
output = sys.argv[2]

records = []
name = None
seq = []

def save_record():
    if name is not None:
        records.append((name, "".join(seq).upper()))

with open(source) as f:
    for line in f:
        line = line.strip()

        if line.startswith(">"):
            save_record()
            name = line[1:].split()[0]
            seq = []
        else:
            seq.append(line)

save_record()

selected = []

for name, sequence in records:
    if len(sequence) == 5000 and set(sequence) <= set("ACGT"):
        selected.append((name, sequence))

    if len(selected) == 50:
        break

if len(selected) < 50:
    raise SystemExit(
        f"ERROR: Only {len(selected)} valid reads found; need 50"
    )

with open(output, "w") as out:
    for i, (name, sequence) in enumerate(selected, 1):
        out.write(f"@positive_control_{i}_{name}\n")
        out.write(sequence + "\n")
        out.write("+\n")
        out.write("I" * len(sequence) + "\n")

print("Synthetic reads generated:", len(selected))
print("Length per read: 5000 bp")
print("Total bases:", sum(len(s) for _, s in selected))
PY

# ------------------------------------------
# STEP 5: MINIMAP2 ALIGNMENT
# SAME ALIGNMENT COMMAND AS ORIGINAL WORKFLOW
# ------------------------------------------

echo ""
echo "Running Minimap2 alignment..."

"$MINIMAP2" \
    -ax map-ont \
    -t "$THREADS" \
    "$REF" \
    "$FASTQ" \
    > "$SAM" \
    2> "$OUT/minimap2_alignment.log"

echo "Minimap2 alignment completed."

# ------------------------------------------
# STEP 6: SAMTOOLS MAPPING COUNTS
# SAME COUNTING COMMANDS AS ORIGINAL WORKFLOW
# ------------------------------------------

echo ""
echo "Calculating SAM alignment records..."

TOTAL=$(samtools view -c "$SAM")

MAPPED=$(samtools view -c -F 4 "$SAM")

UNMAPPED=$(samtools view -c -f 4 "$SAM")

PERCENT=$(awk -v m="$MAPPED" -v t="$TOTAL" \
    'BEGIN {
        if (t > 0)
            printf "%.2f", (m/t)*100
        else
            print "0.00"
    }')

# ------------------------------------------
# STEP 7: GENERATE FINAL REPORT
# ------------------------------------------

{
    echo "=========================================="
    echo "LONG-READ POSITIVE CONTROL SUMMARY"
    echo "=========================================="
    echo ""
    echo "Sample: $SAMPLE"
    echo "Reference: $REF"
    echo "Reference sequences: $TOTAL_REF"
    echo "Minimap2 version: 2.26"
    echo "Alignment preset: map-ont"
    echo "Threads: $THREADS"
    echo ""
    echo "Synthetic FASTQ reads: 50"
    echo "Length per read: 5000 bp"
    echo ""
    echo "Total SAM alignment records: $TOTAL"
    echo "Mapped SAM records: $MAPPED"
    echo "Unmapped SAM records: $UNMAPPED"
    echo "Mapped record percentage: $PERCENT%"
    echo ""
    echo "FASTQ: $FASTQ"
    echo "SAM: $SAM"
    echo "Minimap2 log: $OUT/minimap2_alignment.log"
    echo ""
    echo "=========================================="
} | tee "$REPORT"

echo ""
echo "=========================================="

if [[ "$MAPPED" -gt 0 && "$UNMAPPED" -eq 0 ]]; then
    echo "POSITIVE CONTROL: PASSED"
else
    echo "POSITIVE CONTROL: REVIEW REQUIRED"
fi

echo "Report: $REPORT"
echo "Execution log: $LOG"
echo "=========================================="

