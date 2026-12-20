
#!/usr/bin/env python3

"""
Stage 11: Bin-based host taxonomy validation.

Compares Stage 10 contig-level NCBI taxonomy against GTDB-Tk
bin taxonomy and validates MAG quality using CheckM.

Quality criteria:
    Completeness > 90%
    Contamination < 5%

GTDB domain (d__) is not treated as kingdom.
Taxonomic agreement is assessed at phylum, class, order and family.

All outputs are written to a separate revision workspace.
Original project files are read-only inputs.
"""

from pathlib import Path
from collections import defaultdict
import pandas as pd
import re
import sys


# ============================================================
# 1. CONFIGURATION
# ============================================================

BASE = Path("/mnt/d/Metagenomics/D02_T2_pilot")

STAGE10_FILE = (
    BASE
    / "revision_Stage10_UniRef50_NCBI/outputs/"
    / "host_taxonomy_final_validated.tsv"
)

DASTOOL_FILE = (
    BASE
    / "binning/long_read/dastool/"
    / "long_read_dastool_DASTool_contig2bin.tsv"
)

GTDB_MAP_FILE = (
    BASE
    / "gtdbtk_R214/Long_reads/id_to_name-genomes.map"
)

GTDB_SUMMARY_FILE = (
    BASE
    / "gtdbtk_R214/Long_reads/gtdbtk.bac120.summary.tsv"
)

CHECKM_FILE = (
    BASE
    / "results/Check_m_galaxy/Long_reads/"
    / "long_read_checkm_39_MAGs.tabular"
)

OUTDIR = BASE / "revision_Stage11_Bin_Validation"
OUTPUTS = OUTDIR / "outputs"
REPORTS = OUTDIR / "reports"
LOGS = OUTDIR / "logs"

MIN_COMPLETENESS = 90.0
MAX_CONTAMINATION = 5.0

SHARED_RANKS = [
    "phylum",
    "class",
    "order",
    "family",
]

GTDB_PREFIX = {
    "domain": "d",
    "phylum": "p",
    "class": "c",
    "order": "o",
    "family": "f",
    "genus": "g",
    "species": "s",
}


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def stop(message):
    print(f"\nERROR: {message}")
    sys.exit(1)


def normalize_bin_id(value):
    """
    Remove only the known suffixes used in these input files.

    Examples:
        12.fa                  -> 12
        12.fa_assembly         -> 12
        maxbin.001.fa          -> maxbin.001
        maxbin.001.fa_assembly -> maxbin.001
    """

    value = str(value).strip()

    if value.endswith("_assembly"):
        value = value[:-9]

    if value.endswith(".fa"):
        value = value[:-3]

    return value


def normalize_taxon(value):
    """
    Case-insensitive exact comparison.
    Underscores and repeated spaces are normalized.
    No fuzzy or synonym matching is performed.
    """

    if pd.isna(value):
        return ""

    value = str(value).strip()

    if not value or value.lower() in {
        "nan",
        "none",
        "na",
        "unclassified",
        "unknown",
    }:
        return ""

    value = value.replace("_", " ")
    value = re.sub(r"\s+", " ", value)

    return value.casefold()


def parse_gtdb_taxonomy(lineage):
    """Extract GTDB rank names from a semicolon-separated lineage."""

    result = {}

    if pd.isna(lineage):
        return result

    for item in str(lineage).split(";"):
        item = item.strip()

        if "__" not in item:
            continue

        prefix, name = item.split("__", 1)

        for rank, expected_prefix in GTDB_PREFIX.items():
            if prefix == expected_prefix:
                result[rank] = name.strip()
                break

    return result


def read_tsv(path, **kwargs):
    if not path.exists():
        stop(f"Input file not found: {path}")

    try:
        return pd.read_csv(path, sep="\t", dtype=str, **kwargs)
    except Exception as exc:
        stop(f"Could not read {path}: {exc}")


def check_unique(data, column, label):
    duplicates = data[column].duplicated(keep=False)

    if duplicates.any():
        examples = data.loc[duplicates, column].drop_duplicates().head(10)
        stop(
            f"Duplicate {label} values detected: "
            f"{examples.tolist()}"
        )


# ============================================================
# 3. CHECK INPUT FILES AND CREATE OUTPUT DIRECTORIES
# ============================================================

input_files = [
    STAGE10_FILE,
    DASTOOL_FILE,
    GTDB_MAP_FILE,
    GTDB_SUMMARY_FILE,
    CHECKM_FILE,
]

for path in input_files:
    if not path.is_file():
        stop(f"Required input does not exist: {path}")

for directory in [OUTPUTS, REPORTS, LOGS]:
    directory.mkdir(parents=True, exist_ok=True)

print("Stage 11 input file check: PASS")


# ============================================================
# 4. LOAD AND VALIDATE STAGE 10 TAXONOMY
# ============================================================

stage10 = read_tsv(STAGE10_FILE)

required_stage10 = {
    "contig_id",
    "final_host_taxonomic_rank",
    "final_host_taxon",
}

missing = required_stage10 - set(stage10.columns)

if missing:
    stop(f"Stage10 columns missing: {sorted(missing)}")

for rank in SHARED_RANKS:
    column = f"{rank}_assignment"

    if column not in stage10.columns:
        stop(f"Stage10 taxonomy column missing: {column}")

stage10["contig_id"] = stage10["contig_id"].str.strip()

check_unique(stage10, "contig_id", "Stage10 contig ID")

print("Stage10 validated contigs:", len(stage10))


# ============================================================
# 5. LOAD DASTOOL CONTIG-TO-BIN MAPPING
# ============================================================

# DASTool file is headerless.
# The first row is actual data.

dastool = read_tsv(
    DASTOOL_FILE,
    header=None,
)

if dastool.shape[1] < 2:
    stop("DASTool mapping must contain at least two columns.")

dastool = dastool.iloc[:, :2].copy()
dastool.columns = ["contig_id", "bin_id"]

dastool["contig_id"] = dastool["contig_id"].str.strip()
dastool["bin_id"] = dastool["bin_id"].str.strip()

dastool = dastool.dropna(
    subset=["contig_id", "bin_id"]
)

dastool["normalized_bin_id"] = (
    dastool["bin_id"].map(normalize_bin_id)
)

dastool = dastool.drop_duplicates(
    subset=["contig_id", "normalized_bin_id"]
)

# Identify contigs assigned to multiple distinct bins.

contig_bin_counts = (
    dastool.groupby("contig_id")["normalized_bin_id"].nunique()
)

ambiguous_contigs = set(
    contig_bin_counts[
        contig_bin_counts > 1
    ].index
)

# Save the full ambiguous mapping for audit.

ambiguous_table = dastool[
    dastool["contig_id"].isin(ambiguous_contigs)
].copy()

ambiguous_table.to_csv(
    OUTPUTS / "stage11_ambiguous_contig_bin_assignments.tsv",
    sep="\t",
    index=False,
)

# Exclude ambiguous contigs and unbinned records from MAG validation.

unambiguous = dastool[
    ~dastool["contig_id"].isin(ambiguous_contigs)
].copy()

unambiguous = unambiguous[
    unambiguous["normalized_bin_id"].str.casefold() != "unbinned"
]

check_unique(
    unambiguous,
    "contig_id",
    "unambiguous DASTool contig assignment",
)

print("DASTool unique bins:", dastool["normalized_bin_id"].nunique())
print("Ambiguous contigs:", len(ambiguous_contigs))
print("Unbinned records excluded from MAG validation.")


# ============================================================
# 6. LOAD GTDB ID-TO-NAME MAPPING
# ============================================================

# IMPORTANT:
# This file has no header.
# header=None preserves the first real record (id0).

gtdb_map = read_tsv(
    GTDB_MAP_FILE,
    header=None,
)

if gtdb_map.shape[1] < 3:
    stop("GTDB mapping must contain three columns.")

gtdb_map = gtdb_map.iloc[:, :3].copy()

gtdb_map.columns = [
    "gtdb_id",
    "assembly_name",
    "mapping_taxonomy",
]

gtdb_map["gtdb_id"] = gtdb_map["gtdb_id"].str.strip()
gtdb_map["assembly_name"] = gtdb_map["assembly_name"].str.strip()

gtdb_map["normalized_bin_id"] = (
    gtdb_map["assembly_name"].map(normalize_bin_id)
)

check_unique(gtdb_map, "gtdb_id", "GTDB ID")
check_unique(
    gtdb_map,
    "normalized_bin_id",
    "normalized GTDB bin ID",
)

print("GTDB mapping records:", len(gtdb_map))


# ============================================================
# 7. LOAD GTDB-TK SUMMARY
# ============================================================

gtdb_summary = read_tsv(GTDB_SUMMARY_FILE)

required_gtdb = {
    "user_genome",
    "classification",
}

missing = required_gtdb - set(gtdb_summary.columns)

if missing:
    stop(f"GTDB summary columns missing: {sorted(missing)}")

check_unique(
    gtdb_summary,
    "user_genome",
    "GTDB user_genome",
)

gtdb = gtdb_map.merge(
    gtdb_summary[
        ["user_genome", "classification"]
    ],
    left_on="gtdb_id",
    right_on="user_genome",
    how="left",
    validate="one_to_one",
)

gtdb["gtdb_summary_found"] = (
    gtdb["classification"].notna()
)

# Use the GTDB-Tk summary classification when available.
# Otherwise retain the taxonomy from the mapping file.

gtdb["taxonomy"] = gtdb["classification"].where(
    gtdb["classification"].notna(),
    gtdb["mapping_taxonomy"],
)

gtdb["mapping_summary_taxonomy_match"] = (
    gtdb["mapping_taxonomy"].fillna("").str.strip()
    ==
    gtdb["classification"].fillna("").str.strip()
)

gtdb["parsed_taxonomy"] = (
    gtdb["taxonomy"].map(parse_gtdb_taxonomy)
)

for rank in GTDB_PREFIX:
    gtdb[rank] = gtdb["parsed_taxonomy"].map(
        lambda value: value.get(rank, "")
    )

print(
    "GTDB summary records found:",
    int(gtdb["gtdb_summary_found"].sum()),
)

print(
    "GTDB mapping/summary taxonomy disagreements:",
    int((~gtdb["mapping_summary_taxonomy_match"]).sum()),
)


# ============================================================
# 8. LOAD CHECKM QUALITY RESULTS
# ============================================================

checkm = read_tsv(CHECKM_FILE)

required_checkm = {
    "Bin Id",
    "Completeness",
    "Contamination",
}

missing = required_checkm - set(checkm.columns)

if missing:
    stop(f"CheckM columns missing: {sorted(missing)}")

checkm["Bin Id"] = checkm["Bin Id"].str.strip()

checkm["normalized_bin_id"] = (
    checkm["Bin Id"].map(normalize_bin_id)
)

check_unique(
    checkm,
    "normalized_bin_id",
    "normalized CheckM bin ID",
)

checkm["Completeness"] = pd.to_numeric(
    checkm["Completeness"],
    errors="coerce",
)

checkm["Contamination"] = pd.to_numeric(
    checkm["Contamination"],
    errors="coerce",
)

# Strict criteria as used in the paper.
# Exactly 90% completeness is rejected.
# Exactly 5% contamination is rejected.

checkm["high_quality_bin"] = (
    (checkm["Completeness"] > MIN_COMPLETENESS)
    &
    (checkm["Contamination"] < MAX_CONTAMINATION)
)

print("CheckM records:", len(checkm))
print(
    "High-quality MAGs:",
    int(checkm["high_quality_bin"].sum()),
)


# ============================================================
# 9. MERGE GTDB TAXONOMY AND CHECKM QUALITY
# ============================================================

bin_table = gtdb.merge(
    checkm[
        [
            "normalized_bin_id",
            "Bin Id",
            "Completeness",
            "Contamination",
            "high_quality_bin",
        ]
    ],
    on="normalized_bin_id",
    how="outer",
    validate="one_to_one",
    indicator="gtdb_checkm_merge",
)

bin_table["gtdb_found"] = (
    bin_table["assembly_name"].notna()
)

bin_table["checkm_found"] = (
    bin_table["Bin Id"].notna()
)

bin_table["high_quality_bin"] = (
    bin_table["high_quality_bin"]
    .fillna(False)
    .astype(bool)
)

bin_table["bin_validation_status"] = "matched"

bin_table.loc[
    ~bin_table["gtdb_found"],
    "bin_validation_status"
] = "missing_gtdb"

bin_table.loc[
    ~bin_table["checkm_found"],
    "bin_validation_status"
] = "missing_checkm"

# Keep a separate audit of unmatched bin records.

unmatched_bins = bin_table[
    ~bin_table["gtdb_found"]
    | ~bin_table["checkm_found"]
].copy()

unmatched_bins.to_csv(
    OUTPUTS / "stage11_unmatched_bin_audit.tsv",
    sep="\t",
    index=False,
)

print("Merged GTDB/CheckM bin records:", len(bin_table))
print("Unmatched bin records:", len(unmatched_bins))


# ============================================================
# 10. MAP STAGE10 CONTIGS TO BIN-LEVEL INFORMATION
# ============================================================

contig_bins = stage10.merge(
    unambiguous[
        [
            "contig_id",
            "bin_id",
            "normalized_bin_id",
        ]
    ],
    on="contig_id",
    how="left",
    validate="one_to_one",
)

contig_bins["ambiguous_bin_assignment"] = (
    contig_bins["contig_id"].isin(ambiguous_contigs)
)

contig_bins = contig_bins.merge(
    bin_table,
    on="normalized_bin_id",
    how="left",
    validate="many_to_one",
)

contig_bins["gtdb_found"] = (
    contig_bins["gtdb_found"]
    .fillna(False)
    .astype(bool)
)

contig_bins["checkm_found"] = (
    contig_bins["checkm_found"]
    .fillna(False)
    .astype(bool)
)

contig_bins["high_quality_bin"] = (
    contig_bins["high_quality_bin"]
    .fillna(False)
    .astype(bool)
)


# ============================================================
# 11. COMPARE STAGE10 AND GTDB TAXONOMY
# ============================================================

for rank in SHARED_RANKS:

    stage10_column = f"{rank}_assignment"

    contig_bins[f"stage10_{rank}"] = (
        contig_bins[stage10_column]
    )

    contig_bins[f"gtdb_{rank}"] = (
        contig_bins[rank]
    )

    stage_values = (
        contig_bins[f"stage10_{rank}"]
        .map(normalize_taxon)
    )

    gtdb_values = (
        contig_bins[f"gtdb_{rank}"]
        .map(normalize_taxon)
    )

    comparable = (
        stage_values.ne("")
        &
        gtdb_values.ne("")
    )

    matching = (
        comparable
        &
        stage_values.eq(gtdb_values)
    )

    contig_bins[f"{rank}_comparable"] = comparable

    contig_bins[f"{rank}_match"] = matching

    contig_bins[f"{rank}_status"] = "not_comparable"

    contig_bins.loc[
        comparable,
        f"{rank}_status"
    ] = "mismatch"

    contig_bins.loc[
        matching,
        f"{rank}_status"
    ] = "match"


# ============================================================
# 12. FAMILY-LEVEL HIGH-CONFIDENCE TAXONOMY AGREEMENT
# ============================================================

all_ranks_comparable = contig_bins[
    [f"{rank}_comparable" for rank in SHARED_RANKS]
].all(axis=1)

all_ranks_matching = contig_bins[
    [f"{rank}_match" for rank in SHARED_RANKS]
].all(axis=1)

family_present = (
    contig_bins["stage10_family"].map(normalize_taxon).ne("")
    &
    contig_bins["gtdb_family"].map(normalize_taxon).ne("")
)

contig_bins["taxonomy_agreement_through_family"] = (
    all_ranks_comparable
    &
    all_ranks_matching
    &
    family_present
)


# ============================================================
# 13. IDENTIFY HIGH-CONFIDENCE CANDIDATES
# ============================================================

contig_bins["high_confidence_candidate"] = (
    contig_bins["high_quality_bin"]
    &
    contig_bins["taxonomy_agreement_through_family"]
    &
    ~contig_bins["ambiguous_bin_assignment"]
    &
    contig_bins["gtdb_found"]
    &
    contig_bins["checkm_found"]
)

contig_bins["validation_status"] = "not_validated"

contig_bins.loc[
    contig_bins["normalized_bin_id"].isna()
    &
    ~contig_bins["ambiguous_bin_assignment"],
    "validation_status"
] = "no_bin_assignment"

contig_bins.loc[
    contig_bins["ambiguous_bin_assignment"],
    "validation_status"
] = "ambiguous_contig_bin_assignment"

contig_bins.loc[
    contig_bins["normalized_bin_id"].notna()
    &
    ~contig_bins["gtdb_found"],
    "validation_status"
] = "missing_gtdb"

contig_bins.loc[
    contig_bins["normalized_bin_id"].notna()
    &
    contig_bins["gtdb_found"]
    &
    ~contig_bins["checkm_found"],
    "validation_status"
] = "missing_checkm"

contig_bins.loc[
    contig_bins["gtdb_found"]
    &
    contig_bins["checkm_found"]
    &
    ~contig_bins["high_quality_bin"],
    "validation_status"
] = "bin_below_quality_threshold"

contig_bins.loc[
    contig_bins["high_quality_bin"]
    &
    ~contig_bins["taxonomy_agreement_through_family"],
    "validation_status"
] = "taxonomy_not_agreeing_through_family"

contig_bins.loc[
    contig_bins["high_confidence_candidate"],
    "validation_status"
] = "high_confidence_candidate"


# ============================================================
# 14. SAVE MAIN VALIDATION TABLES
# ============================================================

contig_bins.to_csv(
    OUTPUTS / "stage11_contig_bin_validation.tsv",
    sep="\t",
    index=False,
)

bin_table.to_csv(
    OUTPUTS / "stage11_bin_quality_and_gtdb_taxonomy.tsv",
    sep="\t",
    index=False,
)

high_confidence = contig_bins[
    contig_bins["high_confidence_candidate"]
].copy()

high_confidence.to_csv(
    OUTPUTS / "stage11_high_confidence_contigs.tsv",
    sep="\t",
    index=False,
)


# ============================================================
# 15. RANK-LEVEL AGREEMENT SUMMARY
# ============================================================

rank_rows = []

for rank in SHARED_RANKS:

    comparable_count = int(
        contig_bins[f"{rank}_comparable"].sum()
    )

    matching_count = int(
        contig_bins[f"{rank}_match"].sum()
    )

    nonmatching_count = (
        comparable_count - matching_count
    )

    agreement_percent = (
        round(
            100 * matching_count / comparable_count,
            2,
        )
        if comparable_count > 0
        else None
    )

    rank_rows.append({
        "rank": rank,
        "total_stage10_contigs": len(contig_bins),
        "comparable_contigs": comparable_count,
        "matching_contigs": matching_count,
        "nonmatching_contigs": nonmatching_count,
        "agreement_percent": agreement_percent,
    })

rank_summary = pd.DataFrame(rank_rows)

rank_summary.to_csv(
    OUTPUTS / "stage11_rank_agreement_summary.tsv",
    sep="\t",
    index=False,
)


# ============================================================
# 16. SAVE BIN-LEVEL QUALITY SUMMARY
# ============================================================

quality_summary = (
    checkm[
        [
            "normalized_bin_id",
            "Bin Id",
            "Completeness",
            "Contamination",
            "high_quality_bin",
        ]
    ]
    .copy()
)

quality_summary.to_csv(
    OUTPUTS / "stage11_checkm_quality_summary.tsv",
    sep="\t",
    index=False,
)


# ============================================================
# 17. GENERATE FINAL REPORT
# ============================================================

report = []

report.append("STAGE 11 – BIN-BASED HOST VALIDATION")
report.append("=" * 60)
report.append("")

report.append("INPUT VALIDATION")
report.append("Input files: PASS")
report.append(f"Stage10 contigs: {len(stage10)}")
report.append(
    f"DASTool unique bin IDs: "
    f"{dastool['normalized_bin_id'].nunique()}"
)
report.append(f"GTDB mapping records: {len(gtdb_map)}")
report.append(
    f"GTDB summary records found: "
    f"{int(gtdb['gtdb_summary_found'].sum())}"
)
report.append(f"CheckM records: {len(checkm)}")
report.append("")

report.append("BIN QUALITY CRITERIA")
report.append(
    f"Completeness strictly > {MIN_COMPLETENESS}%"
)
report.append(
    f"Contamination strictly < {MAX_CONTAMINATION}%"
)
report.append(
    f"High-quality bins: {int(checkm['high_quality_bin'].sum())}"
)
report.append("")

report.append("CONTIG-TO-BIN MAPPING")
report.append(
    f"Ambiguous contigs: {len(ambiguous_contigs)}"
)
report.append(
    f"Stage10 contigs with bin assignment: "
    f"{int(contig_bins['normalized_bin_id'].notna().sum())}"
)
report.append(
    f"Stage10 contigs with GTDB record: "
    f"{int(contig_bins['gtdb_found'].sum())}"
)
report.append(
    f"Stage10 contigs with CheckM record: "
    f"{int(contig_bins['checkm_found'].sum())}"
)
report.append("")

report.append("TAXONOMY VALIDATION")
report.append(
    "Shared ranks compared: phylum, class, order, family"
)
report.append(
    "GTDB domain was not compared with Stage10 kingdom."
)
report.append(
    "Taxon names compared using case-insensitive exact "
    "normalized matching; no fuzzy synonym matching."
)
report.append("")

report.append("RANK AGREEMENT")
report.append(rank_summary.to_string(index=False))
report.append("")

report.append("HIGH-CONFIDENCE RESULTS")
report.append(
    f"Contigs agreeing through family: "
    f"{int(contig_bins['taxonomy_agreement_through_family'].sum())}"
)
report.append(
    f"High-confidence candidates: {len(high_confidence)}"
)
report.append("")

report.append("VALIDATION STATUS")
report.append(
    contig_bins["validation_status"]
    .value_counts(dropna=False)
    .to_string()
)
report.append("")

report.append("INTERPRETATION")
report.append(
    "High-confidence candidates require a high-quality MAG "
    "and matching Stage10/GTDB assignments at phylum, class, "
    "order and family."
)
report.append(
    "This validation identifies candidate host assignments. "
    "It does not independently prove a biological host relationship."
)
report.append(
    "Taxonomic naming differences between NCBI and GTDB may "
    "produce exact-name mismatches even when taxa are related. "
    "These cases require separate review."
)

report_path = (
    REPORTS / "stage11_bin_validation_report.txt"
)

report_path.write_text(
    "\n".join(report) + "\n",
    encoding="utf-8",
)

print("\n".join(report))

print("\nStage 11 output directory:")
print(OUTPUTS)

print("\nStage 11 report:")
print(report_path)

print("\nStage 11 script completed.")

