
#!/usr/bin/env python3

"""
Stage 12: iPHoP Host Comparison

Compares:
1. All 119 Stage 10 prophage-containing contigs.
2. Stage 11 high-confidence candidates (expected: 11).
3. Stage 10 and Stage 11 taxonomy against all iPHoP predictions.
4. Any-potential-host agreement.
5. Top iPHoP prediction agreement.
6. Rank-level agreement from phylum to species.

Original input files are read-only.
All new outputs are written to a separate revision workspace.
"""

from pathlib import Path
import re
import pandas as pd


# ============================================================
# 1. PROJECT PATHS
# ============================================================

BASE = Path("/mnt/d/Metagenomics/D02_T2_pilot")

STAGE10_FILE = (
    BASE / "revision_Stage10_UniRef50_NCBI"
    / "outputs/host_taxonomy_final_validated.tsv"
)

STAGE11_FILE = (
    BASE / "revision_Stage11_Bin_Validation"
    / "outputs/stage11_high_confidence_contigs.tsv"
)

IPHOP_DIR = BASE / "host_prediction/iPHOP predict _ long reads"

IPHOP_GENUS_FILE = (
    IPHOP_DIR / "iPHoP predict _Host prediction to genus.csv"
)

IPHOP_GENOME_FILE = (
    IPHOP_DIR / "iPHoP predict _ Host prediction to genome.csv"
)

WORKSPACE = BASE / "revision_Stage12_iPHoP_Comparison"

SCRIPT_DIR = WORKSPACE / "scripts"
OUTPUT_DIR = WORKSPACE / "outputs"
REPORT_DIR = WORKSPACE / "reports"
LOG_DIR = WORKSPACE / "logs"

EXPECTED_STAGE10 = 119
EXPECTED_STAGE11 = 11

RANKS = [
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

PREFIXES = {
    "phylum": "p__",
    "class": "c__",
    "order": "o__",
    "family": "f__",
    "genus": "g__",
    "species": "s__",
}


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def check_file(path):
    if not path.is_file():
        raise FileNotFoundError(
            f"Required input file not found:\n{path}"
        )


def clean_value(value):

    if pd.isna(value):
        return None

    value = str(value).strip()

    if not value:
        return None

    if value.lower() in {
        "nan", "none", "na", "n/a",
        "unclassified", "unknown"
    }:
        return None

    return value


def normalise_name(value):

    value = clean_value(value)

    if value is None:
        return None

    value = value.replace("_", " ")
    value = re.sub(r"\s+", " ", value)

    return value.strip().casefold()


def parse_taxonomy(value):

    result = {rank: None for rank in RANKS}

    value = clean_value(value)

    if value is None:
        return result

    for rank, prefix in PREFIXES.items():

        match = re.search(
            rf"(?:^|;){re.escape(prefix)}([^;]*)",
            value
        )

        if match:
            result[rank] = clean_value(match.group(1))

    return result


def parse_plain_taxon(value, rank):

    value = clean_value(value)

    if value is None:
        return None

    prefix = PREFIXES[rank]

    if value.startswith(prefix):
        value = value[len(prefix):].strip()

    return clean_value(value)


def get_contig_id(value):

    value = clean_value(value)

    if value is None:
        return None

    return value.split("|")[0].strip()


def unique_nonmissing(values):

    result = []

    for value in values:

        value = clean_value(value)

        if value is not None and value not in result:
            result.append(value)

    return result


def join_values(values):

    values = unique_nonmissing(values)

    return "; ".join(values) if values else None


def compare_any(reference, candidates):

    reference_norm = normalise_name(reference)

    if reference_norm is None:
        return None

    candidate_norms = {
        normalise_name(value)
        for value in candidates
        if normalise_name(value) is not None
    }

    if not candidate_norms:
        return None

    return reference_norm in candidate_norms


def compare_top(reference, prediction):

    return compare_any(
        reference,
        [prediction] if prediction else []
    )


def comparison_statistics(series):

    comparable = int(series.notna().sum())

    matched = int(series.eq(True).sum())

    mismatched = int(series.eq(False).sum())

    percentage = (
        round(matched / comparable * 100, 2)
        if comparable > 0
        else None
    )

    return matched, mismatched, comparable, percentage


# ============================================================
# 3. CREATE OUTPUT DIRECTORIES
# ============================================================

for directory in [
    SCRIPT_DIR,
    OUTPUT_DIR,
    REPORT_DIR,
    LOG_DIR,
]:
    directory.mkdir(parents=True, exist_ok=True)


# ============================================================
# 4. CHECK INPUT FILES
# ============================================================

print("\nSTAGE 12: iPHoP HOST COMPARISON")
print("=" * 65)

input_files = [
    STAGE10_FILE,
    STAGE11_FILE,
    IPHOP_GENUS_FILE,
    IPHOP_GENOME_FILE,
]

for path in input_files:

    check_file(path)

    print("Input found:", path.name)


# ============================================================
# 5. LOAD INPUT TABLES
# ============================================================

print("\nLoading input tables...")

stage10 = pd.read_csv(
    STAGE10_FILE,
    sep="\t",
    low_memory=False
)

stage11 = pd.read_csv(
    STAGE11_FILE,
    sep="\t",
    low_memory=False
)

iphop_genus = pd.read_csv(
    IPHOP_GENUS_FILE,
    low_memory=False
)

iphop_genome = pd.read_csv(
    IPHOP_GENOME_FILE,
    low_memory=False
)

print("Stage 10 records:", len(stage10))
print("Stage 11 high-confidence records:", len(stage11))
print("iPHoP genus rows:", len(iphop_genus))
print("iPHoP genome rows:", len(iphop_genome))


# ============================================================
# 6. VALIDATE REQUIRED COLUMNS
# ============================================================

required_stage10 = {
    "contig_id",
    "phylum_assignment",
    "class_assignment",
    "order_assignment",
    "family_assignment",
    "genus_assignment",
    "species_assignment",
}

required_stage11 = {
    "contig_id",
    "high_confidence_candidate",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
}

required_genus = {
    "Virus",
    "Host genus",
    "Confidence score",
}

required_genome = {
    "Virus",
    "Host genome",
    "Host taxonomy",
    "Main method",
    "Confidence score",
}

for label, dataframe, required in [
    ("Stage 10", stage10, required_stage10),
    ("Stage 11", stage11, required_stage11),
    ("iPHoP genus", iphop_genus, required_genus),
    ("iPHoP genome", iphop_genome, required_genome),
]:

    missing = required - set(dataframe.columns)

    if missing:
        raise ValueError(
            f"{label} missing columns: {sorted(missing)}"
        )


# ============================================================
# 7. VALIDATE CONTIG IDS AND EXPECTED COUNTS
# ============================================================

for label, dataframe in [
    ("Stage 10", stage10),
    ("Stage 11", stage11),
]:

    dataframe["contig_id"] = (
        dataframe["contig_id"].astype(str).str.strip()
    )

    if dataframe["contig_id"].duplicated().any():

        duplicates = dataframe.loc[
            dataframe["contig_id"].duplicated(keep=False),
            "contig_id"
        ].tolist()

        raise ValueError(
            f"Duplicate {label} contigs: {duplicates[:10]}"
        )


if len(stage10) != EXPECTED_STAGE10:
    raise ValueError(
        f"Expected 119 Stage 10 contigs; found {len(stage10)}"
    )

if len(stage11) != EXPECTED_STAGE11:
    raise ValueError(
        f"Expected 11 Stage 11 high-confidence contigs; "
        f"found {len(stage11)}"
    )


flags = (
    stage11["high_confidence_candidate"]
    .astype(str)
    .str.strip()
    .str.lower()
)

if not flags.isin({"true", "1", "yes"}).all():
    raise ValueError(
        "Stage 11 input contains records not marked "
        "as high-confidence candidates."
    )


stage10_ids = set(stage10["contig_id"])
stage11_ids = set(stage11["contig_id"])

if not stage11_ids.issubset(stage10_ids):

    missing = sorted(stage11_ids - stage10_ids)

    raise ValueError(
        f"Stage 11 contigs missing from Stage 10: {missing}"
    )


# ============================================================
# 8. PREPARE iPHoP PREDICTIONS
# ============================================================

print("\nPreparing iPHoP predictions...")

for dataframe in [iphop_genus, iphop_genome]:

    dataframe["contig_id"] = dataframe["Virus"].map(
        get_contig_id
    )

    dataframe["Confidence score"] = pd.to_numeric(
        dataframe["Confidence score"],
        errors="coerce"
    )


iphop_genus["parsed_taxonomy"] = (
    iphop_genus["Host genus"].map(parse_taxonomy)
)

iphop_genome["parsed_taxonomy"] = (
    iphop_genome["Host taxonomy"].map(parse_taxonomy)
)


# ============================================================
# 9. GROUP GENUS-LEVEL PREDICTIONS
# ============================================================

genus_grouped = {}

for contig, group in iphop_genus.groupby("contig_id"):

    group = group.sort_values(
        "Confidence score",
        ascending=False,
        na_position="last"
    )

    genus_grouped[contig] = {
        "count": len(group),
        "top": group.iloc[0],
        "rank_candidates": {
            rank: unique_nonmissing(
                item[rank]
                for item in group["parsed_taxonomy"]
            )
            for rank in RANKS
        },
    }


# ============================================================
# 10. GROUP GENOME-LEVEL PREDICTIONS
# ============================================================

genome_grouped = {}

for contig, group in iphop_genome.groupby("contig_id"):

    group = group.sort_values(
        "Confidence score",
        ascending=False,
        na_position="last"
    )

    genome_grouped[contig] = {
        "count": len(group),
        "top": group.iloc[0],
        "rank_candidates": {
            rank: unique_nonmissing(
                item[rank]
                for item in group["parsed_taxonomy"]
            )
            for rank in RANKS
        },
    }


# ============================================================
# 11. PREPARE STAGE 11 TAXONOMY LOOKUP
# ============================================================

high_confidence_lookup = {}

for _, row in stage11.iterrows():

    contig = row["contig_id"]

    high_confidence_lookup[contig] = {
        rank: parse_plain_taxon(row[rank], rank)
        for rank in RANKS
    }


# ============================================================
# 12. BUILD ALL 119 CONTIG COMPARISONS
# ============================================================

print("\nBuilding all-contig comparison...")

records = []

for _, row in stage10.iterrows():

    contig = row["contig_id"]

    stage10_taxonomy = {
        rank: parse_plain_taxon(
            row[f"{rank}_assignment"],
            rank
        )
        for rank in RANKS
    }

    stage11_present = contig in high_confidence_lookup

    stage11_taxonomy = high_confidence_lookup.get(
        contig,
        {}
    )

    genus_data = genus_grouped.get(contig)
    genome_data = genome_grouped.get(contig)

    genus_candidates = (
        genus_data["rank_candidates"]
        if genus_data
        else {rank: [] for rank in RANKS}
    )

    genome_candidates = (
        genome_data["rank_candidates"]
        if genome_data
        else {rank: [] for rank in RANKS}
    )

    genus_top = genus_data["top"] if genus_data else None
    genome_top = genome_data["top"] if genome_data else None

    record = {
        "contig_id": contig,

        "Stage11_high_confidence_candidate": stage11_present,

        "Stage10_final_host_rank": clean_value(
            row.get("final_host_taxonomic_rank")
        ),

        "Stage10_final_host_taxon": clean_value(
            row.get("final_host_taxon")
        ),

        "iPHoP_genus_output_present": genus_data is not None,

        "iPHoP_genus_prediction_count": (
            genus_data["count"] if genus_data else 0
        ),

        "iPHoP_genome_output_present": genome_data is not None,

        "iPHoP_genome_prediction_count": (
            genome_data["count"] if genome_data else 0
        ),

        "iPHoP_genus_top_confidence": (
            genus_top["Confidence score"]
            if genus_top is not None else None
        ),

        "iPHoP_genus_top_method": (
            clean_value(genus_top.get("List of methods"))
            if genus_top is not None else None
        ),

        "iPHoP_genus_top_taxonomy": (
            clean_value(genus_top["Host genus"])
            if genus_top is not None else None
        ),

        "iPHoP_genome_top_host_genome": (
            clean_value(genome_top["Host genome"])
            if genome_top is not None else None
        ),

        "iPHoP_genome_top_confidence": (
            genome_top["Confidence score"]
            if genome_top is not None else None
        ),

        "iPHoP_genome_top_method": (
            clean_value(genome_top["Main method"])
            if genome_top is not None else None
        ),

        "iPHoP_genome_top_taxonomy": (
            clean_value(genome_top["Host taxonomy"])
            if genome_top is not None else None
        ),
    }

    for rank in RANKS:

        record[f"Stage10_{rank}"] = stage10_taxonomy[rank]

        record[f"Stage11_GTDB_{rank}"] = (
            stage11_taxonomy.get(rank)
            if stage11_present else None
        )

        record[f"iPHoP_genus_any_{rank}"] = join_values(
            genus_candidates[rank]
        )

        record[f"iPHoP_genome_any_{rank}"] = join_values(
            genome_candidates[rank]
        )

        # Any-potential-host comparisons

        record[
            f"Stage10_{rank}_matches_any_iPHoP_genus"
        ] = compare_any(
            stage10_taxonomy[rank],
            genus_candidates[rank]
        )

        record[
            f"Stage10_{rank}_matches_any_iPHoP_genome"
        ] = compare_any(
            stage10_taxonomy[rank],
            genome_candidates[rank]
        )

        record[
            f"Stage11_{rank}_matches_any_iPHoP_genus"
        ] = (
            compare_any(
                stage11_taxonomy.get(rank),
                genus_candidates[rank]
            )
            if stage11_present else None
        )

        record[
            f"Stage11_{rank}_matches_any_iPHoP_genome"
        ] = (
            compare_any(
                stage11_taxonomy.get(rank),
                genome_candidates[rank]
            )
            if stage11_present else None
        )

        # Top-prediction comparisons

        genus_top_rank = (
            genus_top["parsed_taxonomy"][rank]
            if genus_top is not None else None
        )

        genome_top_rank = (
            genome_top["parsed_taxonomy"][rank]
            if genome_top is not None else None
        )

        record[
            f"Stage10_{rank}_matches_top_iPHoP_genus"
        ] = compare_top(
            stage10_taxonomy[rank],
            genus_top_rank
        )

        record[
            f"Stage10_{rank}_matches_top_iPHoP_genome"
        ] = compare_top(
            stage10_taxonomy[rank],
            genome_top_rank
        )

        record[
            f"Stage11_{rank}_matches_top_iPHoP_genus"
        ] = (
            compare_top(
                stage11_taxonomy.get(rank),
                genus_top_rank
            )
            if stage11_present else None
        )

        record[
            f"Stage11_{rank}_matches_top_iPHoP_genome"
        ] = (
            compare_top(
                stage11_taxonomy.get(rank),
                genome_top_rank
            )
            if stage11_present else None
        )

    records.append(record)


comparison = pd.DataFrame(records)

if len(comparison) != EXPECTED_STAGE10:
    raise RuntimeError(
        "All-contig comparison does not contain 119 records."
    )


# ============================================================
# 13. EXTRACT 11 HIGH-CONFIDENCE CANDIDATES
# ============================================================

high_confidence = comparison.loc[
    comparison["Stage11_high_confidence_candidate"]
].copy()

if len(high_confidence) != EXPECTED_STAGE11:
    raise RuntimeError(
        "High-confidence comparison does not contain 11 records."
    )


# ============================================================
# 14. RANK-LEVEL AGREEMENT SUMMARY
# ============================================================

print("\nCalculating rank-level agreement...")

summary_records = []

populations = [
    ("All_119_Stage10_contigs", comparison),
    ("Stage11_11_high_confidence", high_confidence),
]

comparison_types = [
    ("Stage10", "iPHoP_genus", "any"),
    ("Stage10", "iPHoP_genome", "any"),
    ("Stage11", "iPHoP_genus", "any"),
    ("Stage11", "iPHoP_genome", "any"),
    ("Stage10", "iPHoP_genus", "top"),
    ("Stage10", "iPHoP_genome", "top"),
    ("Stage11", "iPHoP_genus", "top"),
    ("Stage11", "iPHoP_genome", "top"),
]

for population_name, population_df in populations:

    for reference, source, prediction_type in comparison_types:

        for rank in RANKS:

            if source == "iPHoP_genus" and rank == "species":
                continue

            column = (
                f"{reference}_{rank}_matches_"
                f"{prediction_type}_{source}"
            )

            matched, mismatched, comparable, percentage = (
                comparison_statistics(population_df[column])
            )

            summary_records.append({
                "population": population_name,
                "reference_taxonomy": reference,
                "iphop_source": source,
                "comparison_type": prediction_type,
                "taxonomic_rank": rank,
                "matches": matched,
                "mismatches": mismatched,
                "comparable_contigs": comparable,
                "agreement_percent": percentage,
            })


summary = pd.DataFrame(summary_records)


# ============================================================
# 15. BUILD MISMATCH TABLE
# ============================================================

mismatch_records = []

for _, row in comparison.iterrows():

    for rank in RANKS:

        for reference, source, prediction_type in comparison_types:

            if source == "iPHoP_genus" and rank == "species":
                continue

            column = (
                f"{reference}_{rank}_matches_"
                f"{prediction_type}_{source}"
            )

            status = row[column]

            # Corrected mismatch condition:
            # Keep only definite False comparisons.
            if pd.isna(status) or bool(status):
                continue

            mismatch_records.append({
                "contig_id": row["contig_id"],

                "population": (
                    "Stage11_high_confidence"
                    if row["Stage11_high_confidence_candidate"]
                    else "Stage10_only"
                ),

                "reference_taxonomy": reference,
                "taxonomic_rank": rank,
                "iphop_source": source,
                "comparison_type": prediction_type,

                "reference_taxon": row.get(
                    f"{reference}_{rank}"
                ),

                "iPHoP_candidate_taxa": row.get(
                    f"{source}_any_{rank}"
                ),

                "iPHoP_top_taxon": row.get(
                    f"{source}_top_taxonomy"
                ),
            })


mismatches = pd.DataFrame(mismatch_records)


# ============================================================
# 16. iPHoP INPUT COVERAGE
# ============================================================

genus_ids = set(
    iphop_genus["contig_id"].dropna()
)

genome_ids = set(
    iphop_genome["contig_id"].dropna()
)

coverage_records = []

for population_name, population_df in populations:

    ids = set(population_df["contig_id"])

    coverage_records.append({
        "population": population_name,
        "total_contigs": len(ids),

        "present_in_iPHoP_genus": len(ids & genus_ids),
        "missing_from_iPHoP_genus": len(ids - genus_ids),

        "present_in_iPHoP_genome": len(ids & genome_ids),
        "missing_from_iPHoP_genome": len(ids - genome_ids),
    })


coverage = pd.DataFrame(coverage_records)


# ============================================================
# 17. SAVE OUTPUT TABLES
# ============================================================

ALL_FILE = (
    OUTPUT_DIR / "stage12_all_119_contigs_comparison.tsv"
)

HIGH_FILE = (
    OUTPUT_DIR / "stage12_11_high_confidence_comparison.tsv"
)

SUMMARY_FILE = (
    OUTPUT_DIR / "stage12_rank_agreement_summary.tsv"
)

MISMATCH_FILE = (
    OUTPUT_DIR / "stage12_mismatch_details.tsv"
)

COVERAGE_FILE = (
    OUTPUT_DIR / "stage12_iphop_input_coverage.tsv"
)

REPORT_FILE = (
    REPORT_DIR / "stage12_iphop_comparison_qc_report.txt"
)

comparison.to_csv(
    ALL_FILE,
    sep="\t",
    index=False
)

high_confidence.to_csv(
    HIGH_FILE,
    sep="\t",
    index=False
)

summary.to_csv(
    SUMMARY_FILE,
    sep="\t",
    index=False
)

mismatches.to_csv(
    MISMATCH_FILE,
    sep="\t",
    index=False
)

coverage.to_csv(
    COVERAGE_FILE,
    sep="\t",
    index=False
)


# ============================================================
# 18. GENERATE QC REPORT
# ============================================================

report = [
    "STAGE 12: iPHoP HOST COMPARISON",
    "=" * 70,
    "",
    "INPUT COUNTS",
    "-" * 70,
    f"Stage 10 contigs: {len(stage10)}",
    f"Stage 11 high-confidence contigs: {len(stage11)}",
    f"iPHoP genus prediction rows: {len(iphop_genus)}",
    f"iPHoP genus unique contigs: {iphop_genus['contig_id'].nunique()}",
    f"iPHoP genome prediction rows: {len(iphop_genome)}",
    f"iPHoP genome unique contigs: {iphop_genome['contig_id'].nunique()}",
    "",
    "POPULATION COVERAGE",
    "-" * 70,
]

for _, row in coverage.iterrows():

    report.append(
        f"{row['population']}: "
        f"{row['total_contigs']} total; "
        f"genus present={row['present_in_iPHoP_genus']}; "
        f"genus missing={row['missing_from_iPHoP_genus']}; "
        f"genome present={row['present_in_iPHoP_genome']}; "
        f"genome missing={row['missing_from_iPHoP_genome']}"
    )


report.extend([
    "",
    "RANK-LEVEL AGREEMENT",
    "-" * 70,
])

for _, row in summary.iterrows():

    pct = (
        f"{row['agreement_percent']:.2f}%"
        if pd.notna(row["agreement_percent"])
        else "N/A"
    )

    report.append(
        f"{row['population']} | "
        f"{row['reference_taxonomy']} | "
        f"{row['iphop_source']} | "
        f"{row['comparison_type']} | "
        f"{row['taxonomic_rank']}: "
        f"{row['matches']}/{row['comparable_contigs']} "
        f"({pct}); mismatches={row['mismatches']}"
    )


report.extend([
    "",
    "MISMATCH TABLE",
    "-" * 70,
    f"Mismatch records: {len(mismatches)}",
    "",
    "INTERPRETATION AND LIMITATIONS",
    "-" * 70,
    "Any-potential-host agreement means the reference taxon",
    "appears among the available iPHoP candidate predictions.",
    "It does not establish experimental host confirmation.",
    "",
    "Top-prediction agreement uses the candidate with the",
    "highest available iPHoP confidence score.",
    "",
    "Agreement percentages use only records with both a reference",
    "taxon and at least one candidate taxon at the compared rank.",
    "Missing taxonomy is not counted as a mismatch.",
    "",
    "Taxon names are compared using case-insensitive exact matching",
    "after replacing underscores with spaces.",
    "No automatic synonym or GTDB/NCBI name harmonisation is applied.",
    "",
    "GTDB and NCBI naming differences may therefore result in",
    "reported mismatches that require separate taxonomy review.",
    "",
    "The iPHoP genus output provides taxonomy through genus level.",
    "Species comparisons use the genome-level output.",
    "",
    "These results measure computational concordance, not",
    "experimental host validation.",
    "",
    "The assembly used a 2 Gb subset of the long-read data.",
    "It should not be treated as equivalent to the paper's",
    "deeper sequencing dataset.",
    "",
    "QC",
    "-" * 70,
    f"Expected Stage 10 contigs: {EXPECTED_STAGE10}",
    f"Observed Stage 10 contigs: {len(stage10)}",
    f"Expected Stage 11 candidates: {EXPECTED_STAGE11}",
    f"Observed Stage 11 candidates: {len(stage11)}",
    f"Stage 11 IDs are a subset of Stage 10: "
    f"{stage11_ids.issubset(stage10_ids)}",
    f"All-contig comparison rows: {len(comparison)}",
    f"High-confidence comparison rows: {len(high_confidence)}",
    "",
    "QC STATUS: PASS",
    "",
    "Original input files were read only.",
    "Outputs were saved in the Stage 12 revision workspace.",
])

REPORT_FILE.write_text(
    "\n".join(report) + "\n"
)


# ============================================================
# 19. FINAL SUMMARY
# ============================================================

print("\n" + "=" * 65)
print("STAGE 12 COMPLETED")
print("=" * 65)

print("Stage 10 contigs:", len(comparison))
print("Stage 11 high-confidence candidates:", len(high_confidence))

print("\niPHoP coverage:")
print(coverage.to_string(index=False))

print("\nAgreement summary:")
print(summary.to_string(index=False))

print("\nMismatch records:", len(mismatches))

print("\nOUTPUT FILES")
print("-" * 65)

for path in [
    ALL_FILE,
    HIGH_FILE,
    SUMMARY_FILE,
    MISMATCH_FILE,
    COVERAGE_FILE,
    REPORT_FILE,
]:
    print(path)

print("\nQC STATUS: PASS")
print("Original input files were not modified.")

