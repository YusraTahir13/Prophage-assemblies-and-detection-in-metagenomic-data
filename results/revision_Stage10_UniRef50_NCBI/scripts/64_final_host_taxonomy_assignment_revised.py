
#!/usr/bin/env python3

from pathlib import Path
import sys
import pandas as pd

# ============================================================
# Stage 10 - Step 5
# Final host taxonomy assignment
#
# Uses Step 4 contig-level taxonomy consensus.
# Consensus threshold is STRICTLY greater than 50%.
# Original project files are not modified.
# ============================================================

BASE = Path("/mnt/d/Metagenomics/D02_T2_pilot")

REVISION = BASE / "revision_Stage10_UniRef50_NCBI"
INPUT = REVISION / "outputs"
OUTPUT = REVISION / "outputs"

CONSENSUS_FILE = INPUT / "contig_host_taxonomy_consensus.tsv"
FILTER_FILE = INPUT / "contig_filtering_summary.tsv"

FINAL_FILE = OUTPUT / "final_host_taxonomy_assignments.tsv"
STATS_FILE = OUTPUT / "step5_assignment_statistics.txt"

THRESHOLD = 0.50

RANKS = [
    "kingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]


def stop(message):
    print(f"\nERROR: {message}")
    sys.exit(1)


def main():

    print("Stage 10 Step 5: Final host taxonomy assignment")
    print("=" * 55)

    if not CONSENSUS_FILE.is_file():
        stop(f"Missing consensus file: {CONSENSUS_FILE}")

    print("Loading Step 4 consensus...")
    df = pd.read_csv(
        CONSENSUS_FILE,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

    required = [
        "contig_id",
        "prophage_regions",
        "classified_host_genes",
    ]

    for rank in RANKS:
        required.extend([
            f"{rank}_assignment",
            f"{rank}_support_count",
            f"{rank}_classified_genes",
            f"{rank}_support_fraction",
            f"{rank}_status",
        ])

    missing = [c for c in required if c not in df.columns]

    if missing:
        stop(f"Missing required columns: {missing}")

    if df["contig_id"].duplicated().any():
        duplicates = df.loc[
            df["contig_id"].duplicated(),
            "contig_id"
        ].tolist()
        stop(f"Duplicate contig IDs found: {duplicates[:10]}")

    if df["contig_id"].str.strip().eq("").any():
        stop("Empty contig IDs detected.")

    print(f"Consensus contigs: {len(df):,}")

    # Numeric validation
    for rank in RANKS:
        fraction_col = f"{rank}_support_fraction"
        count_col = f"{rank}_support_count"
        denominator_col = f"{rank}_classified_genes"

        df[fraction_col] = pd.to_numeric(
            df[fraction_col],
            errors="coerce"
        )

        df[count_col] = pd.to_numeric(
            df[count_col],
            errors="coerce"
        )

        df[denominator_col] = pd.to_numeric(
            df[denominator_col],
            errors="coerce"
        )

        invalid_fraction = (
            df[fraction_col].notna()
            & ~df[fraction_col].between(0, 1)
        )

        if invalid_fraction.any():
            stop(f"Invalid support fractions found for {rank}.")

        invalid_counts = (
            df[count_col].fillna(0).lt(0)
            | df[denominator_col].fillna(0).lt(0)
            | (
                df[count_col].fillna(0)
                > df[denominator_col].fillna(0)
            )
        )

        if invalid_counts.any():
            stop(f"Invalid support counts found for {rank}.")

    print("Numeric validation: PASS")

    # --------------------------------------------------------
    # Final hierarchical assignment
    # --------------------------------------------------------

    final_rows = []

    for _, row in df.iterrows():

        result = {
            "contig_id": row["contig_id"],
            "prophage_regions": row["prophage_regions"],
            "classified_host_genes": row["classified_host_genes"],
            "consensus_threshold": THRESHOLD,
            "threshold_rule": "strictly_greater_than_50_percent",
        }

        hierarchy_open = True
        final_rank = ""
        final_taxon = ""

        for rank in RANKS:

            assignment = str(
                row[f"{rank}_assignment"]
            ).strip()

            fraction = row[f"{rank}_support_fraction"]
            status = str(
                row[f"{rank}_status"]
            ).strip()

            support_count = row[f"{rank}_support_count"]
            denominator = row[f"{rank}_classified_genes"]

            accepted = (
                hierarchy_open
                and assignment != ""
                and status == "majority"
                and pd.notna(fraction)
                and fraction > THRESHOLD
            )

            result[f"{rank}_assignment"] = (
                assignment if accepted else ""
            )

            result[f"{rank}_support_count"] = (
                support_count if pd.notna(support_count) else ""
            )

            result[f"{rank}_classified_genes"] = (
                denominator if pd.notna(denominator) else ""
            )

            result[f"{rank}_support_fraction"] = (
                fraction if pd.notna(fraction) else ""
            )

            result[f"{rank}_status"] = status

            result[f"{rank}_accepted"] = (
                "yes" if accepted else "no"
            )

            if accepted:
                final_rank = rank
                final_taxon = assignment
            else:
                hierarchy_open = False

        result["final_host_taxonomic_rank"] = final_rank
        result["final_host_taxon"] = final_taxon

        result["final_assignment_status"] = (
            "assigned" if final_rank else "unassigned"
        )

        final_rows.append(result)

    final_df = pd.DataFrame(final_rows)

    # --------------------------------------------------------
    # Output validation
    # --------------------------------------------------------

    if len(final_df) != len(df):
        stop("Output row count does not match input.")

    if final_df["contig_id"].duplicated().any():
        stop("Duplicate contig IDs in final output.")

    # Verify strict threshold and hierarchy consistency.
    for _, row in final_df.iterrows():

        failed_seen = False

        for rank in RANKS:

            accepted = row[f"{rank}_accepted"] == "yes"
            assignment = str(row[f"{rank}_assignment"]).strip()

            if accepted and failed_seen:
                stop(
                    f"Hierarchy violation in {row['contig_id']} "
                    f"at {rank}."
                )

            if accepted:
                fraction = float(row[f"{rank}_support_fraction"])

                if fraction <= THRESHOLD:
                    stop(
                        f"Threshold violation in {row['contig_id']} "
                        f"at {rank}."
                    )

                if not assignment:
                    stop(
                        f"Accepted rank without taxon in "
                        f"{row['contig_id']} at {rank}."
                    )
            else:
                failed_seen = True

    # --------------------------------------------------------
    # Save final assignments
    # --------------------------------------------------------

    final_df.to_csv(
        FINAL_FILE,
        sep="\t",
        index=False
    )

    assigned = final_df[
        final_df["final_assignment_status"] == "assigned"
    ]

    unassigned = final_df[
        final_df["final_assignment_status"] == "unassigned"
    ]

    rank_counts = (
        assigned["final_host_taxonomic_rank"]
        .value_counts()
        .to_dict()
    )

    with open(STATS_FILE, "w") as f:

        f.write("Stage 10 Step 5: Final host taxonomy assignment\n")
        f.write("=" * 55 + "\n\n")

        f.write(f"Consensus threshold: strictly > {THRESHOLD}\n")
        f.write(f"Total prophage-containing contigs: {len(final_df)}\n")
        f.write(f"Assigned contigs: {len(assigned)}\n")
        f.write(f"Unassigned contigs: {len(unassigned)}\n\n")

        f.write("Highest accepted rank distribution\n")
        f.write("----------------------------------\n")

        for rank in RANKS:
            f.write(
                f"{rank}: {rank_counts.get(rank, 0)}\n"
            )

        f.write("\nOutput files\n")
        f.write("------------\n")
        f.write(f"{FINAL_FILE}\n")

    print("\nStage 10 Step 5 completed successfully.")
    print(f"Total contigs: {len(final_df)}")
    print(f"Assigned: {len(assigned)}")
    print(f"Unassigned: {len(unassigned)}")

    print("\nHighest accepted rank distribution:")
    for rank in RANKS:
        print(f"{rank}: {rank_counts.get(rank, 0)}")

    print(f"\nFinal assignments: {FINAL_FILE}")
    print(f"Statistics: {STATS_FILE}")


if __name__ == "__main__":
    main()

