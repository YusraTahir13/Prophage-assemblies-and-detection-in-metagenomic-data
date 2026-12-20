
#!/usr/bin/env python3

from pathlib import Path
import sys
import pandas as pd

BASE = Path("/mnt/d/Metagenomics/D02_T2_pilot")
REV = BASE / "revision_Stage10_UniRef50_NCBI"
OUT = REV / "outputs"

CONSENSUS_FILE = OUT / "contig_host_taxonomy_consensus.tsv"
GENE_FILE = OUT / "gene_taxonomy_lineage.tsv"
FINAL_FILE = OUT / "final_host_taxonomy_assignments.tsv"

VALIDATED_FILE = OUT / "host_taxonomy_final_validated.tsv"
REPORT_FILE = OUT / "step6_host_taxonomy_qc_report.txt"

THRESHOLD = 0.50

RANKS = [
    "kingdom", "phylum", "class", "order",
    "family", "genus", "species"
]


def stop(message):
    print(f"\nQC FAILED: {message}")
    sys.exit(1)


def load_table(path):
    if not path.is_file():
        stop(f"Missing input file: {path}")

    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )


def main():

    print("Stage 10 Step 6: Host taxonomy quality control")
    print("=" * 55)

    consensus = load_table(CONSENSUS_FILE)
    genes = load_table(GENE_FILE)
    final = load_table(FINAL_FILE)

    print("Input files: PASS")

    # --------------------------------------------------------
    # 1. Required columns
    # --------------------------------------------------------

    required_consensus = ["contig_id"]

    required_final = [
        "contig_id",
        "final_host_taxonomic_rank",
        "final_host_taxon",
        "final_assignment_status",
        "consensus_threshold",
    ]

    for rank in RANKS:
        required_consensus.extend([
            f"{rank}_assignment",
            f"{rank}_support_fraction",
            f"{rank}_status",
        ])

        required_final.extend([
            f"{rank}_assignment",
            f"{rank}_support_fraction",
            f"{rank}_accepted",
        ])

    for col in required_consensus:
        if col not in consensus.columns:
            stop(f"Consensus column missing: {col}")

    for col in required_final:
        if col not in final.columns:
            stop(f"Final assignment column missing: {col}")

    for col in ["gene_id", "contig_id", "taxid", "mapping_status"]:
        if col not in genes.columns:
            stop(f"Gene lineage column missing: {col}")

    # --------------------------------------------------------
    # 2. Duplicate and missing ID checks
    # --------------------------------------------------------

    for name, table in [
        ("consensus", consensus),
        ("final assignments", final),
    ]:
        if table["contig_id"].duplicated().any():
            stop(f"Duplicate contig IDs in {name}.")

        if table["contig_id"].str.strip().eq("").any():
            stop(f"Empty contig IDs in {name}.")

    if genes["gene_id"].duplicated().any():
        stop("Duplicate gene IDs in gene lineage table.")

    if genes["gene_id"].str.strip().eq("").any():
        stop("Empty gene IDs in gene lineage table.")

    consensus_ids = set(consensus["contig_id"])
    final_ids = set(final["contig_id"])

    if consensus_ids != final_ids:
        missing = sorted(consensus_ids - final_ids)
        extra = sorted(final_ids - consensus_ids)

        stop(
            f"Contig ID mismatch. Missing={missing[:10]}, "
            f"Extra={extra[:10]}"
        )

    print("Contig and gene ID uniqueness: PASS")
    print("Consensus vs final contig matching: PASS")

    # --------------------------------------------------------
    # 3. Prophage-containing contig validation
    # --------------------------------------------------------

    if "prophage_regions" in consensus.columns:

        counts = pd.to_numeric(
            consensus["prophage_regions"],
            errors="coerce"
        )

        if counts.isna().any() or (counts <= 0).any():
            stop("Invalid prophage region counts.")

    # --------------------------------------------------------
    # 4. Threshold and assignment validation
    # --------------------------------------------------------

    failures = []

    for _, row in final.iterrows():

        contig = row["contig_id"]
        accepted_ranks = []
        failed_seen = False

        if float(row["consensus_threshold"]) != THRESHOLD:
            failures.append(
                f"{contig}: incorrect consensus threshold"
            )
            continue

        for rank in RANKS:

            accepted = row[f"{rank}_accepted"] == "yes"
            assignment = row[f"{rank}_assignment"].strip()
            fraction_text = row[f"{rank}_support_fraction"].strip()

            if accepted:

                if failed_seen:
                    failures.append(
                        f"{contig}: hierarchy violation at {rank}"
                    )
                    continue

                if not assignment:
                    failures.append(
                        f"{contig}: accepted {rank} has empty taxon"
                    )
                    continue

                try:
                    fraction = float(fraction_text)
                except (ValueError, TypeError):
                    failures.append(
                        f"{contig}: invalid {rank} support fraction"
                    )
                    continue

                if fraction <= THRESHOLD or fraction > 1:
                    failures.append(
                        f"{contig}: invalid {rank} threshold"
                    )
                    continue

                accepted_ranks.append(rank)

            else:
                if assignment:
                    failures.append(
                        f"{contig}: rejected {rank} has taxon assignment"
                    )

                failed_seen = True

        expected_rank = (
            accepted_ranks[-1] if accepted_ranks else ""
        )

        expected_taxon = (
            row[f"{expected_rank}_assignment"]
            if expected_rank else ""
        )

        if row["final_host_taxonomic_rank"] != expected_rank:
            failures.append(
                f"{contig}: final rank does not match accepted hierarchy"
            )

        if row["final_host_taxon"] != expected_taxon:
            failures.append(
                f"{contig}: final taxon does not match accepted hierarchy"
            )

        expected_status = (
            "assigned" if expected_rank else "unassigned"
        )

        if row["final_assignment_status"] != expected_status:
            failures.append(
                f"{contig}: incorrect final assignment status"
            )

    if failures:
        stop(
            "Assignment validation failed:\n"
            + "\n".join(failures[:20])
        )

    print("Strict >50% threshold validation: PASS")
    print("Taxonomic hierarchy validation: PASS")
    print("Final taxon consistency: PASS")

    # --------------------------------------------------------
    # 5. Compare final assignments with Step 4 consensus
    # --------------------------------------------------------

    consensus_index = consensus.set_index("contig_id")
    final_index = final.set_index("contig_id")

    for contig in final_index.index:

        for rank in RANKS:

            accepted = (
                final_index.loc[contig, f"{rank}_accepted"] == "yes"
            )

            if not accepted:
                continue

            final_taxon = final_index.loc[
                contig, f"{rank}_assignment"
            ]

            consensus_taxon = consensus_index.loc[
                contig, f"{rank}_assignment"
            ]

            consensus_status = consensus_index.loc[
                contig, f"{rank}_status"
            ]

            consensus_fraction = pd.to_numeric(
                consensus_index.loc[
                    contig, f"{rank}_support_fraction"
                ],
                errors="coerce"
            )

            if final_taxon != consensus_taxon:
                stop(
                    f"{contig}: {rank} assignment differs "
                    "from Step 4 consensus"
                )

            if consensus_status != "majority":
                stop(
                    f"{contig}: accepted {rank} lacks majority status"
                )

            if pd.isna(consensus_fraction) or consensus_fraction <= THRESHOLD:
                stop(
                    f"{contig}: Step 4 {rank} consensus "
                    "does not pass strict threshold"
                )

    print("Step 4 vs Step 5 assignment matching: PASS")

    # --------------------------------------------------------
    # 6. Gene lineage checks
    # --------------------------------------------------------

    invalid_gene_status = ~genes["mapping_status"].isin([
        "mapped",
        "unclassified",
        "taxid_missing_or_invalid_lineage",
    ])

    if invalid_gene_status.any():
        stop("Unexpected gene lineage mapping status.")

    gene_contigs = set(genes["contig_id"])
    unknown_gene_contigs = gene_contigs - consensus_ids

    if unknown_gene_contigs:
        stop(
            "Gene lineage table contains contigs absent "
            f"from consensus: {sorted(unknown_gene_contigs)[:10]}"
        )

    gene_status_counts = genes["mapping_status"].value_counts().to_dict()

    print("Gene lineage contig matching: PASS")

    # --------------------------------------------------------
    # 7. Summary and validated output
    # --------------------------------------------------------

    assigned = final[
        final["final_assignment_status"] == "assigned"
    ]

    unassigned = final[
        final["final_assignment_status"] == "unassigned"
    ]

    rank_counts = (
        assigned["final_host_taxonomic_rank"]
        .value_counts()
        .to_dict()
    )

    final.to_csv(
        VALIDATED_FILE,
        sep="\t",
        index=False
    )

    with open(REPORT_FILE, "w") as report:

        report.write(
            "Stage 10 Step 6: Host Taxonomy Quality Control\n"
        )
        report.write("=" * 55 + "\n\n")

        report.write("QC status: PASS\n")
        report.write(f"Consensus threshold: strictly > {THRESHOLD}\n")
        report.write(f"Consensus contigs: {len(consensus)}\n")
        report.write(f"Final assignment contigs: {len(final)}\n")
        report.write(f"Assigned contigs: {len(assigned)}\n")
        report.write(f"Unassigned contigs: {len(unassigned)}\n")
        report.write(f"Gene lineage records: {len(genes)}\n\n")

        report.write("Gene lineage mapping status\n")
        report.write("---------------------------\n")

        for status, count in sorted(gene_status_counts.items()):
            report.write(f"{status}: {count}\n")

        report.write("\nHighest accepted rank distribution\n")
        report.write("----------------------------------\n")

        for rank in RANKS:
            report.write(
                f"{rank}: {rank_counts.get(rank, 0)}\n"
            )

        report.write("\nValidated output\n")
        report.write("----------------\n")
        report.write(f"{VALIDATED_FILE}\n")

    print("\nStage 10 Step 6 completed successfully.")
    print("Overall QC: PASS")
    print(f"Validated contigs: {len(final)}")
    print(f"Assigned: {len(assigned)}")
    print(f"Unassigned: {len(unassigned)}")
    print(f"Validated output: {VALIDATED_FILE}")
    print(f"QC report: {REPORT_FILE}")


if __name__ == "__main__":
    main()

