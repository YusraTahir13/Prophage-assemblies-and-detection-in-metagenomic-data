
#!/usr/bin/env python3

"""
Stage 10 - Step 4
Revised contig-level host taxonomy consensus.

Method:
- Uses retained, non-overlapping host-context CDS genes.
- Selects only prophage-containing contigs.
- Validates exact gene ID matching.
- Preserves original Galaxy taxonomy rank and taxon name.
- Reconstructs NCBI taxonomy lineage using nodes.dmp and names.dmp.
- Excludes TaxID 0 and unresolved TaxIDs from rank denominators.
- Calculates a separate denominator for every taxonomic rank.
- Requires strictly MORE than 50% support.
- Keeps superkingdom and kingdom separate.
- Does not modify original project outputs.
"""

from pathlib import Path
from collections import Counter
import sys
import pandas as pd


# ============================================================
# 1. PROJECT PATHS
# ============================================================

BASE = Path("/mnt/d/Metagenomics/D02_T2_pilot")

REV = BASE / "revision_Stage10_UniRef50_NCBI"

INPUT = REV / "inputs"
OUTPUT = REV / "outputs"

OUTPUT.mkdir(parents=True, exist_ok=True)

METADATA_FILE = INPUT / "retained_CDS_metadata.tsv"
CONTIG_SUMMARY_FILE = INPUT / "contig_filtering_summary.tsv"

TAXONOMY_FILE = (
    INPUT /
    "Galaxy13-[MMseqs2 taxonomy on dataset 12_ Taxonomy Report].tabular"
)

NODES_FILE = INPUT / "nodes.dmp"
NAMES_FILE = INPUT / "names.dmp"

OUT_CONSENSUS = OUTPUT / "contig_host_taxonomy_consensus.tsv"
OUT_GENE_LINEAGE = OUTPUT / "gene_taxonomy_lineage.tsv"
OUT_AUDIT = OUTPUT / "taxonomy_mapping_audit.tsv"
OUT_STATS = OUTPUT / "step4_consensus_statistics.txt"


# ============================================================
# 2. CONFIGURATION
# ============================================================

THRESHOLD = 0.50

RANKS = [
    "superkingdom",
    "kingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

TAXONOMY_COLUMNS = [
    "gene_id",
    "taxid",
    "rank",
    "taxon_name",
]


# ============================================================
# 3. INPUT VALIDATION
# ============================================================

required_files = [
    METADATA_FILE,
    CONTIG_SUMMARY_FILE,
    TAXONOMY_FILE,
    NODES_FILE,
    NAMES_FILE,
]

for file_path in required_files:
    if not file_path.is_file():
        sys.exit(f"ERROR: Required input not found: {file_path}")

print("Input files: PASS")


# ============================================================
# 4. LOAD RETAINED CDS METADATA
# ============================================================

print("Loading retained CDS metadata...")

metadata = pd.read_csv(
    METADATA_FILE,
    sep="\t",
    dtype=str,
).fillna("")

required_metadata = {"gene_id", "contig_id"}

if not required_metadata.issubset(metadata.columns):
    sys.exit(
        "ERROR: Metadata must contain gene_id and contig_id."
    )

if metadata["gene_id"].duplicated().any():
    sys.exit("ERROR: Duplicate gene IDs in metadata.")

if (metadata["gene_id"].str.strip() == "").any():
    sys.exit("ERROR: Empty gene IDs in metadata.")

if (metadata["contig_id"].str.strip() == "").any():
    sys.exit("ERROR: Empty contig IDs in metadata.")

metadata["gene_id"] = metadata["gene_id"].str.strip()
metadata["contig_id"] = metadata["contig_id"].str.strip()

print(f"Retained CDS genes: {len(metadata):,}")


# ============================================================
# 5. LOAD CONTIG FILTERING SUMMARY
# ============================================================

print("Loading contig filtering summary...")

contigs = pd.read_csv(
    CONTIG_SUMMARY_FILE,
    sep="\t",
    dtype=str,
).fillna("")

required_contig_columns = {
    "contig_id",
    "prophage_regions",
}

if not required_contig_columns.issubset(contigs.columns):
    sys.exit(
        "ERROR: Contig summary must contain "
        "contig_id and prophage_regions."
    )

if contigs["contig_id"].duplicated().any():
    sys.exit("ERROR: Duplicate contig IDs in filtering summary.")

contigs["contig_id"] = contigs["contig_id"].str.strip()

if (contigs["contig_id"] == "").any():
    sys.exit("ERROR: Empty contig IDs in filtering summary.")

contigs["prophage_regions"] = pd.to_numeric(
    contigs["prophage_regions"],
    errors="coerce",
)

if contigs["prophage_regions"].isna().any():
    sys.exit("ERROR: Invalid prophage_regions values.")

if (contigs["prophage_regions"] < 0).any():
    sys.exit("ERROR: Negative prophage_regions values.")

metadata_contigs = set(metadata["contig_id"])
summary_contigs = set(contigs["contig_id"])

missing_contigs = metadata_contigs - summary_contigs

if missing_contigs:
    sys.exit(
        "ERROR: Metadata contains contigs absent from filtering "
        f"summary: {len(missing_contigs)}"
    )

# Select only contigs containing at least one prophage region.
contigs = contigs.loc[
    contigs["prophage_regions"] > 0
].copy()

if contigs.empty:
    sys.exit("ERROR: No prophage-containing contigs found.")

contigs = contigs.reset_index(drop=True)

prophage_contig_ids = set(contigs["contig_id"])

print(
    f"Prophage-containing contigs selected: "
    f"{len(contigs):,}"
)


# ============================================================
# 6. LOAD MMSEQS2 TAXONOMY REPORT
# ============================================================

print("Loading Galaxy MMseqs2 taxonomy report...")

taxonomy = pd.read_csv(
    TAXONOMY_FILE,
    sep="\t",
    header=None,
    dtype=str,
    usecols=[0, 1, 2, 3],
).fillna("")

taxonomy.columns = TAXONOMY_COLUMNS

for column in TAXONOMY_COLUMNS:
    taxonomy[column] = taxonomy[column].str.strip()

if taxonomy["gene_id"].duplicated().any():
    sys.exit("ERROR: Duplicate gene IDs in taxonomy report.")

if (taxonomy["gene_id"] == "").any():
    sys.exit("ERROR: Empty gene IDs in taxonomy report.")

if (taxonomy["taxid"] == "").any():
    sys.exit("ERROR: Empty TaxID values in taxonomy report.")

print(f"Taxonomy records: {len(taxonomy):,}")


# ============================================================
# 7. EXACT GENE ID VALIDATION
# ============================================================

metadata_ids = set(metadata["gene_id"])
taxonomy_ids = set(taxonomy["gene_id"])

missing_taxonomy = metadata_ids - taxonomy_ids
extra_taxonomy = taxonomy_ids - metadata_ids

if missing_taxonomy or extra_taxonomy:
    sys.exit(
        "ERROR: Metadata and taxonomy IDs do not match exactly. "
        f"Missing taxonomy={len(missing_taxonomy):,}; "
        f"extra taxonomy={len(extra_taxonomy):,}"
    )

print("Metadata vs taxonomy gene ID matching: PASS")


# ============================================================
# 8. LOAD NCBI NODES
# ============================================================

print("Loading NCBI nodes.dmp...")

nodes = {}

with open(NODES_FILE, "r") as handle:

    for line in handle:

        fields = [x.strip() for x in line.split("|")]

        if len(fields) < 3:
            continue

        taxid = fields[0]
        parent_taxid = fields[1]
        rank = fields[2]

        nodes[taxid] = {
            "parent": parent_taxid,
            "rank": rank,
        }

if not nodes:
    sys.exit("ERROR: No NCBI nodes loaded.")

print(f"NCBI nodes loaded: {len(nodes):,}")


# ============================================================
# 9. LOAD NCBI SCIENTIFIC NAMES
# ============================================================

print("Loading NCBI names.dmp...")

names = {}

with open(NAMES_FILE, "r") as handle:

    for line in handle:

        fields = [x.strip() for x in line.split("|")]

        if len(fields) < 4:
            continue

        taxid = fields[0]
        name = fields[1]
        name_class = fields[3]

        if name_class == "scientific name":
            names[taxid] = name

if not names:
    sys.exit("ERROR: No NCBI scientific names loaded.")

print(f"NCBI scientific names loaded: {len(names):,}")


# ============================================================
# 10. RECONSTRUCT NCBI TAXONOMY LINEAGE
# ============================================================

def get_lineage(taxid):

    lineage = {rank: "" for rank in RANKS}

    if taxid == "0" or taxid not in nodes:
        return lineage, False

    current = taxid
    visited = set()

    while current in nodes:

        if current in visited:
            return lineage, False

        visited.add(current)

        node = nodes[current]
        rank = node["rank"]

        if rank in lineage:
            lineage[rank] = names.get(current, "")

        parent = node["parent"]

        if parent == current:
            break

        if parent not in nodes:
            return lineage, False

        current = parent

    return lineage, True


# ============================================================
# 11. BUILD GENE-LEVEL LINEAGE TABLE
# ============================================================

print("Reconstructing gene taxonomy lineages...")

taxonomy_lookup = taxonomy.set_index("gene_id").to_dict("index")

# Only host-context genes belonging to prophage-containing contigs.
host_metadata = metadata.loc[
    metadata["contig_id"].isin(prophage_contig_ids)
].copy()

gene_lineage_rows = []

missing_taxids = Counter()

unclassified_count = 0
mapped_count = 0
classified_taxid_count = 0

for row in host_metadata.itertuples(index=False):

    gene_id = row.gene_id
    contig_id = row.contig_id

    source_taxonomy = taxonomy_lookup[gene_id]

    taxid = source_taxonomy["taxid"]
    source_rank = source_taxonomy["rank"]
    source_name = source_taxonomy["taxon_name"]

    if taxid == "0":

        unclassified_count += 1

        lineage = {rank: "" for rank in RANKS}

        mapping_status = "unclassified"

    else:

        classified_taxid_count += 1

        lineage, success = get_lineage(taxid)

        if success:

            mapped_count += 1
            mapping_status = "mapped"

        else:

            missing_taxids[taxid] += 1
            mapping_status = "taxid_missing_or_invalid_lineage"

    gene_lineage_rows.append({
        "gene_id": gene_id,
        "contig_id": contig_id,
        "taxid": taxid,
        "source_taxonomy_rank": source_rank,
        "source_taxonomy_name": source_name,
        **lineage,
        "mapping_status": mapping_status,
    })


gene_lineage = pd.DataFrame(gene_lineage_rows)

gene_lineage.to_csv(
    OUT_GENE_LINEAGE,
    sep="\t",
    index=False,
)

print(f"Prophage-associated host-context genes: {len(gene_lineage):,}")


# ============================================================
# 12. TAXONOMY MAPPING AUDIT
# ============================================================

audit_rows = []

for taxid, count in sorted(missing_taxids.items()):

    audit_rows.append({
        "taxid": taxid,
        "gene_records": count,
        "status": "missing_or_invalid_NCBI_lineage",
    })

audit = pd.DataFrame(
    audit_rows,
    columns=[
        "taxid",
        "gene_records",
        "status",
    ],
)

audit.to_csv(
    OUT_AUDIT,
    sep="\t",
    index=False,
)


# ============================================================
# 13. CONTIG-LEVEL CONSENSUS
# ============================================================

print("Calculating contig-level taxonomy consensus...")

lineage_by_contig = {
    contig_id: group
    for contig_id, group in gene_lineage.groupby("contig_id")
}

consensus_rows = []

for contig_row in contigs.itertuples(index=False):

    contig_id = contig_row.contig_id
    prophage_regions = int(contig_row.prophage_regions)

    group = lineage_by_contig.get(contig_id)

    if group is None:
        group = pd.DataFrame(columns=gene_lineage.columns)

    # TaxID != 0 counts as an assigned source TaxID,
    # even if its NCBI lineage cannot be reconstructed.
    classified_host_genes = int(
        (group["taxid"] != "0").sum()
    )

    result = {
        "contig_id": contig_id,
        "prophage_regions": prophage_regions,
        "classified_host_genes": classified_host_genes,
    }

    for rank in RANKS:

        counts = Counter(
            value
            for value in group[rank]
            if value != ""
        )

        denominator = sum(counts.values())

        result[f"{rank}_assignment"] = ""
        result[f"{rank}_support_count"] = 0
        result[f"{rank}_classified_genes"] = denominator
        result[f"{rank}_support_fraction"] = ""
        result[f"{rank}_status"] = "no_classified_genes"

        if denominator == 0:
            continue

        winner, support = counts.most_common(1)[0]

        fraction = support / denominator

        result[f"{rank}_assignment"] = winner
        result[f"{rank}_support_count"] = support
        result[f"{rank}_support_fraction"] = fraction

        if fraction > THRESHOLD:

            result[f"{rank}_status"] = "majority"

        else:

            result[f"{rank}_status"] = "no_majority"

    consensus_rows.append(result)


consensus = pd.DataFrame(consensus_rows)

consensus.to_csv(
    OUT_CONSENSUS,
    sep="\t",
    index=False,
)


# ============================================================
# 14. SUMMARY STATISTICS
# ============================================================

with open(OUT_STATS, "w") as handle:

    handle.write(
        "Stage 10 Step 4: Contig-level host taxonomy consensus\n"
    )

    handle.write(
        "=====================================================\n\n"
    )

    handle.write(f"Consensus threshold: strictly > {THRESHOLD}\n")

    handle.write(
        f"Total retained CDS genes: {len(metadata):,}\n"
    )

    handle.write(
        f"Prophage-containing contigs: {len(contigs):,}\n"
    )

    handle.write(
        f"Prophage-associated host-context genes: "
        f"{len(gene_lineage):,}\n"
    )

    handle.write(
        f"Genes with nonzero TaxID: {classified_taxid_count:,}\n"
    )

    handle.write(
        f"Genes successfully mapped to NCBI lineage: "
        f"{mapped_count:,}\n"
    )

    handle.write(
        f"Unclassified TaxID 0 genes: {unclassified_count:,}\n"
    )

    handle.write(
        f"Genes with missing/invalid NCBI lineage: "
        f"{sum(missing_taxids.values()):,}\n"
    )

    handle.write(
        f"Unique missing/invalid TaxIDs: "
        f"{len(missing_taxids):,}\n\n"
    )

    handle.write("Rank consensus summary\n")
    handle.write("----------------------\n")

    for rank in RANKS:

        majority_count = int(
            (consensus[f"{rank}_status"] == "majority").sum()
        )

        handle.write(
            f"{rank}: {majority_count}/{len(consensus)} "
            f"contigs with majority assignment\n"
        )

    handle.write("\nOutput files\n")
    handle.write("------------\n")
    handle.write(f"{OUT_CONSENSUS}\n")
    handle.write(f"{OUT_GENE_LINEAGE}\n")
    handle.write(f"{OUT_AUDIT}\n")


# ============================================================
# 15. FINAL REPORT
# ============================================================

print("\nStage 10 Step 4 completed successfully.")

print(f"Consensus table: {OUT_CONSENSUS}")
print(f"Gene lineage table: {OUT_GENE_LINEAGE}")
print(f"Taxonomy audit: {OUT_AUDIT}")
print(f"Statistics: {OUT_STATS}")

