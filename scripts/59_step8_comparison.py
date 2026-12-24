from pathlib import Path
import logging
import sys

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# Project folders
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "Step8_Comparison"
TABLES = OUT / "tables"
FIGURES = OUT / "figures"
LOG = ROOT / "logs" / "59_step8_comparison.log"
VERSIONS = ROOT / "logs" / "59_step8_comparison_versions.txt"

TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    handlers=[
        logging.FileHandler(LOG, mode="a"),
        logging.StreamHandler(sys.stdout)
    ],
    force=True
)
logger = logging.getLogger(__name__)


# Exact input paths
inputs = {
    "Short-read geNomad": ROOT / "results/geNomad_tool/Short_reads_geNomad/[virus summary].tabular",
    "Long-read geNomad": ROOT / "results/geNomad_tool/long_reads_geNomad/virus summary.tabular",
    "Short-read CheckV": ROOT / "results/CheckV geNomad/Short_reads/[Quality summary].tabular",
    "Long-read CheckV": ROOT / "results/CheckV geNomad/Long_reads/[ Quality summary].tabular",
}


def read_input(label, path):
    if not path.is_file():
        raise FileNotFoundError(f"{label} file not found: {path}")
    logger.info("Reading %s: %s", label, path)
    return pd.read_csv(path, sep="\t")


def find_column(df, candidates, label):
    lookup = {str(c).strip().lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]
    raise ValueError(
        f"Required column not found for {label}. "
        f"Available columns: {list(df.columns)}"
    )


try:
    logger.info("Starting Stage 8 comparison")
    logger.info("Project directory: %s", ROOT)

    # Record software versions
    VERSIONS.write_text(
        f"Python: {sys.version.split()[0]}\n"
        f"pandas: {pd.__version__}\n"
        f"matplotlib: {matplotlib.__version__}\n"
    )

    # Read four input files
    sr_geo = read_input("Short-read geNomad", inputs["Short-read geNomad"])
    lr_geo = read_input("Long-read geNomad", inputs["Long-read geNomad"])
    sr_cv = read_input("Short-read CheckV", inputs["Short-read CheckV"])
    lr_cv = read_input("Long-read CheckV", inputs["Long-read CheckV"])

    # Identify geNomad columns
    sr_top_col = find_column(sr_geo, ["topology"], "Short-read topology")
    lr_top_col = find_column(lr_geo, ["topology"], "Long-read topology")
    sr_len_col = find_column(sr_geo, ["length", "contig_length"], "Short-read length")
    lr_len_col = find_column(lr_geo, ["length", "contig_length"], "Long-read length")

    # Figure 1b: phage counts and integrated predictions
    geo_summary = []
    topology_tables = []
    length_tables = []

    for label, df, top_col, len_col in [
        ("Short-read", sr_geo, sr_top_col, sr_len_col),
        ("Long-read", lr_geo, lr_top_col, lr_len_col),
    ]:
        topology = df[top_col].fillna("Not reported").astype(str)
        lengths = pd.to_numeric(df[len_col], errors="coerce").dropna()
        total = len(df)
        integrated = int(topology.str.strip().str.lower().eq("provirus").sum())

        geo_summary.append({
            "assembly": label,
            "total_phage_predictions": total,
            "provirus_predictions": integrated,
            "provirus_percentage": integrated / total * 100 if total else 0,
            "median_length_bp": lengths.median(),
            "mean_length_bp": lengths.mean(),
        })

        counts = topology.value_counts().rename_axis("topology").reset_index(name="count")
        counts.insert(0, "assembly", label)
        topology_tables.append(counts)

        length_tables.append(pd.DataFrame({
            "assembly": label,
            "length_bp": lengths
        }))

    geo_summary_df = pd.DataFrame(geo_summary)
    topology_df = pd.concat(topology_tables, ignore_index=True)
    lengths_df = pd.concat(length_tables, ignore_index=True)

    geo_summary_df.to_csv(TABLES / "geNomad_comparison_summary.csv", index=False)
    topology_df.to_csv(TABLES / "geNomad_topology_counts.csv", index=False)
    lengths_df.to_csv(TABLES / "geNomad_phage_lengths.csv", index=False)

    logger.info("geNomad summary:\n%s", geo_summary_df.to_string(index=False))

    # Figure 1b: counts and integrated percentages
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    labels = geo_summary_df["assembly"].tolist()
    x = range(len(labels))

    axes[0].bar(x, geo_summary_df["total_phage_predictions"])
    axes[0].set_title("Total phage predictions")
    axes[0].set_ylabel("Number of predictions")

    axes[1].bar(x, geo_summary_df["provirus_predictions"])
    axes[1].set_title("Integrated (provirus) predictions")
    axes[1].set_ylabel("Number of predictions")

    axes[2].bar(x, geo_summary_df["provirus_percentage"])
    axes[2].set_title("Integrated predictions (%)")
    axes[2].set_ylabel("Percentage (%)")
    axes[2].set_ylim(0, 100)

    for ax in axes:
        ax.set_xticks(list(x))
        ax.set_xticklabels(labels, rotation=15, ha="right")

    fig.tight_layout()
    fig.savefig(FIGURES / "Fig1b_phage_detection.png", dpi=300)
    fig.savefig(FIGURES / "Fig1b_phage_detection.pdf")
    plt.close(fig)

    # Figure 1c: phage-region length distributions
    fig, ax = plt.subplots(figsize=(7, 5))
    data = [
        lengths_df.loc[lengths_df["assembly"] == label, "length_bp"].values
        for label in ["Short-read", "Long-read"]
    ]
    ax.boxplot(data, tick_labels=["Short-read", "Long-read"], showfliers=False)
    ax.set_yscale("log")
    ax.set_ylabel("Phage-region length (bp, log scale)")
    ax.set_title("Phage-region length comparison")
    fig.tight_layout()
    fig.savefig(FIGURES / "Fig1c_phage_length.png", dpi=300)
    fig.savefig(FIGURES / "Fig1c_phage_length.pdf")
    plt.close(fig)

    # Figure 1e: CheckV quality categories
    quality_tables = []
    quality_order = [
        "Complete", "High-quality", "Medium-quality",
        "Low-quality", "Not-determined"
    ]

    for label, df in [
        ("Short-read", sr_cv),
        ("Long-read", lr_cv),
    ]:
        quality_col = find_column(df, ["checkv_quality"], f"{label} CheckV quality")
        counts = df[quality_col].fillna("Not-determined").value_counts()

        for category in quality_order:
            quality_tables.append({
                "assembly": label,
                "quality": category,
                "count": int(counts.get(category, 0)),
                "percentage": float(counts.get(category, 0)) / len(df) * 100
                if len(df) else 0
            })

    quality_df = pd.DataFrame(quality_tables)
    quality_df.to_csv(TABLES / "CheckV_quality_comparison.csv", index=False)

    quality_pivot = quality_df.pivot(
        index="assembly", columns="quality", values="percentage"
    ).reindex(["Short-read", "Long-read"])
    quality_pivot = quality_pivot[quality_order].fillna(0)

    ax = quality_pivot.plot(
        kind="bar", stacked=True, figsize=(8, 5)
    )
    ax.set_ylabel("Predictions (%)")
    ax.set_xlabel("Assembly type")
    ax.set_title("CheckV quality categories")
    ax.legend(title="CheckV quality", bbox_to_anchor=(1.02, 1), loc="upper left")
    ax.set_ylim(0, 100)
    plt.xticks(rotation=0)
    plt.tight_layout()
    plt.savefig(FIGURES / "Fig1e_checkv_quality.png", dpi=300)
    plt.savefig(FIGURES / "Fig1e_checkv_quality.pdf")
    plt.close()

    logger.info("Stage 8 comparison completed successfully.")
    logger.info("Tables saved in: %s", TABLES)
    logger.info("Figures saved in: %s", FIGURES)
    logger.info("Version record saved in: %s", VERSIONS)

except Exception:
    logger.exception("Stage 8 comparison failed.")
    raise
