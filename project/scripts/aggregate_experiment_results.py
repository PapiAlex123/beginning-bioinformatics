from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parent.parent

SAMPLE_SIZES = ["3v3", "4v4", "5v5"]
EXPECTED_REPLICATES = range(1, 101)

OUTPUT_DIR = ROOT / "results" / "aggregation_generated"
FIGURE_DIR = OUTPUT_DIR / "figures"

ALL_REPLICATES_CSV = OUTPUT_DIR / "experiment_results_all_replicates.csv"
SUMMARY_CSV = OUTPUT_DIR / "experiment_summary_by_sample_size.csv"
PRESENTATION_CSV = OUTPUT_DIR / "experiment_presentation_summary.csv"
REPORT_TXT = OUTPUT_DIR / "experiment_aggregation_report.txt"

REQUIRED_FIELDS = [
    "shared_gene_universe",
    "pydeseq2_significant",
    "inmoose_significant",
    "shared_significant",
    "pydeseq2_only",
    "inmoose_only",
    "union_significant",
    "jaccard_similarity",
    "pearson_log2fc_correlation",
    "spearman_log2fc_correlation",
    "direction_agreement",
    "genes_for_log2fc_correlation",
    "genes_for_direction_agreement",
    "sample_size_per_group",
    "replicate",
]

METRICS = [
    "jaccard_similarity",
    "pearson_log2fc_correlation",
    "spearman_log2fc_correlation",
    "direction_agreement",
    "pydeseq2_significant",
    "inmoose_significant",
    "shared_significant",
    "union_significant",
    "shared_gene_universe",
]

METRIC_LABELS = {
    "jaccard_similarity": "Jaccard Similarity",
    "pearson_log2fc_correlation": "Pearson LFC Correlation",
    "spearman_log2fc_correlation": "Spearman LFC Correlation",
    "direction_agreement": "Direction Agreement",
    "pydeseq2_significant": "PyDESeq2 Significant Genes",
    "inmoose_significant": "InMoose Significant Genes",
    "shared_significant": "Shared Significant Genes",
    "union_significant": "Union Significant Genes",
    "shared_gene_universe": "Shared Gene Universe",
}


# ============================================================
# DATA COLLECTION
# ============================================================

def load_results(data_root: Path = ROOT):
    records = []
    missing_files = []
    invalid_files = []
    warnings = []

    for sample_size in SAMPLE_SIZES:
        sample_dir = data_root / sample_size

        if not sample_dir.exists():
            warnings.append(f"Missing sample-size directory: {sample_dir}")
            continue

        for replicate in EXPECTED_REPLICATES:
            replicate_dir = sample_dir / f"replicate_{replicate}"

            json_file = (
                replicate_dir
                / f"agreement_summary_{sample_size}_rep{replicate}.json"
            )

            if not json_file.exists():
                missing_files.append(
                    f"{sample_size} replicate {replicate}: "
                    f"{json_file}"
                )
                continue

            try:
                with open(json_file, "r", encoding="utf-8") as f:
                    data = json.load(f)

                missing_fields = [
                    field for field in REQUIRED_FIELDS
                    if field not in data
                ]

                if missing_fields:
                    invalid_files.append(
                        f"{json_file}: missing fields {missing_fields}"
                    )
                    continue

                # Validate identifiers against expected folder
                if data["sample_size_per_group"] != int(sample_size[0]):
                    invalid_files.append(
                        f"{json_file}: sample size mismatch"
                    )
                    continue

                if data["replicate"] != replicate:
                    invalid_files.append(
                        f"{json_file}: replicate number mismatch"
                    )
                    continue

                record = {
                    "sample_size": sample_size,
                    "replicate": replicate,
                    "source_file": str(json_file),
                }

                for field in REQUIRED_FIELDS:
                    record[field] = data[field]

                records.append(record)

            except json.JSONDecodeError as e:
                invalid_files.append(
                    f"{json_file}: invalid JSON ({e})"
                )

            except Exception as e:
                invalid_files.append(
                    f"{json_file}: unexpected error ({e})"
                )

    df = pd.DataFrame(records)

    if not df.empty:
        df["sample_size"] = pd.Categorical(
            df["sample_size"],
            categories=SAMPLE_SIZES,
            ordered=True,
        )

        df = df.sort_values(
            ["sample_size", "replicate"]
        ).reset_index(drop=True)

    return df, missing_files, invalid_files, warnings


# ============================================================
# SUMMARY STATISTICS
# ============================================================

def calculate_summary(df):
    summary_rows = []

    for sample_size in SAMPLE_SIZES:
        subset = df[df["sample_size"] == sample_size]

        if subset.empty:
            continue

        row = {
            "sample_size": sample_size,
            "completed_replicates": len(subset),
        }

        for metric in METRICS:
            values = pd.to_numeric(
                subset[metric],
                errors="coerce"
            ).dropna()

            if len(values) == 0:
                row[f"{metric}_mean"] = None
                row[f"{metric}_sd"] = None
                row[f"{metric}_median"] = None
                row[f"{metric}_min"] = None
                row[f"{metric}_max"] = None
                continue

            row[f"{metric}_mean"] = values.mean()

            row[f"{metric}_sd"] = (
                values.std(ddof=1)
                if len(values) > 1
                else 0.0
            )

            row[f"{metric}_median"] = values.median()
            row[f"{metric}_min"] = values.min()
            row[f"{metric}_max"] = values.max()

        summary_rows.append(row)

    return pd.DataFrame(summary_rows)


# ============================================================
# PRESENTATION SUMMARY
# ============================================================

def create_presentation_summary(summary):
    rows = []

    for _, row in summary.iterrows():
        result = {
            "Sample Size": row["sample_size"],
            "Completed Replicates": row["completed_replicates"],
        }

        metrics = [
            "jaccard_similarity",
            "pearson_log2fc_correlation",
            "spearman_log2fc_correlation",
            "direction_agreement",
        ]

        for metric in metrics:
            mean_value = row[f"{metric}_mean"]
            sd_value = row[f"{metric}_sd"]

            result[f"{metric}_mean"] = mean_value
            result[f"{metric}_sd"] = sd_value

            if pd.notna(mean_value) and pd.notna(sd_value):
                result[f"{metric}_mean_SD"] = (
                    f"{mean_value:.4f} ± {sd_value:.4f}"
                )
            else:
                result[f"{metric}_mean_SD"] = "N/A"

        result["Mean PyDESeq2 Significant Genes"] = (
            row["pydeseq2_significant_mean"]
        )

        result["Mean InMoose Significant Genes"] = (
            row["inmoose_significant_mean"]
        )

        result["Mean Shared Significant Genes"] = (
            row["shared_significant_mean"]
        )

        result["Mean Union Significant Genes"] = (
            row["union_significant_mean"]
        )

        rows.append(result)

    return pd.DataFrame(rows)


# ============================================================
# PLOTTING HELPERS
# ============================================================

def get_plot_data(df, metric):
    means = []
    stds = []
    values_by_size = []

    for sample_size in SAMPLE_SIZES:
        subset = df[df["sample_size"] == sample_size]

        values = pd.to_numeric(
            subset[metric],
            errors="coerce"
        ).dropna()

        values_by_size.append(values)

        if len(values) == 0:
            means.append(float("nan"))
            stds.append(float("nan"))
        else:
            means.append(values.mean())

            stds.append(
                values.std(ddof=1)
                if len(values) > 1
                else 0.0
            )

    return means, stds, values_by_size


def create_plots(df):
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)

    x_positions = range(len(SAMPLE_SIZES))

    # --------------------------------------------------------
    # 1. Jaccard similarity: replicate points + mean and SD
    # --------------------------------------------------------

    metric = "jaccard_similarity"
    means, stds, values_by_size = get_plot_data(df, metric)

    fig, ax = plt.subplots(figsize=(9, 6))

    for i, values in enumerate(values_by_size):
        if len(values) > 0:
            ax.scatter(
                [i] * len(values),
                values,
                alpha=0.35,
                s=25,
                label="Individual replicates" if i == 0 else None,
            )

    ax.errorbar(
        list(x_positions),
        means,
        yerr=stds,
        fmt="o-",
        capsize=5,
        linewidth=2.5,
        markersize=8,
        label="Mean ± SD",
    )

    ax.set_xticks(list(x_positions))
    ax.set_xticklabels(SAMPLE_SIZES)
    ax.set_xlabel("Biological Replicates per Group")
    ax.set_ylabel("Jaccard Similarity")
    ax.set_title("Differential Expression Method Agreement\nJaccard Similarity Across Sample Sizes")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()

    fig.savefig(
        FIGURE_DIR / "jaccard_by_sample_size.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # --------------------------------------------------------
    # 2. Pearson and Spearman correlation
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 6))

    for metric, label in [
        ("pearson_log2fc_correlation", "Pearson"),
        ("spearman_log2fc_correlation", "Spearman"),
    ]:
        means, stds, _ = get_plot_data(df, metric)

        ax.errorbar(
            list(x_positions),
            means,
            yerr=stds,
            fmt="o-",
            capsize=5,
            linewidth=2.5,
            markersize=7,
            label=f"{label} Mean ± SD",
        )

    ax.set_xticks(list(x_positions))
    ax.set_xticklabels(SAMPLE_SIZES)
    ax.set_xlabel("Biological Replicates per Group")
    ax.set_ylabel("Correlation")
    ax.set_title("Log2 Fold-Change Agreement Across Sample Sizes")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()

    fig.savefig(
        FIGURE_DIR / "correlations_by_sample_size.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # --------------------------------------------------------
    # 3. Significant gene counts
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(10, 6))

    metrics = [
        ("pydeseq2_significant", "PyDESeq2"),
        ("inmoose_significant", "InMoose"),
    ]

    width = 0.35

    for index, (metric, label) in enumerate(metrics):
        means, stds, _ = get_plot_data(df, metric)

        offset = (
            -width / 2
            if index == 0
            else width / 2
        )

        ax.bar(
            [x + offset for x in x_positions],
            means,
            width=width,
            yerr=stds,
            capsize=4,
            label=f"{label} Mean ± SD",
        )

    ax.set_xticks(list(x_positions))
    ax.set_xticklabels(SAMPLE_SIZES)
    ax.set_xlabel("Biological Replicates per Group")
    ax.set_ylabel("Number of Significant Genes")
    ax.set_title("Significant Gene Detection Across Sample Sizes")
    ax.grid(axis="y", alpha=0.3)
    ax.legend()
    fig.tight_layout()

    fig.savefig(
        FIGURE_DIR / "significant_gene_counts.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # --------------------------------------------------------
    # 4. Jaccard variability boxplot
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 6))

    box_data = [
        values.tolist()
        for values in values_by_size
        if len(values) > 0
    ]

    box_labels = [
        SAMPLE_SIZES[i]
        for i, values in enumerate(values_by_size)
        if len(values) > 0
    ]

    ax.boxplot(
        box_data,
        tick_labels=box_labels,
        showmeans=True,
    )

    ax.set_xlabel("Biological Replicates per Group")
    ax.set_ylabel("Jaccard Similarity")
    ax.set_title("Replicate Variability in Jaccard Similarity")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()

    fig.savefig(
        FIGURE_DIR / "jaccard_variability_boxplot.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)

    # --------------------------------------------------------
    # 5. Correlation variability boxplots
    # --------------------------------------------------------

    for metric, label in [
        ("pearson_log2fc_correlation", "Pearson"),
        ("spearman_log2fc_correlation", "Spearman"),
    ]:
        _, _, values_by_size = get_plot_data(df, metric)

        box_data = [
            values.tolist()
            for values in values_by_size
            if len(values) > 0
        ]

        box_labels = [
            SAMPLE_SIZES[i]
            for i, values in enumerate(values_by_size)
            if len(values) > 0
        ]

        fig, ax = plt.subplots(figsize=(9, 6))

        ax.boxplot(
            box_data,
            tick_labels=box_labels,
            showmeans=True,
        )

        ax.set_xlabel("Biological Replicates per Group")
        ax.set_ylabel("Correlation")
        ax.set_title(f"Replicate Variability in {label} LFC Correlation")
        ax.grid(axis="y", alpha=0.3)
        fig.tight_layout()

        filename = f"{label.lower()}_variability_boxplot.png"

        fig.savefig(
            FIGURE_DIR / filename,
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)


# ============================================================
# TEXT REPORT
# ============================================================

def generate_report(
    df,
    summary,
    missing_files,
    invalid_files,
    warnings,
):
    lines = []

    lines.append("=" * 70)
    lines.append("SPACEFLIGHT DIFFERENTIAL EXPRESSION EXPERIMENT AGGREGATION REPORT")
    lines.append("=" * 70)
    lines.append("")

    lines.append("DATA SOURCE")
    lines.append("-" * 70)
    lines.append("Existing experiment agreement-summary JSON files.")
    lines.append("No differential-expression analyses were rerun.")
    lines.append("Legacy pilot results were excluded.")
    lines.append("")

    lines.append("COMPLETION STATUS")
    lines.append("-" * 70)

    for sample_size in SAMPLE_SIZES:
        count = (
            len(df[df["sample_size"] == sample_size])
            if not df.empty
            else 0
        )

        lines.append(
            f"{sample_size}: {count}/100 completed replicates"
        )

    lines.append(
        f"TOTAL: {len(df)}/300 standardized experiments completed"
    )
    lines.append("")

    lines.append("SUMMARY STATISTICS")
    lines.append("-" * 70)

    if not summary.empty:
        for _, row in summary.iterrows():
            lines.append("")
            lines.append(
                f"Sample size: {row['sample_size']} "
                f"({row['completed_replicates']} replicates)"
            )

            for metric in METRICS:
                mean_value = row[f"{metric}_mean"]
                sd_value = row[f"{metric}_sd"]
                median_value = row[f"{metric}_median"]
                min_value = row[f"{metric}_min"]
                max_value = row[f"{metric}_max"]

                lines.append(
                    f"  {metric}: "
                    f"mean={mean_value:.6f}, "
                    f"SD={sd_value:.6f}, "
                    f"median={median_value:.6f}, "
                    f"min={min_value:.6f}, "
                    f"max={max_value:.6f}"
                )

    lines.append("")
    lines.append("FILE VALIDATION")
    lines.append("-" * 70)
    lines.append(f"Missing summaries: {len(missing_files)}")
    lines.append(f"Invalid summaries: {len(invalid_files)}")
    lines.append(f"Warnings: {len(warnings)}")
    lines.append("")

    if missing_files:
        lines.append("MISSING FILES:")
        for item in missing_files:
            lines.append(f"  - {item}")
        lines.append("")

    if invalid_files:
        lines.append("INVALID FILES:")
        for item in invalid_files:
            lines.append(f"  - {item}")
        lines.append("")

    if warnings:
        lines.append("WARNINGS:")
        for item in warnings:
            lines.append(f"  - {item}")
        lines.append("")

    lines.append("INTERPRETATION NOTES")
    lines.append("-" * 70)
    lines.append(
        "Mean and SD describe variability across repeated subsampling experiments."
    )
    lines.append(
        "Correlation measures agreement between estimated log2 fold changes, "
        "not biological accuracy."
    )
    lines.append(
        "Jaccard similarity measures overlap between the two methods' "
        "significant-gene sets."
    )
    lines.append(
        "A method detecting more significant genes should not automatically "
        "be interpreted as more accurate."
    )
    lines.append(
        "Direction agreement is calculated from genes significant in at least "
        "one method, as defined in the original replicate summaries."
    )
    lines.append("")

    lines.append("=" * 70)

    REPORT_TXT.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )


# ============================================================
# CHECK MODE
# ============================================================

def check_mode(
    df,
    missing_files,
    invalid_files,
    warnings,
):
    print("\n" + "=" * 60)
    print("EXPERIMENT AGGREGATION CHECK")
    print("=" * 60)

    for sample_size in SAMPLE_SIZES:
        count = (
            len(df[df["sample_size"] == sample_size])
            if not df.empty
            else 0
        )

        print(
            f"{sample_size}: {count}/100 valid summaries found"
        )

    print(f"\nTotal valid summaries: {len(df)}/300")
    print(f"Missing summaries: {len(missing_files)}")
    print(f"Invalid summaries: {len(invalid_files)}")
    print(f"Warnings: {len(warnings)}")

    if invalid_files:
        print("\nINVALID FILES:")
        for item in invalid_files:
            print(f"  {item}")

    if warnings:
        print("\nWARNINGS:")
        for item in warnings:
            print(f"  {item}")

    print("\nCheck mode complete. No output files generated.")


# ============================================================
# MAIN
# ============================================================

def main():
    global ALL_REPLICATES_CSV
    global FIGURE_DIR
    global OUTPUT_DIR
    global PRESENTATION_CSV
    global REPORT_TXT
    global SUMMARY_CSV

    parser = argparse.ArgumentParser(
        description=(
            "Aggregate existing subsampling experiment results "
            "without rerunning differential expression."
        )
    )

    parser.add_argument(
        "--data-root",
        type=Path,
        default=ROOT,
        help="Folder containing the 3v3, 4v4, and 5v5 replicate folders.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "results" / "aggregation_generated",
        help="Folder for newly generated summaries, report, and figures.",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Validate available summaries only; do not generate outputs.",
    )

    args = parser.parse_args()
    data_root = args.data_root.resolve()
    OUTPUT_DIR = args.output_dir.resolve()
    FIGURE_DIR = OUTPUT_DIR / "figures"
    ALL_REPLICATES_CSV = OUTPUT_DIR / "experiment_results_all_replicates.csv"
    SUMMARY_CSV = OUTPUT_DIR / "experiment_summary_by_sample_size.csv"
    PRESENTATION_CSV = OUTPUT_DIR / "experiment_presentation_summary.csv"
    REPORT_TXT = OUTPUT_DIR / "experiment_aggregation_report.txt"

    print("Loading experiment summaries...")
    print("Pilot data will be excluded.")
    print(f"Reading replicate folders from: {data_root}")

    df, missing_files, invalid_files, warnings = load_results(data_root)

    if args.check:
        check_mode(
            df,
            missing_files,
            invalid_files,
            warnings,
        )
        return

    if df.empty:
        print("ERROR: No valid experiment summaries were found.")
        sys.exit(1)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # Save replicate-level data
    df.to_csv(
        ALL_REPLICATES_CSV,
        index=False,
    )

    print(f"Saved: {ALL_REPLICATES_CSV}")

    # Summary statistics
    summary = calculate_summary(df)

    summary.to_csv(
        SUMMARY_CSV,
        index=False,
    )

    print(f"Saved: {SUMMARY_CSV}")

    # Presentation-friendly summary
    presentation_summary = create_presentation_summary(summary)

    presentation_summary.to_csv(
        PRESENTATION_CSV,
        index=False,
    )

    print(f"Saved: {PRESENTATION_CSV}")

    # Generate plots
    print("Generating figures...")

    create_plots(df)

    print(f"Figures saved in: {FIGURE_DIR}")

    # Generate report
    generate_report(
        df,
        summary,
        missing_files,
        invalid_files,
        warnings,
    )

    print(f"Saved: {REPORT_TXT}")

    # Final completion message
    print("\n" + "=" * 60)
    print("AGGREGATION COMPLETE")
    print("=" * 60)

    for sample_size in SAMPLE_SIZES:
        count = len(df[df["sample_size"] == sample_size])

        print(
            f"{sample_size}: {count}/100 completed"
        )

    print(f"Total: {len(df)}/300 completed")
    print(f"Missing: {len(missing_files)}")
    print(f"Invalid: {len(invalid_files)}")
    print("\nGenerated files:")
    print(f"  - {ALL_REPLICATES_CSV.name}")
    print(f"  - {SUMMARY_CSV.name}")
    print(f"  - {PRESENTATION_CSV.name}")
    print(f"  - {REPORT_TXT.name}")
    print(f"  - {FIGURE_DIR}")


if __name__ == "__main__":
    main()