#!/usr/bin/env python
"""Sequential runner for the GLDS-104 differential-expression subsampling study."""

from __future__ import annotations

import argparse
import csv
import importlib.metadata
import importlib.util
import json
import logging
import math
import os
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd


EXPECTED_GENE_COUNT = 57_186
EXPECTED_SAMPLE_COUNT = 12
EXPECTED_REPLICATES_PER_SIZE = 100
CONDITIONS = ("Ground.Control", "Space.Flight")
ALPHA = 0.05
COMPARISON_COLUMNS = (
    "gene_id",
    "baseMean",
    "log2FoldChange_pydeseq",
    "pvalue_pydeseq",
    "log2FoldChange_inmoose",
    "pvalue_inmoose",
    "padj_pydeseq_shared",
    "padj_inmoose_shared",
    "significant_pydeseq",
    "significant_inmoose",
    "direction_agrees",
)
R_SCRIPT_TEXT = r'''suppressPackageStartupMessages(library(edgeR))

counts <- read.csv(
    "counts_for_TMM.csv",
    row.names = 1,
    check.names = FALSE
)
counts <- as.matrix(counts)
storage.mode(counts) <- "numeric"

if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts))) {
    stop("TMM input must contain finite, nonnegative integer counts.")
}

dge <- DGEList(counts = counts)
dge <- calcNormFactors(dge, method = "TMM")

tmm_factors <- data.frame(
    sample = rownames(dge$samples),
    TMM_factor = dge$samples$norm.factors
)
write.csv(tmm_factors, "TMM_factors.csv", row.names = FALSE)
print(tmm_factors)
cat("Geometric mean:", exp(mean(log(tmm_factors$TMM_factor))), "\n")
'''


@dataclass(frozen=True)
class Experiment:
    sample_size: int
    replicate: int
    ground_samples: tuple[str, ...]
    flight_samples: tuple[str, ...]
    all_samples: tuple[str, ...]

    @property
    def label(self) -> str:
        return f"{self.sample_size}v{self.sample_size}_rep{self.replicate}"

    @property
    def output_directory_name(self) -> str:
        return f"replicate_{self.replicate}"


@dataclass
class ProjectInputs:
    counts: pd.DataFrame
    metadata: pd.DataFrame
    plan: dict[tuple[int, int], Experiment]


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _safe_replace(path: Path, writer: Callable[[Path], None]) -> None:
    """Write in the destination directory and publish without replacing a file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing file: {path}")
    handle = tempfile.NamedTemporaryFile(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
        delete=False,
    )
    temp_path = Path(handle.name)
    handle.close()
    try:
        writer(temp_path)
        temp_path.rename(path)
    finally:
        temp_path.unlink(missing_ok=True)


def _write_json(path: Path, payload: dict[str, Any], *, replace: bool = False) -> None:
    if replace:
        path.parent.mkdir(parents=True, exist_ok=True)
        handle = tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            prefix=f".{path.name}.",
            suffix=".tmp",
            dir=path.parent,
            delete=False,
        )
        temp_path = Path(handle.name)
        try:
            with handle:
                json.dump(payload, handle, indent=2, allow_nan=False)
                handle.write("\n")
            temp_path.replace(path)
        finally:
            temp_path.unlink(missing_ok=True)
        return

    _safe_replace(
        path,
        lambda temp_path: temp_path.write_text(
            json.dumps(payload, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
        ),
    )


def _parse_sample_ids(value: str, column: str, row_number: int) -> tuple[str, ...]:
    samples = tuple(item.strip() for item in value.split(";") if item.strip())
    if not samples:
        raise ValueError(f"Plan row {row_number}: {column} is empty.")
    if len(samples) != len(set(samples)):
        raise ValueError(f"Plan row {row_number}: {column} contains duplicate samples.")
    return samples


def _load_plan(path: Path, metadata: pd.DataFrame, count_samples: set[str]) -> dict[tuple[int, int], Experiment]:
    required = {
        "sample_size_per_group",
        "replicate",
        "ground_samples",
        "flight_samples",
        "all_samples",
    }
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"Subsampling plan is missing columns: {sorted(required)}")
        rows = list(reader)

    if len(rows) != EXPECTED_REPLICATES_PER_SIZE * 3:
        raise ValueError(
            f"Expected 300 plan rows (100 each for 3v3, 4v4, and 5v5); found {len(rows)}."
        )

    condition_by_sample = metadata["condition"].to_dict()
    plan: dict[tuple[int, int], Experiment] = {}
    for row_number, row in enumerate(rows, start=2):
        try:
            sample_size = int(row["sample_size_per_group"])
            replicate = int(row["replicate"])
        except (TypeError, ValueError) as error:
            raise ValueError(f"Plan row {row_number}: invalid size or replicate.") from error
        if sample_size not in (3, 4, 5) or not 1 <= replicate <= EXPECTED_REPLICATES_PER_SIZE:
            raise ValueError(f"Plan row {row_number}: unsupported size or replicate.")
        key = (sample_size, replicate)
        if key in plan:
            raise ValueError(f"Plan row {row_number}: duplicate experiment {key}.")

        ground = _parse_sample_ids(row["ground_samples"], "ground_samples", row_number)
        flight = _parse_sample_ids(row["flight_samples"], "flight_samples", row_number)
        all_samples = _parse_sample_ids(row["all_samples"], "all_samples", row_number)
        if len(ground) != sample_size or len(flight) != sample_size:
            raise ValueError(f"Plan row {row_number}: group sample count does not match size.")
        if all_samples != ground + flight:
            raise ValueError(f"Plan row {row_number}: all_samples does not match group order.")
        for sample in ground:
            if sample not in count_samples or condition_by_sample.get(sample) != CONDITIONS[0]:
                raise ValueError(
                    f"Plan row {row_number}: ground sample {sample!r} is absent or misclassified."
                )
        for sample in flight:
            if sample not in count_samples or condition_by_sample.get(sample) != CONDITIONS[1]:
                raise ValueError(
                    f"Plan row {row_number}: flight sample {sample!r} is absent or misclassified."
                )

        plan[key] = Experiment(sample_size, replicate, ground, flight, all_samples)

    for sample_size in (3, 4, 5):
        expected = {(sample_size, rep) for rep in range(1, EXPECTED_REPLICATES_PER_SIZE + 1)}
        actual = {key for key in plan if key[0] == sample_size}
        if actual != expected:
            raise ValueError(f"Plan must contain replicates 1-100 for {sample_size}v{sample_size}.")
    return plan


def _default_plan_path(project_root: Path) -> Path:
    results_plan = project_root / "results" / "subsampling_plan.csv"
    if results_plan.is_file():
        return results_plan
    return project_root / "subsampling_plan.csv"


def _load_inputs(project_root: Path, args: argparse.Namespace) -> ProjectInputs:
    counts_path = args.counts or project_root / "bio_pro_datas" / (
        "GLDS-104_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv"
    )
    metadata_path = args.metadata or project_root / "GLDS-104_rna_seq_SampleTable_GLbulkRNAseq.csv"
    plan_path = args.plan or _default_plan_path(project_root)
    for path in (counts_path, metadata_path, plan_path):
        if not path.is_file():
            raise FileNotFoundError(f"Required input does not exist: {path}")

    counts = pd.read_csv(counts_path, index_col=0)
    counts.index = counts.index.astype(str)
    counts.index.name = "gene_id"
    if counts.shape != (EXPECTED_GENE_COUNT, EXPECTED_SAMPLE_COUNT):
        raise ValueError(
            f"Counts must be {EXPECTED_GENE_COUNT} genes by {EXPECTED_SAMPLE_COUNT} samples; "
            f"found {counts.shape[0]} by {counts.shape[1]}."
        )
    if counts.index.has_duplicates or counts.columns.has_duplicates:
        raise ValueError("Counts contain duplicate gene IDs or sample columns.")
    if counts.index.isna().any() or any(not str(gene).strip() for gene in counts.index):
        raise ValueError("Counts contain empty gene IDs.")
    try:
        count_values = counts.to_numpy(dtype=np.float64)
    except (TypeError, ValueError) as error:
        raise ValueError("Counts contain non-numeric values.") from error
    if (
        not np.isfinite(count_values).all()
        or (count_values < 0).any()
        or not np.equal(count_values, np.floor(count_values)).all()
    ):
        raise ValueError("STAR counts must be finite, nonnegative integer values.")
    if count_values.max(initial=0) > np.iinfo(np.int64).max:
        raise ValueError("A count exceeds the supported int64 range.")
    counts = counts.astype(np.int64)

    metadata = pd.read_csv(metadata_path, index_col=0)
    metadata.index = metadata.index.astype(str)
    if metadata.shape[0] != EXPECTED_SAMPLE_COUNT or "condition" not in metadata.columns:
        raise ValueError("Metadata must contain 12 samples and a 'condition' column.")
    if metadata.index.has_duplicates or metadata["condition"].isna().any():
        raise ValueError("Metadata contains duplicate sample IDs or missing conditions.")
    if set(metadata["condition"]) != set(CONDITIONS):
        raise ValueError(f"Metadata conditions must be exactly {list(CONDITIONS)}.")
    if set(counts.columns) != set(metadata.index):
        raise ValueError("Count-table samples and metadata sample IDs do not match.")
    metadata = metadata.loc[counts.columns, ["condition"]].copy()

    plan = _load_plan(Path(plan_path), metadata, set(counts.columns))
    return ProjectInputs(counts, metadata, plan)


def _run_r_preflight(rscript: Path) -> dict[str, str]:
    if not rscript.is_file():
        raise FileNotFoundError(f"Rscript executable does not exist: {rscript}")
    r_code = (
        'required <- c("edgeR", "limma", "statmod"); '
        "missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]; "
        'if (length(missing)) { stop(paste("Missing R packages:", paste(missing, collapse=", "))) }; '
        'cat("R=", as.character(getRversion()), "\\n", sep=""); '
        'for (p in required) cat(p, "=", as.character(packageVersion(p)), "\\n", sep="")'
    )
    result = subprocess.run(
        [str(rscript), "--vanilla", "-e", r_code],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if result.returncode:
        raise RuntimeError(
            "R package preflight failed:\n"
            f"{result.stdout.strip()}\n{result.stderr.strip()}".strip()
        )
    versions: dict[str, str] = {}
    for line in result.stdout.splitlines():
        if "=" in line:
            name, version = line.split("=", 1)
            versions[name.strip()] = version.strip()
    return versions


def _python_preflight() -> dict[str, str]:
    required = ("pandas", "numpy", "scipy", "statsmodels", "pydeseq2", "inmoose", "patsy")
    versions: dict[str, str] = {}
    missing: list[str] = []
    for package in required:
        if importlib.util.find_spec(package) is None:
            missing.append(package)
            continue
        distribution_name = "PyDESeq2" if package == "pydeseq2" else package
        try:
            versions[package] = importlib.metadata.version(distribution_name)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = "installed"
    if missing:
        raise RuntimeError(
            "Required Python packages are not available in the active interpreter: "
            + ", ".join(missing)
        )
    return versions


def _expected_names(experiment: Experiment) -> dict[str, str]:
    n = f"{experiment.sample_size}v{experiment.sample_size}"
    rep = experiment.replicate
    return {
        "pydeseq": f"PyDESeq2_{n}_rep{rep}.csv",
        "inmoose": f"InMoose_{n}_rep{rep}.csv",
        "comparison": f"Shared_universe_comparison_{n}_rep{rep}.csv",
        "shared_significant": f"Shared_significant_genes_{n}_rep{rep}.csv",
        "summary": f"agreement_summary_{n}_rep{rep}.json",
        "tmm": "TMM_factors.csv",
        "counts": "counts_for_TMM.csv",
        "r_script": "calculate_TMM.R",
        "checkpoint": "checkpoint_status.json",
    }


def _csv_has_gene_table(path: Path, required_columns: set[str], expected_rows: int | None = None) -> bool:
    try:
        table = pd.read_csv(path)
        if not required_columns.issubset(table.columns) or table.empty:
            return False
        if table["gene_id"].isna().any() or table["gene_id"].duplicated().any():
            return False
        return expected_rows is None or len(table) == expected_rows
    except (OSError, ValueError, pd.errors.ParserError, UnicodeError):
        return False


def _validate_tmm(path: Path, expected_samples: tuple[str, ...]) -> bool:
    try:
        factors = pd.read_csv(path)
        if not {"sample", "TMM_factor"}.issubset(factors.columns):
            return False
        if factors["sample"].duplicated().any() or set(factors["sample"]) != set(expected_samples):
            return False
        values = pd.to_numeric(factors["TMM_factor"], errors="coerce").to_numpy(dtype=float)
        return len(values) == len(expected_samples) and np.isfinite(values).all() and (values > 0).all()
    except (OSError, ValueError, pd.errors.ParserError, UnicodeError):
        return False


def _validate_counts_for_tmm(
    path: Path,
    expected_samples: tuple[str, ...],
    gene_count: int,
    expected_counts: pd.DataFrame | None = None,
) -> bool:
    try:
        counts = pd.read_csv(path, index_col=0)
        values = counts.to_numpy(dtype=np.float64)
        valid = (
            counts.shape == (gene_count, len(expected_samples))
            and tuple(counts.columns) == expected_samples
            and not counts.index.has_duplicates
            and np.isfinite(values).all()
            and (values >= 0).all()
            and np.equal(values, np.floor(values)).all()
        )
        if not valid or expected_counts is None:
            return valid
        return (
            counts.index.astype(str).equals(expected_counts.index.astype(str))
            and counts.columns.equals(expected_counts.columns)
            and np.array_equal(values, expected_counts.to_numpy(dtype=np.float64))
        )
    except (OSError, TypeError, ValueError, pd.errors.ParserError, UnicodeError):
        return False


def _valid_summary(path: Path, experiment: Experiment) -> bool:
    required = {
        "sample_size_per_group",
        "replicate",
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
    }
    try:
        summary = json.loads(path.read_text(encoding="utf-8"))
        if not required.issubset(summary):
            return False
        return (
            int(summary["sample_size_per_group"]) == experiment.sample_size
            and int(summary["replicate"]) == experiment.replicate
            and int(summary["shared_gene_universe"]) > 0
        )
    except (OSError, ValueError, TypeError, json.JSONDecodeError):
        return False


def _valid_checkpoint(path: Path, experiment: Experiment) -> bool:
    record = _read_checkpoint(path, experiment)
    if record is None:
        return False
    expected_file_list = record.get("expected_files")
    if not isinstance(expected_file_list, list) or not all(
        isinstance(name, str) for name in expected_file_list
    ):
        return False
    expected_files = {
        _expected_names(experiment)[key]
        for key in (
            "pydeseq",
            "inmoose",
            "comparison",
            "shared_significant",
            "tmm",
            "summary",
            "counts",
            "r_script",
        )
    }
    return (
        record.get("status") == "complete"
        and record.get("validated") is True
        and expected_files.issubset(set(expected_file_list))
    )


def _read_checkpoint(path: Path, experiment: Experiment) -> dict[str, Any] | None:
    try:
        checkpoint = json.loads(path.read_text(encoding="utf-8"))
        if (
            checkpoint.get("status") not in {"running", "failed", "complete"}
            or checkpoint.get("validated") is not (checkpoint.get("status") == "complete")
            or int(checkpoint.get("sample_size_per_group")) != experiment.sample_size
            or int(checkpoint.get("replicate")) != experiment.replicate
        ):
            return None
        sample_fields = ("ground_samples", "flight_samples", "all_samples")
        present_sample_fields = [field in checkpoint for field in sample_fields]
        if any(present_sample_fields):
            if not all(present_sample_fields):
                return None
            expected_samples = {
                "ground_samples": list(experiment.ground_samples),
                "flight_samples": list(experiment.flight_samples),
                "all_samples": list(experiment.all_samples),
            }
            if any(
                checkpoint.get(field) != expected
                for field, expected in expected_samples.items()
            ):
                return None
        return checkpoint
    except (OSError, ValueError, TypeError, json.JSONDecodeError):
        return None


def _completion_state(
    output_directory: Path,
    experiment: Experiment,
    gene_count: int = EXPECTED_GENE_COUNT,
    expected_counts: pd.DataFrame | None = None,
) -> tuple[str, str]:
    names = _expected_names(experiment)
    method_checks = {
        names["pydeseq"]: lambda path: _valid_method_csv(path, "pydeseq", gene_count),
        names["inmoose"]: lambda path: _valid_method_csv(path, "inmoose", gene_count),
    }
    invalid_methods = [
        name for name, validator in method_checks.items()
        if (output_directory / name).exists() and not validator(output_directory / name)
    ]
    other_checks: dict[str, Callable[[Path], bool]] = {
        names["comparison"]: _is_valid_comparison,
        names["shared_significant"]: _valid_shared_significant,
        names["summary"]: lambda path: _valid_summary(path, experiment),
        names["tmm"]: lambda path: _validate_tmm(path, experiment.all_samples),
        names["counts"]: lambda path: _validate_counts_for_tmm(
            path, experiment.all_samples, gene_count, expected_counts
        ),
        names["r_script"]: _valid_r_script,
    }
    invalid_outputs = [
        name for name, validator in other_checks.items()
        if (output_directory / name).exists() and not validator(output_directory / name)
    ]
    checkpoint_path = output_directory / names["checkpoint"]
    checkpoint_record = (
        _read_checkpoint(checkpoint_path, experiment) if checkpoint_path.exists() else None
    )
    if checkpoint_path.exists() and checkpoint_record is None:
        invalid_outputs.append(names["checkpoint"])
    invalid_outputs.extend(invalid_methods)
    if invalid_outputs:
        return "blocked", f"invalid existing file(s), preserved: {', '.join(invalid_outputs)}"
    missing_methods = [
        name for name in method_checks if not (output_directory / name).exists()
    ]
    if missing_methods:
        return "pending", f"missing DE method output(s): {', '.join(missing_methods)}"

    missing = [
        name for name in other_checks if not (output_directory / name).exists()
    ]
    if not checkpoint_path.exists():
        missing.append(names["checkpoint"])

    if checkpoint_record and checkpoint_record.get("status") == "complete":
        if missing or not _valid_checkpoint(checkpoint_path, experiment):
            return "blocked", "COMPLETE checkpoint conflicts with missing or invalid required outputs"
        return "complete", "all required outputs and validated checkpoint are present"
    if checkpoint_path.exists():
        missing.append("validated COMPLETE checkpoint")
    if missing:
        return "repairable", f"missing auxiliary/checkpoint file(s): {', '.join(missing)}"
    return "blocked", "checkpoint is not a validated COMPLETE checkpoint"


def _standardized_data_valid(
    output_directory: Path,
    experiment: Experiment,
    gene_count: int,
    expected_counts: pd.DataFrame,
) -> tuple[bool, str]:
    names = _expected_names(experiment)
    checks: dict[str, Callable[[Path], bool]] = {
        names["pydeseq"]: lambda path: _valid_method_csv(path, "pydeseq", gene_count),
        names["inmoose"]: lambda path: _valid_method_csv(path, "inmoose", gene_count),
        names["comparison"]: _is_valid_comparison,
        names["shared_significant"]: _valid_shared_significant,
        names["summary"]: lambda path: _valid_summary(path, experiment),
        names["tmm"]: lambda path: _validate_tmm(path, experiment.all_samples),
        names["counts"]: lambda path: _validate_counts_for_tmm(
            path, experiment.all_samples, gene_count, expected_counts
        ),
        names["r_script"]: _valid_r_script,
    }
    invalid = [
        name for name, validator in checks.items()
        if not validator(output_directory / name)
    ]
    return (not invalid, f"invalid or missing required data outputs: {', '.join(invalid)}")


def _make_selected_experiments(
    plan: dict[tuple[int, int], Experiment],
    sample_sizes: list[int],
    replicate_start: int,
    replicate_end: int,
) -> list[Experiment]:
    if replicate_start < 1 or replicate_end > EXPECTED_REPLICATES_PER_SIZE:
        raise ValueError("Replicate range must be between 1 and 100.")
    if replicate_start > replicate_end:
        raise ValueError("Replicate range start must not exceed its end.")
    if not sample_sizes or any(size not in (3, 4, 5) for size in sample_sizes):
        raise ValueError("Sample sizes must be selected from 3, 4, and 5.")
    return [
        plan[(size, replicate)]
        for size in sample_sizes
        for replicate in range(replicate_start, replicate_end + 1)
    ]


def _print_plan(
    project_root: Path,
    inputs: ProjectInputs,
    experiments: list[Experiment],
    r_versions: dict[str, str],
    python_versions: dict[str, str],
    mode: str = "DRY RUN",
) -> list[tuple[Experiment, str, str]]:
    if mode == "RUN":
        mode_detail = "validated; pending experiments will run sequentially"
    else:
        mode_detail = "inputs validated; no differential-expression analysis will run"
    print(f"Mode: {mode} - {mode_detail}.")
    print(f"Project: {project_root}")
    print(
        f"Inputs: {inputs.counts.shape[0]:,} genes x {inputs.counts.shape[1]} samples; "
        f"{len(inputs.metadata)} metadata rows; {len(inputs.plan)} validated plan rows."
    )
    print(
        "Python packages: "
        + ", ".join(f"{name} {version}" for name, version in python_versions.items())
    )
    print("R packages: " + ", ".join(f"{name} {version}" for name, version in r_versions.items()))

    results: list[tuple[Experiment, str, str]] = []
    for experiment in experiments:
        output_directory = (
            project_root
            / f"{experiment.sample_size}v{experiment.sample_size}"
            / experiment.output_directory_name
        )
        expected_counts = inputs.counts.loc[:, list(experiment.all_samples)]
        state, detail = _completion_state(
            output_directory,
            experiment,
            len(inputs.counts),
            expected_counts=expected_counts,
        )
        results.append((experiment, state, detail))

    by_size: dict[int, list[tuple[Experiment, str, str]]] = {}
    for result in results:
        by_size.setdefault(result[0].sample_size, []).append(result)
    print(
        "\nExecution plan (COMPLETE is skipped; REPAIRABLE reuses saved DE results; "
        "PENDING requires analysis):"
    )
    for size, entries in sorted(by_size.items()):
        completed = [item[0].replicate for item in entries if item[1] == "complete"]
        repairable = [item[0].replicate for item in entries if item[1] == "repairable"]
        pending = [item[0].replicate for item in entries if item[1] == "pending"]
        blocked = [item[0].replicate for item in entries if item[1] == "blocked"]
        print(
            f"  {size}v{size}: {len(completed)} COMPLETE, {len(repairable)} REPAIRABLE, "
            f"{len(pending)} PENDING, {len(blocked)} BLOCKED; "
            f"complete reps { _format_ranges(completed) or 'none' }; "
            f"repairable reps { _format_ranges(repairable) or 'none' }; "
            f"pending reps { _format_ranges(pending) or 'none' }; "
            f"blocked reps { _format_ranges(blocked) or 'none' }"
        )
        for experiment, state, detail in entries:
            if state in {"repairable", "blocked"}:
                print(f"    {experiment.label}: {state.upper()} - {detail}")
    counts_by_state = {
        state: sum(result[1] == state for result in results)
        for state in ("complete", "repairable", "pending", "blocked")
    }
    print(
        f"Total selected: {len(results)}; COMPLETE: {counts_by_state['complete']}; "
        f"REPAIRABLE: {counts_by_state['repairable']}; PENDING: {counts_by_state['pending']}; "
        f"BLOCKED: {counts_by_state['blocked']}."
    )
    print("Legacy pilot/Replicate 1 is excluded from completion detection.")
    return results


def _format_ranges(values: list[int]) -> str:
    if not values:
        return ""
    ordered = sorted(values)
    ranges: list[str] = []
    start = previous = ordered[0]
    for value in ordered[1:]:
        if value == previous + 1:
            previous = value
            continue
        ranges.append(str(start) if start == previous else f"{start}-{previous}")
        start = previous = value
    ranges.append(str(start) if start == previous else f"{start}-{previous}")
    return ", ".join(ranges)


def _valid_method_csv(path: Path, method: str, gene_count: int) -> bool:
    required = (
        {"gene_id", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"}
        if method == "pydeseq"
        else {"gene_id", "log2FoldChange", "lfcSE", "logCPM", "stat", "pvalue", "padj"}
    )
    if not _csv_has_gene_table(path, required, gene_count):
        return False
    try:
        raw = pd.read_csv(path, usecols=["pvalue"])["pvalue"]
        numeric = pd.to_numeric(raw, errors="coerce")
        invalid_text = raw.notna() & numeric.isna()
        return not invalid_text.any() and (numeric.isna() | numeric.between(0, 1)).all()
    except (OSError, ValueError, pd.errors.ParserError, UnicodeError):
        return False


def _save_csv_if_absent(
    path: Path,
    frame: pd.DataFrame,
    validator: Callable[[Path], bool],
    logger: logging.Logger,
) -> None:
    if path.exists():
        if validator(path):
            logger.info("Reusing valid existing output: %s", path)
            return
        raise FileExistsError(f"Existing output is invalid; refusing to overwrite: {path}")
    _safe_replace(path, lambda temp_path: frame.to_csv(temp_path, index=False))
    if not validator(path):
        raise ValueError(f"New output failed validation: {path}")


def _save_text_if_absent(path: Path, text: str, validator: Callable[[Path], bool]) -> None:
    if path.exists():
        if validator(path):
            return
        raise FileExistsError(f"Existing file is invalid; refusing to overwrite: {path}")
    _safe_replace(path, lambda temp_path: temp_path.write_text(text, encoding="utf-8"))
    if not validator(path):
        raise ValueError(f"New file failed validation: {path}")


def _valid_r_script(path: Path) -> bool:
    try:
        text = path.read_text(encoding="utf-8")
        uses_tmm = 'method = "TMM"' in text
        writes_standard_output = '"TMM_factors.csv"' in text
        writes_legacy_output = '"pilot_TMM_factors.csv"' in text
        return (
            uses_tmm
            and (
                ("calcNormFactors" in text and writes_standard_output)
                or ("normLibSizes" in text and writes_legacy_output)
            )
        )
    except OSError:
        return False


def _load_tmm_factors(path: Path, samples: tuple[str, ...]) -> pd.Series:
    factors = pd.read_csv(path)
    if not _validate_tmm(path, samples):
        raise ValueError(f"Invalid TMM factor table: {path}")
    factors = factors.set_index("sample").loc[list(samples), "TMM_factor"]
    return pd.to_numeric(factors, errors="raise")


def _run_tmm(
    rscript: Path,
    output_directory: Path,
    sample_names: tuple[str, ...],
    logger: logging.Logger,
) -> pd.Series:
    factor_path = output_directory / "TMM_factors.csv"
    if factor_path.exists():
        if not _validate_tmm(factor_path, sample_names):
            raise FileExistsError(f"Existing TMM output is invalid; refusing to overwrite: {factor_path}")
        return _load_tmm_factors(factor_path, sample_names)
    legacy_factor_path = output_directory / "pilot_TMM_factors.csv"
    if legacy_factor_path.is_file() and _validate_tmm(legacy_factor_path, sample_names):
        legacy_factors = pd.read_csv(legacy_factor_path)[["sample", "TMM_factor"]]
        _safe_replace(
            factor_path,
            lambda temp_path: legacy_factors.to_csv(temp_path, index=False),
        )
        if not _validate_tmm(factor_path, sample_names):
            raise ValueError(f"Promoted legacy TMM factors failed validation: {factor_path}")
        logger.info("Promoted validated existing pilot_TMM_factors.csv to TMM_factors.csv.")
        return _load_tmm_factors(factor_path, sample_names)

    r_script_path = output_directory / "calculate_TMM.R"
    if _valid_r_script(r_script_path) and "pilot_TMM_factors.csv" in r_script_path.read_text(
        encoding="utf-8"
    ):
        # A legacy script writes to a pilot filename; never run it where it could replace that file.
        with tempfile.NamedTemporaryFile(
            mode="w",
            suffix=".R",
            prefix=".calculate_TMM_runner_",
            dir=output_directory,
            encoding="utf-8",
            delete=False,
        ) as handle:
            handle.write(R_SCRIPT_TEXT)
            temporary_script = Path(handle.name)
        script_to_run = temporary_script.name
    else:
        temporary_script = None
        script_to_run = "calculate_TMM.R"
    try:
        result = subprocess.run(
            [str(rscript), "--vanilla", script_to_run],
            cwd=output_directory,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
    finally:
        if temporary_script is not None:
            temporary_script.unlink(missing_ok=True)
    if result.stdout.strip():
        logger.info("Rscript output for %s:\n%s", output_directory.name, result.stdout.strip())
    if result.returncode:
        raise RuntimeError(
            f"Rscript TMM calculation failed ({result.returncode}):\n"
            f"{result.stderr.strip()}"
        )
    if result.stderr.strip():
        logger.warning("Rscript stderr for %s:\n%s", output_directory.name, result.stderr.strip())
    if not _validate_tmm(factor_path, sample_names):
        raise ValueError(f"Rscript did not produce valid TMM factors: {factor_path}")
    return _load_tmm_factors(factor_path, sample_names)


def _run_pydeseq(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
) -> pd.DataFrame:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    dds = DeseqDataSet(
        counts=counts.T,
        metadata=metadata,
        design="~condition",
        ref_level=["condition", CONDITIONS[0]],
        n_cpus=1,
        quiet=True,
    )
    dds.deseq2()
    stats = DeseqStats(
        dds,
        contrast=["condition", CONDITIONS[1], CONDITIONS[0]],
        n_cpus=1,
        quiet=True,
    )
    stats.summary()
    results = stats.results_df.copy()
    results.index.name = "gene_id"
    results = results.reset_index()
    expected = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
    missing = set(expected) - set(results.columns)
    if missing:
        raise ValueError(f"PyDESeq2 results missing columns: {sorted(missing)}")
    results["Significance"] = results["padj"].lt(ALPHA).fillna(False)
    return results[["gene_id", *expected, "Significance"]]


def _run_inmoose(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    tmm_factors: pd.Series,
) -> pd.DataFrame:
    from inmoose.edgepy import DGEList, glmLRT
    from patsy import dmatrix
    from statsmodels.stats.multitest import multipletests

    design_metadata = metadata.copy()
    design_metadata["condition"] = pd.Categorical(
        design_metadata["condition"],
        categories=list(CONDITIONS),
        ordered=True,
    )
    design = dmatrix("~ condition", data=design_metadata, return_type="dataframe")
    coefficient = "condition[T.Space.Flight]"
    if coefficient not in design.columns:
        raise ValueError(f"InMoose design has no Flight coefficient: {list(design.columns)}")
    coefficient_index = design.columns.get_loc(coefficient)
    if not isinstance(coefficient_index, (int, np.integer)):
        raise ValueError(f"InMoose design has an ambiguous Flight coefficient: {coefficient}")

    dge = DGEList(counts=counts, norm_factors=tmm_factors.to_numpy(dtype=float))
    dge.estimateGLMCommonDisp(design=design, method="CoxReid")
    dge.estimateGLMTagwiseDisp(design=design)
    fit = dge.glmFit(design=design, dispersion=dge.tagwise_dispersion)
    result = _convert_inmoose_lrt_result(glmLRT(fit, coef=int(coefficient_index)))
    valid_p = pd.to_numeric(result["pvalue"], errors="coerce")
    valid_mask = valid_p.notna() & valid_p.between(0, 1)
    result["padj"] = np.nan
    if valid_mask.any():
        result.loc[valid_mask, "padj"] = multipletests(
            valid_p.loc[valid_mask].to_numpy(dtype=float),
            method="fdr_bh",
        )[1]
    result["Significance"] = result["padj"].lt(ALPHA).fillna(False)
    return result[
        ["gene_id", "log2FoldChange", "lfcSE", "logCPM", "stat", "pvalue", "padj", "Significance"]
    ]


def _convert_inmoose_lrt_result(result: pd.DataFrame) -> pd.DataFrame:
    if not isinstance(result, pd.DataFrame):
        raise TypeError(f"InMoose glmLRT returned {type(result).__name__}, not a DataFrame.")
    frame = pd.DataFrame(
        result.to_numpy(copy=False),
        index=result.index,
        columns=result.columns,
    )
    required = ("log2FoldChange", "lfcSE", "logCPM", "stat", "pvalue")
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise ValueError(
            "InMoose glmLRT result is missing required columns "
            f"{missing}; received {list(frame.columns)}."
        )
    if "gene_id" not in frame.columns:
        frame.index.name = "gene_id"
        frame = frame.reset_index()
    if frame["gene_id"].isna().any() or frame["gene_id"].duplicated().any():
        raise ValueError("InMoose glmLRT returned missing or duplicate gene IDs.")
    return frame[["gene_id", *required]]


def _bh_adjust(values: pd.Series) -> np.ndarray:
    from statsmodels.stats.multitest import multipletests

    p_values = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(p_values) & (p_values >= 0) & (p_values <= 1)
    adjusted = np.full(p_values.shape, np.nan, dtype=float)
    if valid.any():
        adjusted[valid] = multipletests(p_values[valid], method="fdr_bh")[1]
    return adjusted


def _build_comparison(
    pydeseq: pd.DataFrame,
    inmoose: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    from scipy.stats import pearsonr, spearmanr

    left = pydeseq[["gene_id", "baseMean", "log2FoldChange", "pvalue"]].rename(
        columns={
            "log2FoldChange": "log2FoldChange_pydeseq",
            "pvalue": "pvalue_pydeseq",
        }
    )
    right = inmoose[["gene_id", "log2FoldChange", "pvalue"]].rename(
        columns={
            "log2FoldChange": "log2FoldChange_inmoose",
            "pvalue": "pvalue_inmoose",
        }
    )
    left["pvalue_pydeseq"] = pd.to_numeric(left["pvalue_pydeseq"], errors="coerce")
    right["pvalue_inmoose"] = pd.to_numeric(right["pvalue_inmoose"], errors="coerce")
    left = left[
        np.isfinite(left["pvalue_pydeseq"])
        & left["pvalue_pydeseq"].between(0, 1)
    ]
    right = right[
        np.isfinite(right["pvalue_inmoose"])
        & right["pvalue_inmoose"].between(0, 1)
    ]
    shared = left.merge(right, on="gene_id", how="inner", validate="one_to_one")
    if shared.empty:
        raise ValueError("Methods have no genes with valid raw p-values in common.")

    shared["padj_pydeseq_shared"] = _bh_adjust(shared["pvalue_pydeseq"])
    shared["padj_inmoose_shared"] = _bh_adjust(shared["pvalue_inmoose"])
    shared["significant_pydeseq"] = shared["padj_pydeseq_shared"].lt(ALPHA)
    shared["significant_inmoose"] = shared["padj_inmoose_shared"].lt(ALPHA)
    shared["direction_agrees"] = (
        np.sign(shared["log2FoldChange_pydeseq"])
        == np.sign(shared["log2FoldChange_inmoose"])
    )
    shared = shared[list(COMPARISON_COLUMNS)]

    pydeseq_significant = set(
        shared.loc[shared["significant_pydeseq"], "gene_id"].astype(str)
    )
    inmoose_significant = set(
        shared.loc[shared["significant_inmoose"], "gene_id"].astype(str)
    )
    union = pydeseq_significant | inmoose_significant
    intersection = pydeseq_significant & inmoose_significant
    selected = shared[shared["gene_id"].astype(str).isin(union)]
    finite_lfc = shared[
        np.isfinite(shared["log2FoldChange_pydeseq"])
        & np.isfinite(shared["log2FoldChange_inmoose"])
    ]

    pearson = (math.nan, math.nan)
    spearman = (math.nan, math.nan)
    if len(finite_lfc) >= 2:
        x = finite_lfc["log2FoldChange_pydeseq"].to_numpy(dtype=float)
        y = finite_lfc["log2FoldChange_inmoose"].to_numpy(dtype=float)
        if np.ptp(x) > 0 and np.ptp(y) > 0:
            pearson_result = pearsonr(x, y)
            spearman_result = spearmanr(x, y)
            pearson = (float(pearson_result.statistic), float(pearson_result.pvalue))
            spearman = (float(spearman_result.statistic), float(spearman_result.pvalue))

    pearson_pvalue, pearson_pvalue_underflow = _correlation_pvalue(pearson[1])
    spearman_pvalue, spearman_pvalue_underflow = _correlation_pvalue(spearman[1])
    summary: dict[str, Any] = {
        "shared_gene_universe": int(len(shared)),
        "pydeseq2_significant": int(len(pydeseq_significant)),
        "inmoose_significant": int(len(inmoose_significant)),
        "shared_significant": int(len(intersection)),
        "pydeseq2_only": int(len(pydeseq_significant - inmoose_significant)),
        "inmoose_only": int(len(inmoose_significant - pydeseq_significant)),
        "union_significant": int(len(union)),
        "jaccard_similarity": float(len(intersection) / len(union)) if union else 1.0,
        "pearson_log2fc_correlation": _finite_or_none(pearson[0]),
        "pearson_correlation_pvalue": pearson_pvalue,
        "pearson_correlation_pvalue_underflow": pearson_pvalue_underflow,
        "spearman_log2fc_correlation": _finite_or_none(spearman[0]),
        "spearman_correlation_pvalue": spearman_pvalue,
        "spearman_correlation_pvalue_underflow": spearman_pvalue_underflow,
        "direction_agreement": (
            _finite_or_none(float(selected["direction_agrees"].mean())) if len(selected) else None
        ),
        "genes_for_log2fc_correlation": int(len(finite_lfc)),
        "genes_for_direction_agreement": int(len(selected)),
    }
    shared_significant = shared.loc[shared["significant_pydeseq"] | shared["significant_inmoose"]].copy()
    return shared, shared_significant, summary


def _finite_or_none(value: float) -> float | None:
    return float(value) if math.isfinite(value) else None


def _correlation_pvalue(value: float) -> tuple[float | None, bool]:
    if not math.isfinite(value):
        return None, False
    if value == 0.0:
        return None, True
    return float(value), False


def _is_valid_comparison(path: Path) -> bool:
    base_columns = {
        "gene_id",
        "log2FoldChange_pydeseq",
        "log2FoldChange_inmoose",
        "pvalue_pydeseq",
        "pvalue_inmoose",
    }
    if not _csv_has_gene_table(path, base_columns):
        return False
    try:
        columns = set(pd.read_csv(path, nrows=0).columns)
        adjusted_column_sets = (
            {"padj_pydeseq_shared", "padj_inmoose_shared"},
            {"padj_shared_pydeseq", "padj_shared_inmoose"},
        )
        if not any(required.issubset(columns) for required in adjusted_column_sets):
            return False
        comparison = pd.read_csv(path, usecols=["pvalue_pydeseq", "pvalue_inmoose"])
        for column in ("pvalue_pydeseq", "pvalue_inmoose"):
            raw = comparison[column]
            numeric = pd.to_numeric(raw, errors="coerce")
            if (raw.notna() & numeric.isna()).any() or not (
                numeric.isna() | numeric.between(0, 1)
            ).all():
                return False
        return True
    except (OSError, ValueError, pd.errors.ParserError, UnicodeError):
        return False


def _valid_shared_significant(path: Path) -> bool:
    try:
        frame = pd.read_csv(path)
        return (
            "gene_id" in frame.columns
            and not frame["gene_id"].isna().any()
            and not frame["gene_id"].duplicated().any()
        )
    except (OSError, ValueError, pd.errors.ParserError, UnicodeError):
        return False


def _save_checkpoint(
    path: Path,
    experiment: Experiment,
    status: str,
    steps: dict[str, str],
    expected_files: list[str],
    error: str | None = None,
) -> None:
    payload: dict[str, Any] = {
        "experiment": experiment.label,
        "status": status,
        "sample_size_per_group": experiment.sample_size,
        "replicate": experiment.replicate,
        "ground_samples": list(experiment.ground_samples),
        "flight_samples": list(experiment.flight_samples),
        "all_samples": list(experiment.all_samples),
        "validated": status == "complete",
        "updated_at": _utc_now(),
        "steps": steps,
        "expected_files": expected_files,
    }
    if error:
        payload["error"] = error
    if path.exists():
        existing = _read_checkpoint(path, experiment)
        if existing is None:
            raise FileExistsError(f"Existing checkpoint is invalid; refusing to overwrite: {path}")
        if existing.get("status") == "complete" and status != "complete":
            raise FileExistsError(f"Existing COMPLETE checkpoint is protected: {path}")
    _write_json(path, payload, replace=path.exists())


def _mark_checkpoint_failed(
    project_root: Path,
    experiment: Experiment,
    error: str,
) -> None:
    checkpoint_path = (
        project_root
        / f"{experiment.sample_size}v{experiment.sample_size}"
        / experiment.output_directory_name
        / "checkpoint_status.json"
    )
    if not checkpoint_path.exists():
        return
    record = _read_checkpoint(checkpoint_path, experiment)
    if record is None:
        raise FileExistsError(
            f"Existing checkpoint is invalid; refusing to overwrite: {checkpoint_path}"
        )
    if record.get("status") == "complete":
        return
    record.update(
        {
            "status": "failed",
            "validated": False,
            "updated_at": _utc_now(),
            "error": error,
        }
    )
    _write_json(checkpoint_path, record, replace=True)


def _progress_path(project_root: Path) -> Path:
    return project_root / "experiment_progress.csv"


def _write_progress(project_root: Path, records: dict[tuple[int, int], dict[str, str]]) -> None:
    path = _progress_path(project_root)
    columns = [
        "sample_size_per_group",
        "replicate",
        "status",
        "started_at",
        "updated_at",
        "completed_at",
        "error",
    ]
    rows = sorted(records.values(), key=lambda row: (int(row["sample_size_per_group"]), int(row["replicate"])))
    temp_handle = tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        newline="",
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=project_root,
        delete=False,
    )
    temp_path = Path(temp_handle.name)
    try:
        with temp_handle:
            writer = csv.DictWriter(temp_handle, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows)
        temp_path.replace(path)
    finally:
        temp_path.unlink(missing_ok=True)


def _load_progress(project_root: Path) -> dict[tuple[int, int], dict[str, str]]:
    path = _progress_path(project_root)
    if not path.exists():
        return {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        records: dict[tuple[int, int], dict[str, str]] = {}
        for row in reader:
            key = (int(row["sample_size_per_group"]), int(row["replicate"]))
            records[key] = {key_name: value or "" for key_name, value in row.items()}
        return records


def _log_for_run(project_root: Path) -> logging.Logger:
    logger = logging.getLogger("subsampling_experiment_runner")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    file_handler = logging.FileHandler(project_root / "experiment_runner.log", encoding="utf-8")
    file_handler.setFormatter(formatter)
    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    logger.addHandler(console_handler)
    return logger


def _run_one_experiment(
    project_root: Path,
    experiment: Experiment,
    inputs: ProjectInputs,
    rscript: Path,
    logger: logging.Logger,
    allow_de_analysis: bool = True,
) -> None:
    output_directory = (
        project_root / f"{experiment.sample_size}v{experiment.sample_size}" / experiment.output_directory_name
    )
    output_directory.mkdir(parents=True, exist_ok=True)
    names = _expected_names(experiment)
    expected_files = [names[key] for key in (
        "pydeseq",
        "inmoose",
        "comparison",
        "shared_significant",
        "tmm",
        "summary",
        "counts",
        "r_script",
    )]
    steps: dict[str, str] = {}
    checkpoint = output_directory / names["checkpoint"]
    _save_checkpoint(checkpoint, experiment, "running", steps, expected_files)

    counts = inputs.counts.loc[:, list(experiment.all_samples)].copy()
    counts_for_tmm_path = output_directory / names["counts"]
    counts_for_tmm = counts.rename_axis("gene_id").reset_index()
    _save_csv_if_absent(
        counts_for_tmm_path,
        counts_for_tmm,
        lambda path: _validate_counts_for_tmm(
            path, experiment.all_samples, len(inputs.counts), counts
        ),
        logger,
    )
    steps["counts_for_TMM"] = "complete"

    r_script_path = output_directory / names["r_script"]
    _save_text_if_absent(r_script_path, R_SCRIPT_TEXT, _valid_r_script)
    steps["calculate_TMM.R"] = "complete"
    _save_checkpoint(checkpoint, experiment, "running", steps, expected_files)

    tmm_factors = _run_tmm(rscript, output_directory, experiment.all_samples, logger)
    steps["TMM_factors"] = "complete"
    _save_checkpoint(checkpoint, experiment, "running", steps, expected_files)

    selected_metadata = inputs.metadata.loc[list(experiment.all_samples), ["condition"]].copy()
    pydeseq_path = output_directory / names["pydeseq"]
    if pydeseq_path.exists():
        if not _valid_method_csv(pydeseq_path, "pydeseq", len(inputs.counts)):
            raise FileExistsError(f"Existing PyDESeq2 output is invalid; refusing to overwrite: {pydeseq_path}")
        pydeseq_results = pd.read_csv(pydeseq_path)
        logger.info("Reusing valid PyDESeq2 output: %s", pydeseq_path)
    else:
        if not allow_de_analysis:
            raise RuntimeError("Repair-only mode will not run PyDESeq2 for a missing output.")
        pydeseq_results = _run_pydeseq(counts, selected_metadata)
        _save_csv_if_absent(
            pydeseq_path,
            pydeseq_results,
            lambda path: _valid_method_csv(path, "pydeseq", len(inputs.counts)),
            logger,
        )
    steps["PyDESeq2"] = "complete"
    _save_checkpoint(checkpoint, experiment, "running", steps, expected_files)

    inmoose_path = output_directory / names["inmoose"]
    if inmoose_path.exists():
        if not _valid_method_csv(inmoose_path, "inmoose", len(inputs.counts)):
            raise FileExistsError(f"Existing InMoose output is invalid; refusing to overwrite: {inmoose_path}")
        inmoose_results = pd.read_csv(inmoose_path)
        logger.info("Reusing valid InMoose output: %s", inmoose_path)
    else:
        if not allow_de_analysis:
            raise RuntimeError("Repair-only mode will not run InMoose for a missing output.")
        inmoose_results = _run_inmoose(counts, selected_metadata, tmm_factors)
        _save_csv_if_absent(
            inmoose_path,
            inmoose_results,
            lambda path: _valid_method_csv(path, "inmoose", len(inputs.counts)),
            logger,
        )
    steps["InMoose"] = "complete"
    _save_checkpoint(checkpoint, experiment, "running", steps, expected_files)

    comparison, shared_significant, summary = _build_comparison(pydeseq_results, inmoose_results)
    comparison_path = output_directory / names["comparison"]
    _save_csv_if_absent(comparison_path, comparison, _is_valid_comparison, logger)
    shared_path = output_directory / names["shared_significant"]
    _save_csv_if_absent(shared_path, shared_significant, _valid_shared_significant, logger)
    summary.update(
        {
            "sample_size_per_group": experiment.sample_size,
            "replicate": experiment.replicate,
        }
    )
    summary_path = output_directory / names["summary"]
    if summary_path.exists():
        if not _valid_summary(summary_path, experiment):
            raise FileExistsError(f"Existing summary is invalid; refusing to overwrite: {summary_path}")
        logger.info("Reusing valid existing summary: %s", summary_path)
    else:
        _write_json(summary_path, summary)
    steps["shared_comparison"] = "complete"

    data_valid, validation_message = _standardized_data_valid(
        output_directory, experiment, len(inputs.counts), counts
    )
    if not data_valid:
        raise ValueError(f"Experiment outputs did not validate: {validation_message}")

    final_checkpoint = {
        "experiment": experiment.label,
        "status": "complete",
        "sample_size_per_group": experiment.sample_size,
        "replicate": experiment.replicate,
        "ground_samples": list(experiment.ground_samples),
        "flight_samples": list(experiment.flight_samples),
        "all_samples": list(experiment.all_samples),
        "validated": True,
        "updated_at": _utc_now(),
        "steps": steps,
        "expected_files": expected_files,
        "agreement_summary": summary,
    }
    _write_json(checkpoint, final_checkpoint, replace=True)
    if _completion_state(
        output_directory,
        experiment,
        len(inputs.counts),
        expected_counts=counts,
    )[0] != "complete":
        raise ValueError(f"Checkpoint validation failed after completion: {checkpoint}")


def _acquire_run_lock(project_root: Path):
    import msvcrt

    lock_path = project_root / ".experiment_runner.lock"
    handle = lock_path.open("a+b")
    handle.seek(0, os.SEEK_END)
    if handle.tell() == 0:
        handle.write(b"\0")
        handle.flush()
    handle.seek(0)
    try:
        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
    except OSError as error:
        handle.close()
        raise RuntimeError("Another experiment runner appears to be active.") from error
    return handle


def _release_run_lock(handle: Any) -> None:
    import msvcrt

    try:
        handle.seek(0)
        msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
    finally:
        handle.close()


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run GLDS-104 differential-expression subsampling experiments sequentially."
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
    )
    parser.add_argument("--counts", type=Path)
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--plan", type=Path)
    parser.add_argument(
        "--rscript",
        type=Path,
        default=Path(r"C:\Program Files\R\R-4.6.2\bin\x64\Rscript.exe"),
    )
    parser.add_argument("--sample-sizes", nargs="+", type=int, default=[3, 4, 5], metavar="N")
    parser.add_argument(
        "--replicate-range",
        nargs=2,
        type=int,
        default=[1, 100],
        metavar=("START", "END"),
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true", help="Validate and print the plan only (default).")
    mode.add_argument("--run", action="store_true", help="Run analysis for pending experiments.")
    mode.add_argument(
        "--repair-existing",
        action="store_true",
        help="Repair auxiliaries/checkpoints from valid saved DE results; never run DE analysis.",
    )
    return parser.parse_args()


def main() -> int:
    args = _parse_args()
    project_root = args.project_root.resolve()
    args.counts = args.counts.resolve() if args.counts else None
    args.metadata = args.metadata.resolve() if args.metadata else None
    args.plan = args.plan.resolve() if args.plan else None
    rscript = args.rscript.resolve()
    try:
        if len(set(args.sample_sizes)) != len(args.sample_sizes):
            raise ValueError("--sample-sizes must not contain duplicates.")
        if any(size not in (3, 4, 5) for size in args.sample_sizes):
            raise ValueError("--sample-sizes accepts only 3, 4, or 5.")
        inputs = _load_inputs(project_root, args)
        experiments = _make_selected_experiments(
            inputs.plan,
            args.sample_sizes,
            args.replicate_range[0],
            args.replicate_range[1],
        )
        python_versions = _python_preflight()
        r_versions = _run_r_preflight(rscript)
        mode = "REPAIR ONLY" if args.repair_existing else "RUN" if args.run else "DRY RUN"
        plan_results = _print_plan(
            project_root,
            inputs,
            experiments,
            r_versions,
            python_versions,
            mode=mode,
        )
        if not args.run and not args.repair_existing:
            return 0

        if args.repair_existing:
            to_process = [
                (experiment, state, detail)
                for experiment, state, detail in plan_results
                if state == "repairable"
            ]
            allow_de_analysis = False
            print("Repair-only mode: PyDESeq2 and InMoose will not be run.")
        else:
            to_process = [
                (experiment, state, detail)
                for experiment, state, detail in plan_results
                if state in {"repairable", "pending"}
            ]
            allow_de_analysis = True
        if not to_process:
            action = "repairable experiments" if args.repair_existing else "pending or repairable experiments"
            print(f"No {action} selected.")
            blocked_count = sum(result[1] == "blocked" for result in plan_results)
            return 1 if blocked_count else 0
        blocked_count = sum(result[1] == "blocked" for result in plan_results)
        project_root.mkdir(parents=True, exist_ok=True)
        lock_handle = _acquire_run_lock(project_root)
        logger = _log_for_run(project_root)
        records = _load_progress(project_root)
        try:
            for experiment, state, detail in plan_results:
                if state != "complete":
                    continue
                key = (experiment.sample_size, experiment.replicate)
                previous = records.get(key, {})
                logger.info("Skipping COMPLETE %s: %s.", experiment.label, detail)
                records[key] = {
                    "sample_size_per_group": str(experiment.sample_size),
                    "replicate": str(experiment.replicate),
                    "status": "skipped",
                    "started_at": previous.get("started_at", ""),
                    "updated_at": _utc_now(),
                    "completed_at": previous.get("completed_at", ""),
                    "error": "",
                }
            for experiment, state, detail in plan_results:
                if state != "blocked":
                    continue
                key = (experiment.sample_size, experiment.replicate)
                records[key] = {
                    "sample_size_per_group": str(experiment.sample_size),
                    "replicate": str(experiment.replicate),
                    "status": "blocked",
                    "started_at": "",
                    "updated_at": _utc_now(),
                    "completed_at": "",
                    "error": detail,
                }
            _write_progress(project_root, records)
            failed = 0
            for experiment, initial_state, detail in to_process:
                key = (experiment.sample_size, experiment.replicate)
                old = records.get(key, {})
                started = old.get("started_at") or _utc_now()
                record = {
                    "sample_size_per_group": str(experiment.sample_size),
                    "replicate": str(experiment.replicate),
                    "status": "repairing" if args.repair_existing else "running",
                    "started_at": started,
                    "updated_at": _utc_now(),
                    "completed_at": "",
                    "error": "",
                }
                records[key] = record
                _write_progress(project_root, records)
                action = "Repairing" if args.repair_existing else "Processing"
                logger.info("%s %s (%s: %s).", action, experiment.label, initial_state, detail)
                try:
                    _run_one_experiment(
                        project_root,
                        experiment,
                        inputs,
                        rscript,
                        logger,
                        allow_de_analysis=allow_de_analysis,
                    )
                except Exception as error:
                    failed += 1
                    try:
                        _mark_checkpoint_failed(
                            project_root,
                            experiment,
                            f"{type(error).__name__}: {error}",
                        )
                    except Exception:
                        logger.exception(
                            "Could not update failure checkpoint for %s; existing checkpoint preserved.",
                            experiment.label,
                        )
                    record.update(
                        {
                            "status": "failed",
                            "updated_at": _utc_now(),
                            "error": f"{type(error).__name__}: {error}",
                        }
                    )
                    logger.exception("Failed %s; continuing to the next replicate.", experiment.label)
                else:
                    record.update(
                        {
                            "status": "repaired" if args.repair_existing else "complete",
                            "updated_at": _utc_now(),
                            "completed_at": _utc_now(),
                            "error": "",
                        }
                    )
                    logger.info("Completed and validated %s.", experiment.label)
                _write_progress(project_root, records)
        finally:
            for handler in list(logger.handlers):
                handler.close()
                logger.removeHandler(handler)
            _release_run_lock(lock_handle)
        print(f"Processing finished. Failed experiments in this operation: {failed}.")
        if blocked_count:
            print(f"Blocked experiments requiring review: {blocked_count}.")
        return 1 if failed or blocked_count else 0
    except Exception as error:
        print(f"Preflight failed: {type(error).__name__}: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
