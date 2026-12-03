import hashlib
import json
import logging
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

import run_subsampling_experiments as runner


class ProjectLayoutTests(unittest.TestCase):
    def test_default_plan_prefers_results_directory(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            results_plan = project_root / "results" / "subsampling_plan.csv"
            results_plan.parent.mkdir()
            results_plan.touch()

            self.assertEqual(runner._default_plan_path(project_root), results_plan)

    def test_default_plan_falls_back_to_project_root(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            project_root = Path(temp_dir)
            root_plan = project_root / "subsampling_plan.csv"
            root_plan.touch()

            self.assertEqual(runner._default_plan_path(project_root), root_plan)

    def test_default_project_root_is_parent_of_scripts(self):
        with patch("sys.argv", ["run_subsampling_experiments.py"]):
            args = runner._parse_args()

        self.assertEqual(args.project_root, PROJECT_ROOT)


class CompletionDetectionTests(unittest.TestCase):
    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.output = Path(self.temp_dir.name)
        self.experiment = runner.Experiment(
            sample_size=5,
            replicate=1,
            ground_samples=("gc1", "gc2", "gc3", "gc4", "gc5"),
            flight_samples=("flt1", "flt2", "flt3", "flt4", "flt5"),
            all_samples=("gc1", "gc2", "gc3", "gc4", "gc5", "flt1", "flt2", "flt3", "flt4", "flt5"),
        )

    def tearDown(self):
        self.temp_dir.cleanup()

    def test_invalid_partial_method_output_is_blocked(self):
        names = runner._expected_names(self.experiment)
        pd.DataFrame(
            {
                "gene_id": ["gene1"],
                "baseMean": [1.0],
                "log2FoldChange": [0.2],
                "pvalue": [0.5],
            }
        ).to_csv(self.output / names["pydeseq"], index=False)
        state, detail = runner._completion_state(self.output, self.experiment, gene_count=1)
        self.assertEqual(state, "blocked")
        self.assertIn("invalid existing file", detail)

    def test_invalid_existing_file_is_never_overwritten(self):
        path = self.output / "existing.csv"
        original = b"invalid-but-preserved\n"
        path.write_bytes(original)

        def reject_existing(candidate):
            self.assertEqual(candidate, path)
            return False

        with self.assertRaises(FileExistsError):
            runner._save_csv_if_absent(
                path,
                pd.DataFrame({"gene_id": ["gene1"]}),
                reject_existing,
                logging.getLogger("invalid-output-test"),
            )
        self.assertEqual(path.read_bytes(), original)

    def test_missing_tmm_and_checkpoint_are_repairable_not_complete(self):
        names = runner._expected_names(self.experiment)
        pd.DataFrame(
            {
                "gene_id": ["gene1"],
                "baseMean": [1.0],
                "log2FoldChange": [0.2],
                "lfcSE": [0.1],
                "stat": [2.0],
                "pvalue": [0.5],
                "padj": [0.8],
            }
        ).to_csv(self.output / names["pydeseq"], index=False)
        pd.DataFrame(
            {
                "gene_id": ["gene1"],
                "log2FoldChange": [0.1],
                "lfcSE": [0.1],
                "logCPM": [0.2],
                "stat": [1.0],
                "pvalue": [0.6],
                "padj": [0.9],
            }
        ).to_csv(self.output / names["inmoose"], index=False)
        pd.DataFrame(
            {
                "gene_id": ["gene1"],
                "log2FoldChange_pydeseq": [0.2],
                "log2FoldChange_inmoose": [0.1],
                "pvalue_pydeseq": [0.5],
                "pvalue_inmoose": [0.6],
                "padj_shared_pydeseq": [0.5],
                "padj_shared_inmoose": [0.6],
            }
        ).to_csv(self.output / names["comparison"], index=False)
        pd.DataFrame({"gene_id": ["gene1"]}).to_csv(
            self.output / names["shared_significant"], index=False
        )
        (self.output / names["summary"]).write_text(
            json.dumps(
                {
                    "sample_size_per_group": 5,
                    "replicate": 1,
                    "shared_gene_universe": 1,
                    "pydeseq2_significant": 0,
                    "inmoose_significant": 0,
                    "shared_significant": 0,
                    "pydeseq2_only": 0,
                    "inmoose_only": 0,
                    "union_significant": 0,
                    "jaccard_similarity": 1.0,
                    "pearson_log2fc_correlation": 1.0,
                    "spearman_log2fc_correlation": 1.0,
                    "direction_agreement": 1.0,
                }
            ),
            encoding="utf-8",
        )
        pd.DataFrame(
            [[1] * 10],
            index=["gene1"],
            columns=list(self.experiment.all_samples),
        ).rename_axis("gene_id").to_csv(self.output / names["counts"])
        (self.output / names["r_script"]).write_text(runner.R_SCRIPT_TEXT, encoding="utf-8")

        state, detail = runner._completion_state(self.output, self.experiment, gene_count=1)
        self.assertEqual(state, "repairable")
        self.assertIn("TMM_factors.csv", detail)
        self.assertIn("checkpoint_status.json", detail)

        pd.DataFrame(
            {"sample": list(self.experiment.all_samples), "TMM_factor": [1.0] * 10}
        ).to_csv(self.output / names["tmm"], index=False)
        expected_files = [
            names[key]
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
        ]
        (self.output / names["checkpoint"]).write_text(
            json.dumps(
                {
                    "experiment": self.experiment.label,
                    "status": "complete",
                    "sample_size_per_group": 5,
                    "replicate": 1,
                    "validated": True,
                    "expected_files": expected_files,
                }
            ),
            encoding="utf-8",
        )
        state, detail = runner._completion_state(self.output, self.experiment, gene_count=1)
        self.assertEqual(state, "complete")
        self.assertIn("validated checkpoint", detail)


class PlanValidationTests(unittest.TestCase):
    def test_sample_lists_reject_duplicates(self):
        with self.assertRaises(ValueError):
            runner._parse_sample_ids("sample1;sample1", "ground_samples", 2)


class SharedUniverseTests(unittest.TestCase):
    def test_bh_adjustment_uses_only_valid_shared_raw_pvalues(self):
        pydeseq = pd.DataFrame(
            {
                "gene_id": ["a", "b", "c"],
                "baseMean": [10.0, 20.0, 30.0],
                "log2FoldChange": [1.0, -1.0, 0.5],
                "pvalue": [0.001, 0.02, 0.5],
            }
        )
        inmoose = pd.DataFrame(
            {
                "gene_id": ["a", "b", "c", "outside"],
                "log2FoldChange": [0.8, -0.5, 0.2, 1.0],
                "pvalue": [0.001, 0.08, 0.9, 0.000001],
            }
        )

        comparison, shared_significant, summary = runner._build_comparison(pydeseq, inmoose)

        self.assertEqual(len(comparison), 3)
        expected_columns = [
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
        ]
        self.assertEqual(list(comparison.columns), expected_columns)
        self.assertEqual(list(shared_significant.columns), expected_columns)
        self.assertAlmostEqual(comparison.loc[0, "padj_pydeseq_shared"], 0.003)
        self.assertAlmostEqual(comparison.loc[1, "padj_pydeseq_shared"], 0.03)
        self.assertAlmostEqual(comparison.loc[0, "padj_inmoose_shared"], 0.003)
        self.assertEqual(summary["shared_gene_universe"], 3)
        self.assertEqual(summary["shared_significant"], 1)

    def test_correlation_pvalue_underflow_is_null_and_flagged(self):
        pydeseq = pd.DataFrame(
            {
                "gene_id": ["a", "b", "c"],
                "baseMean": [10.0, 20.0, 30.0],
                "log2FoldChange": [1.0, -1.0, 0.5],
                "pvalue": [0.001, 0.02, 0.5],
            }
        )
        inmoose = pd.DataFrame(
            {
                "gene_id": ["a", "b", "c"],
                "log2FoldChange": [0.8, -0.5, 0.2],
                "pvalue": [0.001, 0.08, 0.9],
            }
        )
        with patch(
            "scipy.stats.pearsonr",
            return_value=SimpleNamespace(statistic=0.987, pvalue=0.0),
        ), patch(
            "scipy.stats.spearmanr",
            return_value=SimpleNamespace(statistic=0.876, pvalue=0.0125),
        ):
            _, _, summary = runner._build_comparison(pydeseq, inmoose)

        self.assertEqual(summary["pearson_log2fc_correlation"], 0.987)
        self.assertIsNone(summary["pearson_correlation_pvalue"])
        self.assertTrue(summary["pearson_correlation_pvalue_underflow"])
        self.assertEqual(summary["spearman_log2fc_correlation"], 0.876)
        self.assertEqual(summary["spearman_correlation_pvalue"], 0.0125)
        self.assertFalse(summary["spearman_correlation_pvalue_underflow"])


class InMooseResultConversionTests(unittest.TestCase):
    def test_inmoose_passes_numeric_flight_coefficient_and_converts_lrt_columns(self):
        samples = ("gc1", "gc2", "gc3", "flt1", "flt2", "flt3")
        counts = pd.DataFrame(
            [[10, 11, 12, 14, 15, 16], [20, 18, 19, 25, 27, 24]],
            index=["gene1", "gene2"],
            columns=samples,
        )
        metadata = pd.DataFrame(
            {"condition": ["Ground.Control"] * 3 + ["Space.Flight"] * 3},
            index=samples,
        )
        tmm_factors = pd.Series(1.0, index=samples)
        captured = {}

        class FakeDGEList:
            def __init__(self, counts, norm_factors):
                captured["counts"] = counts
                captured["norm_factors"] = norm_factors

            def estimateGLMCommonDisp(self, design, method):
                captured["design_columns"] = list(design.columns)
                captured["common_dispersion_method"] = method

            def estimateGLMTagwiseDisp(self, design):
                captured["tagwise_design_columns"] = list(design.columns)
                self.tagwise_dispersion = [0.1, 0.1]

            def glmFit(self, design, dispersion):
                captured["fit_design_columns"] = list(design.columns)
                captured["dispersion"] = dispersion
                return object()

        def fake_glm_lrt(fit, coef):
            captured["fit"] = fit
            captured["coef"] = coef
            return pd.DataFrame(
                {
                    "log2FoldChange": [0.5, -0.25],
                    "lfcSE": [0.1, 0.2],
                    "logCPM": [2.0, 3.0],
                    "stat": [4.0, 1.0],
                    "pvalue": [0.01, 0.04],
                },
                index=pd.Index(["gene1", "gene2"]),
            )

        with patch("inmoose.edgepy.DGEList", FakeDGEList), patch(
            "inmoose.edgepy.glmLRT", fake_glm_lrt
        ):
            result = runner._run_inmoose(counts, metadata, tmm_factors)

        self.assertEqual(captured["coef"], 1)
        self.assertIsInstance(captured["coef"], int)
        self.assertEqual(
            captured["design_columns"],
            ["Intercept", "condition[T.Space.Flight]"],
        )
        self.assertEqual(captured["common_dispersion_method"], "CoxReid")
        self.assertEqual(captured["tagwise_design_columns"], captured["design_columns"])
        self.assertEqual(captured["fit_design_columns"], captured["design_columns"])
        self.assertEqual(captured["dispersion"], [0.1, 0.1])
        self.assertIsNotNone(captured["fit"])
        self.assertEqual(
            list(result.columns),
            [
                "gene_id",
                "log2FoldChange",
                "lfcSE",
                "logCPM",
                "stat",
                "pvalue",
                "padj",
                "Significance",
            ],
        )
        self.assertEqual(result["gene_id"].tolist(), ["gene1", "gene2"])
        self.assertEqual(result["padj"].tolist(), [0.02, 0.04])

    def test_inmoose_conversion_reports_missing_expected_result_columns(self):
        result = pd.DataFrame(
            {"lfcSE": [0.1], "logCPM": [2.0], "stat": [1.0], "pvalue": [0.5]},
            index=pd.Index(["gene1"]),
        )

        with self.assertRaisesRegex(ValueError, "log2FoldChange.*received"):
            runner._convert_inmoose_lrt_result(result)


class RepairOnlyTests(unittest.TestCase):
    def test_legacy_tmm_factors_are_promoted_without_running_r_or_overwriting(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        output = Path(temp_dir.name)
        sample_names = ("gc1", "gc2", "flt1", "flt2")
        legacy_path = output / "pilot_TMM_factors.csv"
        pd.DataFrame(
            {"sample": list(sample_names), "TMM_factor": [0.9, 1.1, 0.95, 1.05]}
        ).to_csv(legacy_path, index=False)
        original_hash = hashlib.sha256(legacy_path.read_bytes()).hexdigest()

        with patch.object(
            runner.subprocess,
            "run",
            side_effect=AssertionError("validated saved TMM factors should be reused"),
        ):
            factors = runner._run_tmm(
                Path("Rscript.exe"),
                output,
                sample_names,
                logging.getLogger("legacy-tmm-test"),
            )

        self.assertEqual(list(factors.index), list(sample_names))
        self.assertTrue(runner._validate_tmm(output / "TMM_factors.csv", sample_names))
        self.assertEqual(
            hashlib.sha256(legacy_path.read_bytes()).hexdigest(),
            original_hash,
        )

    def test_failed_attempt_is_marked_in_checkpoint_for_resume(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        project = Path(temp_dir.name)
        experiment = runner.Experiment(
            sample_size=5,
            replicate=11,
            ground_samples=("gc1", "gc2", "gc3", "gc4", "gc5"),
            flight_samples=("flt1", "flt2", "flt3", "flt4", "flt5"),
            all_samples=("gc1", "gc2", "gc3", "gc4", "gc5", "flt1", "flt2", "flt3", "flt4", "flt5"),
        )
        output = project / "5v5" / "replicate_11"
        output.mkdir(parents=True)
        names = runner._expected_names(experiment)
        runner._save_checkpoint(
            output / names["checkpoint"],
            experiment,
            "running",
            {"PyDESeq2": "complete"},
            [names["pydeseq"], names["inmoose"]],
        )

        runner._mark_checkpoint_failed(project, experiment, "Rscript failed")

        checkpoint = json.loads((output / names["checkpoint"]).read_text(encoding="utf-8"))
        self.assertEqual(checkpoint["status"], "failed")
        self.assertFalse(checkpoint["validated"])
        self.assertEqual(checkpoint["error"], "Rscript failed")

    def test_checkpoint_repair_reuses_results_without_overwriting_them_or_running_de(self):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        project = Path(temp_dir.name)
        experiment = runner.Experiment(
            sample_size=5,
            replicate=1,
            ground_samples=("gc1", "gc2", "gc3", "gc4", "gc5"),
            flight_samples=("flt1", "flt2", "flt3", "flt4", "flt5"),
            all_samples=("gc1", "gc2", "gc3", "gc4", "gc5", "flt1", "flt2", "flt3", "flt4", "flt5"),
        )
        output = project / "5v5" / "replicate_1"
        output.mkdir(parents=True)
        names = runner._expected_names(experiment)

        counts = pd.DataFrame(
            [[10, 12, 14, 16, 18, 20, 22, 24, 26, 28]],
            index=["gene1"],
            columns=list(experiment.all_samples),
        ).rename_axis("gene_id")
        metadata = pd.DataFrame(
            {"condition": ["Ground.Control"] * 5 + ["Space.Flight"] * 5},
            index=list(experiment.all_samples),
        )
        inputs = runner.ProjectInputs(
            counts=counts,
            metadata=metadata,
            plan={(5, 1): experiment},
        )
        pd.DataFrame(
            {
                "gene_id": ["gene1"],
                "baseMean": [18.0],
                "log2FoldChange": [0.2],
                "lfcSE": [0.1],
                "stat": [2.0],
                "pvalue": [0.01],
                "padj": [0.01],
                "Significance": [True],
            }
        ).to_csv(output / names["pydeseq"], index=False)
        pd.DataFrame(
            {
                "gene_id": ["gene1"],
                "log2FoldChange": [0.1],
                "lfcSE": [0.1],
                "logCPM": [0.2],
                "stat": [1.0],
                "pvalue": [0.02],
                "padj": [0.02],
                "Significance": [True],
            }
        ).to_csv(output / names["inmoose"], index=False)
        pd.DataFrame(
            {
                "gene_id": ["gene1"],
                "baseMean": [18.0],
                "log2FoldChange_pydeseq": [0.2],
                "pvalue_pydeseq": [0.01],
                "log2FoldChange_inmoose": [0.1],
                "pvalue_inmoose": [0.02],
                "padj_pydeseq_shared": [0.01],
                "padj_inmoose_shared": [0.02],
            }
        ).to_csv(output / names["comparison"], index=False)
        pd.DataFrame({"gene_id": ["gene1"]}).to_csv(
            output / names["shared_significant"], index=False
        )
        pd.DataFrame(
            {
                "sample": list(experiment.all_samples),
                "TMM_factor": [1.0] * 10,
            }
        ).to_csv(output / names["tmm"], index=False)
        counts.reset_index().to_csv(output / names["counts"], index=False)
        (output / names["r_script"]).write_text(runner.R_SCRIPT_TEXT, encoding="utf-8")
        (output / names["summary"]).write_text(
            json.dumps(
                {
                    "sample_size_per_group": 5,
                    "replicate": 1,
                    "shared_gene_universe": 1,
                    "pydeseq2_significant": 1,
                    "inmoose_significant": 1,
                    "shared_significant": 1,
                    "pydeseq2_only": 0,
                    "inmoose_only": 0,
                    "union_significant": 1,
                    "jaccard_similarity": 1.0,
                    "pearson_log2fc_correlation": None,
                    "spearman_log2fc_correlation": None,
                    "direction_agreement": 1.0,
                }
            ),
            encoding="utf-8",
        )
        preserved_paths = [
            output / names[key]
            for key in ("pydeseq", "inmoose", "comparison", "shared_significant", "summary")
        ]
        before = {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in preserved_paths
        }

        with patch.object(runner, "_run_pydeseq", side_effect=AssertionError("DE must not run")), patch.object(
            runner, "_run_inmoose", side_effect=AssertionError("DE must not run")
        ):
            runner._run_one_experiment(
                project,
                experiment,
                inputs,
                Path("Rscript.exe"),
                logging.getLogger("repair-test"),
                allow_de_analysis=False,
            )

        state, _ = runner._completion_state(output, experiment, gene_count=1)
        self.assertEqual(state, "complete")
        after = {
            path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in preserved_paths
        }
        self.assertEqual(before, after)
        checkpoint = json.loads((output / names["checkpoint"]).read_text(encoding="utf-8"))
        self.assertEqual(checkpoint["ground_samples"], list(experiment.ground_samples))
        self.assertEqual(checkpoint["flight_samples"], list(experiment.flight_samples))


if __name__ == "__main__":
    unittest.main()
