# GLDS-104 subsampling experiment runner

The runner is intentionally dry-run-first. It validates the STAR counts, metadata,
the complete 3v3/4v4/5v5 plan, the Python environment, and the configured Rscript
installation without running a differential-expression analysis or writing result
files.

Run the preflight from the repository root. The input counts and metadata remain
local; pass their paths explicitly rather than copying the raw NASA data into
the repository:

```powershell
python .\project\scripts\run_subsampling_experiments.py `
  --dry-run `
  --project-root D:\Bioinfo `
  --counts D:\Bioinfo\bio_pro_datas\GLDS-104_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv `
  --metadata D:\Bioinfo\GLDS-104_rna_seq_SampleTable_GLbulkRNAseq.csv `
  --plan .\project\results\subsampling_plan.csv
```

Review the printed plan before starting any analyses. The `--run` flag is required
to execute pending experiments. For example, to run only replicates 1-10 at 3v3
and 4v4:

```powershell
python .\project\scripts\run_subsampling_experiments.py `
  --run `
  --project-root D:\Bioinfo `
  --counts D:\Bioinfo\bio_pro_datas\GLDS-104_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv `
  --metadata D:\Bioinfo\GLDS-104_rna_seq_SampleTable_GLbulkRNAseq.csv `
  --plan .\project\results\subsampling_plan.csv `
  --sample-sizes 3 4 `
  --replicate-range 1 10
```

The default sample sizes are 3, 4, and 5, and the default replicate range is 1-100.
Experiments run sequentially. Valid existing output files are reused, completed
experiments are skipped, method results are saved as soon as each method finishes,
and failures are recorded before the runner continues to the next replicate.
Existing output files that are present but invalid are never overwritten.
An interrupted experiment remains resumable from its last checkpoint step; a caught
failure is recorded in both the checkpoint and progress CSV.

Results use `{size}v{size}/replicate_{rep}` folders. Run-level progress and logs are
written to `experiment_progress.csv` and `experiment_runner.log`. The legacy
`pilot` folder is never used to detect standardized completed experiments.

To repair missing auxiliary files or checkpoint metadata when both saved method
results are valid, use `--repair-existing`. This mode reuses existing DE results
and never runs PyDESeq2 or InMoose:

```powershell
python .\project\scripts\run_subsampling_experiments.py `
  --repair-existing `
  --project-root D:\Bioinfo `
  --counts D:\Bioinfo\bio_pro_datas\GLDS-104_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv `
  --metadata D:\Bioinfo\GLDS-104_rna_seq_SampleTable_GLbulkRNAseq.csv `
  --plan .\project\results\subsampling_plan.csv `
  --sample-sizes 5 `
  --replicate-range 2 4
```

The copied runner defaults its project root to the parent of `scripts/` and looks
for the fixed plan in `results/subsampling_plan.csv` (falling back to a
project-root `subsampling_plan.csv` for compatibility). When using an external
data/output root, provide `--project-root`, `--counts`, and `--metadata` as above.
Run-level outputs and progress files are written under the selected project root
and are excluded from Git.

## Aggregation

The aggregation script reads existing replicate summaries only; it does not run
either differential-expression method. To validate the local December snapshot
without writing outputs:

```powershell
python .\project\scripts\aggregate_experiment_results.py `
  --data-root D:\Bioinfo `
  --check
```

Without `--check`, generated tables, figures, and the report go to
`project/results/aggregation_generated/` by default. The copied summary CSVs and
figures at the top level of `project/results/` are retained as the documented
snapshot.

The dry-run classifies experiments as `COMPLETE`, `REPAIRABLE`, `PENDING`, or
`BLOCKED`. Invalid existing files are preserved and reported as blocked.

## Comparison output schema

The existing validated 5v5 comparison artifacts use three historical layouts:

- Replicate 2's comparison CSV contains method-specific statistics and adjusted
  p-values, followed by shared-adjusted p-values named
  `padj_shared_pydeseq` and `padj_shared_inmoose`. Its shared-significant CSV
  contains only `gene_id`.
- Replicates 3-10 use a 9-column comparison/shared-significant layout:
  `gene_id`, `log2FoldChange_pydeseq`, `pvalue_pydeseq`,
  `log2FoldChange_inmoose`, `pvalue_inmoose`, `padj_pydeseq_shared`,
  `padj_inmoose_shared`, `significant_pydeseq`, and `significant_inmoose`.
  This layout omits `baseMean` and `direction_agrees`.
- Replicate 11 uses the canonical 11-column layout below.

Newly generated comparison and shared-significant CSVs use the same ordered
canonical columns:

1. `gene_id`
2. `baseMean`
3. `log2FoldChange_pydeseq`
4. `pvalue_pydeseq`
5. `log2FoldChange_inmoose`
6. `pvalue_inmoose`
7. `padj_pydeseq_shared`
8. `padj_inmoose_shared`
9. `significant_pydeseq`
10. `significant_inmoose`
11. `direction_agrees`

The comparison CSV contains the full valid shared raw-p-value universe. The
shared-significant CSV uses that exact schema and includes genes significant in
either method after BH adjustment on the shared universe. Existing validated
outputs are not migrated or rewritten; legacy layouts remain supported for
validation and resume.

Correlation coefficients are retained as numeric values. In agreement-summary
JSON, a correlation p-value that underflows to `0.0` is written as `null` with
its corresponding `*_correlation_pvalue_underflow` flag set to `true`. A
nonzero p-value remains numeric with the flag set to `false`; an unavailable
p-value is `null` with the flag `false`. Existing summaries are not rewritten.
