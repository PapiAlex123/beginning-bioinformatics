# Sample-Size Sensitivity and Method Agreement in Spaceflight Differential Expression

**A Benchmark on NASA RR-1 Mouse Soleus RNA-seq**

## Project Overview

This individual bioinformatics project investigates how biological replicate number affects agreement between two differential-expression analysis methods, PyDESeq2 and InMoose, using NASA Rodent Research-1 (RR-1) mouse soleus RNA-seq data.

The project compares Space Flight and Ground Control samples and evaluates how significant-gene overlap and log2 fold-change agreement change across balanced subsampling designs.

The primary focus is method agreement and sample-size sensitivity, not determining which method is biologically correct.

## Research Question

How does biological replicate number affect agreement between PyDESeq2 and InMoose when identifying spaceflight-associated expression changes in mouse soleus?

## Dataset

- **Source:** NASA Open Science Data Repository (OSDR)
- **Study:** OSD-104 / GLDS-104
- **Experiment:** Rodent Research-1 (RR-1)
- **Tissue:** Mouse soleus muscle
- **Organism:** *Mus musculus*
- **Samples:** 12 total
- **Groups:** 6 Space Flight and 6 Ground Control
- **Data type:** Bulk RNA-seq gene count data
- **Count matrix:** 57,186 genes × 12 samples

Dataset: [NASA OSDR – OSD-104](https://osdr.nasa.gov/bio/repo/data/studies/OSD-104)

The STAR unnormalized count matrix was validated for integer, nonnegative values, missing values, and duplicate gene identifiers. The matrix contained 24,649 all-zero genes and 32,537 genes with at least one count.

## Methods and Experimental Design

The analysis began in Google Colab and later moved to a local Python environment in VS Code as the experiment expanded into a repeated subsampling workflow.

### Data processing and exploration

- Count matrix validation and metadata alignment
- Sample quality checks
- Exploratory Principal Component Analysis (PCA)
- PCA using log2(CPM + 1) for the 500 most variable genes
- Differential-expression analysis

The first two PCA components explained 59.93% and 8.13% of the variance, respectively. PCA was used descriptively and not to exclude samples.

### Differential-expression methods

**PyDESeq2**
- Design: `~condition`
- Reference group: Ground Control
- Contrast: Space Flight versus Ground Control
- Default ratio-based size-factor estimation
- Wald test

**InMoose**
- InMoose edgepy with R edgeR normalization
- TMM normalization factors
- Cox-Reid common and tagwise dispersion estimation
- GLM with tagwise dispersion
- Likelihood-ratio test for the Flight coefficient

### Sample-size benchmarking

A fixed balanced subsampling plan specifies 100 selections for each design:

| Design | Samples per group | Planned runs |
|---|---:|---:|
| 3v3 | 3 | 100 |
| 4v4 | 4 | 100 |
| 5v5 | 5 | 100 |
| **Total** | | **300** |

For each selection, both methods were run on the same selected samples.

### Comparison metrics

- **Jaccard similarity:** Overlap between significant-gene sets.
- **Pearson correlation:** Agreement between log2 fold-change estimates.
- **Spearman correlation:** Rank agreement between log2 fold-change estimates.
- **Direction agreement:** Matching fold-change signs among genes significant in at least one method.
- **Significant-gene counts:** Mean number of genes identified by each method.

For the comparison, genes had to have valid raw p-values from both methods. Benjamini-Hochberg adjustment was recalculated separately for each method over this shared gene universe. Significance was defined as adjusted p-value < 0.05.

## Results

### Experiment completion

At the December 1, 2026 aggregation snapshot:

- 3v3: 100/100 completed and validated
- 4v4: 100/100 completed and validated
- 5v5: 53 of 100 planned runs had validated summaries available
- **Total: 253/300 validated runs**

The 5v5 results are preliminary: 47 summaries were unavailable. Replicate 54 was marked as running in the local progress record, which is not included in this repository. Aggregation used existing agreement-summary files only; it did not rerun differential-expression analyses.

### Method agreement

| Design | PyDESeq2 mean significant genes | InMoose mean significant genes | Mean Jaccard (SD) | Pearson | Spearman |
|---|---:|---:|---:|---:|---:|
| 3v3 | 2,219 | 3,285 | 0.5401 (0.0191) | 0.9683 | 0.9951 |
| 4v4 | 3,364 | 4,484 | 0.6313 (0.0142) | 0.9598 | 0.9931 |
| 5v5* | 4,303 | 5,521 | 0.6894 (0.0064) | 0.9509 | 0.9910 |

*5v5 includes 53 of the 100 planned runs.*

Direction agreement was 100% among the union of significant genes for all three designs. This does not mean both methods identified identical significant-gene sets.

### Main observations

- Mean Jaccard similarity increased with sample size, from 0.5401 at 3v3 to 0.6894 at 5v5.
- Observed Jaccard variability decreased across the completed designs.
- Pearson and Spearman correlations remained high, although their means declined modestly as sample size increased.
- InMoose identified more significant genes on average than PyDESeq2 in the completed runs.

These findings describe agreement between the two methods. A higher number of significant genes does not establish greater biological accuracy.

## Full-Data Contextual Comparison

A separate 6v6 comparison produced the following results:

- Shared valid-p-value universe: 32,442 genes
- PyDESeq2 significant genes: 5,120
- InMoose significant genes: 6,395
- Shared significant genes: 4,876
- Jaccard similarity: 0.7344
- Pearson correlation: 0.9432
- Spearman correlation: 0.9886
- Direction agreement: 100%

This comparison is contextual rather than a ground-truth benchmark. No separate standalone script for generating the full-data comparison was located. The preserved Colab notebook contains the code and outputs for that comparison.

## Limitations

- The study contains only six biological samples per condition.
- Subsampling selections reuse and overlap the same original cohort.
- Repeated selections are not independent biological experiments.
- Some identical sample selections produced slightly different stored metrics; the cause remains unresolved.
- Only one study and one tissue were investigated.
- The 5v5 results are preliminary.
- Neither PyDESeq2 nor InMoose is treated as biological ground truth.
- Flight and Ground Control animals may differ in environmental conditions beyond microgravity.
- No verified low-expression filtering sensitivity result is available.

## Reproducibility and Software Environment

The repeated experiment workflow was moved from Google Colab to local VS Code to support persistent outputs, checkpoints, resumption of incomplete runs, and aggregation.

The inspected local environment included the following versions:

| Software | Version |
|---|---|
| Python | 3.12.10 |
| PyDESeq2 | 0.7.0 |
| InMoose | 0.9.1 |
| NumPy | 2.5.5 |
| pandas | 3.1.2 |
| SciPy | 1.18.1 |
| statsmodels | 0.15.0 |
| Matplotlib | 3.11.2 |
| seaborn | 0.13.2 |
| R | 4.6.2 |
| edgeR | 5.0.0 |
| limma | 4.0.0 |
| statmod | 1.5.2 |

These versions were read from the local Python virtual environment and configured R installation on December 2, 2026. See [`environment/environment_versions.txt`](environment/environment_versions.txt). This is an environment record, not a dependency lockfile.

**Runtime readiness note:** Package version metadata is present, but Windows Application Control blocked native extension loading during validation: the local virtual environment's pandas `hashtable` DLL, InMoose `edgepy_cpp`, and R's `limma.dll`. The copied runner's dry-run consequently failed its R package preflight. No differential-expression analysis was launched. Resolve these execution-policy blocks and rerun the dry-run before using `--run`.

The local experiment workflow uses a fixed subsampling plan, progress tracking, resumable per-replicate outputs, logs, and aggregation. Raw data and run-level output folders are not included in this repository.

The original Colab notebook represents an earlier analysis snapshot and does not use exactly the same InMoose normalization and dispersion workflow as the local runner. Its outputs should not be treated as interchangeable with the local experiment results.

## Repository Contents

The repository contains the original Colab analysis notebook and, in this organized project snapshot, the local runner, aggregation script, tests, fixed plan, selected aggregate summaries, figures, documentation, and environment version record:

```text
project/
├── README.md
├── ai_usage.md
├── NASA_RR1_Sample_Size_Benchmark.ipynb
├── scripts/
│   ├── run_subsampling_experiments.py
│   └── aggregate_experiment_results.py
├── tests/
│   └── test_run_subsampling_experiments.py
├── docs/
│   └── README_experiment_runner.md
├── results/
│   ├── subsampling_plan.csv
│   ├── experiment_results_all_replicates.csv
│   ├── experiment_summary_by_sample_size.csv
│   ├── experiment_presentation_summary.csv
│   └── figures/
└── environment/
    └── environment_versions.txt
```

The local VS Code experiment workflow is implemented in the scripts; no separate VS Code notebook was found. Raw NASA inputs, the virtual environment, temporary/log files, full replicate folders, and the large backup archive are intentionally excluded.

## How to Use

The original exploratory notebook can be opened in Google Colab and is preserved unchanged in the repository.

The repeated subsampling workflow was developed and executed locally in VS Code. The runner is dry-run-first. From the repository root, validate the original local analysis workspace without running differential expression:

```powershell
python .\project\scripts\run_subsampling_experiments.py `
  --dry-run `
  --project-root D:\Bioinfo `
  --counts D:\Bioinfo\bio_pro_datas\GLDS-104_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv `
  --metadata D:\Bioinfo\GLDS-104_rna_seq_SampleTable_GLbulkRNAseq.csv `
  --plan D:\Bioinfo\subsampling_plan.csv
```

The fixed plan is also included at `project/results/subsampling_plan.csv`. Reproducing the benchmark requires the source count matrix and metadata, compatible Python and R environments, the runner, the plan, and the aggregation script. Raw inputs remain local and must be obtained from NASA OSDR.

The aggregation script can validate or summarize existing per-replicate output folders from an external data root. It does not rerun either differential-expression method. See [`docs/README_experiment_runner.md`](docs/README_experiment_runner.md) for command details.

NASA OSDR provides the publicly available source dataset.

## AI Usage

AI tools were used as assistants during development:

- **ChatGPT:** Python coding assistance, troubleshooting, planning, interpretation, and review.
- **Claude:** Code explanations, organization, documentation, writing assistance, and feedback.
- **GitHub Copilot:** Development assistance, code inspection, troubleshooting, and project-material refinement.

The researcher executed the analyses and is responsible for verifying the code, outputs, figures, interpretations, and final project content.

See [ai_usage.md](ai_usage.md) for additional details.

## References

1. Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: A practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57(1), 289–300.
2. Colange, M., et al. (2025). Differential expression analysis with InMoose, the integrated multi-omic open-source environment in Python. *BMC Bioinformatics*, 26, 160.
3. Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15, 550.
4. Muzellec, B., et al. (2023). PyDESeq2: A Python package for bulk RNA-seq differential expression analysis. *Bioinformatics*, 39(9), btad547.
5. NASA Open Science Data Repository. (2017). Rodent Research-1 (RR1) NASA validation flight: Mouse soleus muscle transcriptomic and epigenomic data (OSD-104 / GLDS-104).
6. Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: A Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics*, 26(1), 139–140.
7. Schurch, N. J., et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA*, 22(6), 839–851.
