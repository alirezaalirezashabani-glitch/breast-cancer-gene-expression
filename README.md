# Breast Cancer Gene Expression Analysis

[![RNA-seq workflow](https://github.com/alirezaalirezashabani-glitch/breast-cancer-gene-expression/actions/workflows/run-gse103001.yml/badge.svg)](https://github.com/alirezaalirezashabani-glitch/breast-cancer-gene-expression/actions/workflows/run-gse103001.yml)

A reproducible R/Bioconductor workflow for paired tumour-versus-adjacent-normal RNA-seq analysis in breast cancer, with a focused assessment of apoptosis-associated genes (**BAX, BCL2, CASP3, and TP53**).

**Author:** Alireza Shabani

## Project overview

This project re-analyses the public **GSE103001** dataset to identify gene-expression differences between primary breast tumour tissue and matched adjacent non-tumour tissue. The analysis uses the patient pairing in the study design and applies DESeq2 for differential-expression testing.

This is an exploratory analysis of patient tissue. It is not an experimental treatment study and does not test beta-cyclocitral, iron-oxide nanoparticles, or MCF-7 treatment responses.

## Dataset

- **GEO accession:** [GSE103001](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103001)
- **Study:** [Scientific Reports (2017)](https://www.nature.com/articles/s41598-017-17811-2)
- **Cohort:** 22 ER-positive primary breast tumours and 22 matched adjacent non-tumour samples (44 samples from 22 patients).
- **Input:** per-sample HTSeq raw gene counts.
- **Reference annotation reported by the study:** GRCh37.75 / hg19.
- **Sample metadata:** `data/GSE103001_sample_metadata.csv`.

## Analysis workflow

The main pipeline is `scripts/make_GSE103001_figures.R`.

1. Downloads and extracts the GEO supplementary count archive.
2. Checks sample identifiers, raw integer counts, and the one-tumour/one-normal pairing for each patient.
3. Builds a gene-by-sample raw count matrix.
4. Runs paired differential-expression analysis with DESeq2.
5. Maps Ensembl identifiers to gene symbols.
6. Generates genome-wide tables, apoptosis-gene results, and publication-quality plots.

The model is:

```r
design = ~ patient_id + group
```

The primary contrast is **Tumour versus Normal**. Differential-expression significance is assessed using Benjamini–Hochberg adjusted p-values. The volcano plot additionally highlights genes with an absolute log2 fold change of at least 1.

## Visual results

The latest figures are published directly in this repository after a successful analysis run.

### Principal component analysis (PCA)

![PCA of variance-stabilized counts](docs/figures/pca_plot.png)

### Differential-expression overview

![Volcano plot](docs/figures/volcano_plot.png)

### Top variable genes

![Heatmap of top variable genes](docs/figures/top_variable_genes_heatmap.png)

### Apoptosis-associated genes

![Paired expression of apoptosis-associated genes](docs/figures/apoptosis_gene_expression.png)

If a figure is not yet displayed, the first workflow run after enabling figure publishing may still be running. The full-resolution plots and tables are also available from the latest successful run under **Actions → Artifacts**.

## Run the analysis

Use R with a compatible Bioconductor installation.

Install the required packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "GEOquery", "DESeq2", "AnnotationDbi", "org.Hs.eg.db"
))

install.packages(c("ggplot2", "pheatmap", "matrixStats"))
```

From the repository root, run:

```bash
Rscript scripts/make_GSE103001_figures.R
```

Alternatively, open the **Actions** tab and manually run **Run GSE103001 RNA-seq analysis** using `workflow_dispatch`.

## Outputs

After a successful run, the workflow uploads an artifact named **GSE103001-RNA-seq-results** containing:

| Output | Description |
| --- | --- |
| `GSE103001_counts_matrix.csv` | Raw integer gene-count matrix |
| `differential_expression.csv` | Genome-wide DESeq2 results |
| `apoptosis_gene_results.csv` | Results for BAX, BCL2, CASP3, and TP53 when mapped |
| `volcano_plot.png` | Genome-wide differential-expression overview |
| `top_variable_genes_heatmap.png` | Heatmap of the top variable genes |
| `pca_plot.png` | PCA of variance-stabilized counts |
| `apoptosis_gene_expression.png` | Paired normalized expression plots for apoptosis-associated genes |
| `analysis_sample_metadata.csv` | Sample, patient, and group mapping used in the analysis |
| `sessionInfo.txt` | R and package versions |

To download the artifact, open **Actions**, select the latest successful workflow run, and download **GSE103001-RNA-seq-results** from the run summary. Artifacts are retained for 30 days. Generated outputs are not automatically committed to the source branch.

## Preliminary findings

A summary of the successful exploratory analysis is available in [Preliminary Results](docs/PRELIMINARY_RESULTS.md). The reported differences are observational tissue-level associations and should not be interpreted as evidence of experimentally induced apoptosis or treatment efficacy.

## Important limitations

- The comparison is between patient tumour tissue and paired adjacent non-tumour tissue; it is **not** an MCF-7 cell-line experiment.
- The cohort is ER-positive. Findings should not automatically be generalized to all breast-cancer subtypes.
- The dataset contains no beta-cyclocitral or iron-oxide nanoparticle treatment groups, so it cannot establish treatment effects.
- DESeq2 is supplied raw integer counts. Normalized counts are used for visualization only.
- Gene-symbol annotation and compatibility with the study's reported genome build should be reviewed before publication.
- This research workflow is not a clinical diagnostic or treatment-response tool.

## Repository structure

```text
.
├── .github/
│   └── workflows/
│       └── run-gse103001.yml
├── data/
│   ├── GSE103001_sample_metadata.csv
│   └── sample_metadata_template.csv
├── docs/
│   ├── GENERATE_FIGURES.md
│   └── PRELIMINARY_RESULTS.md
├── scripts/
│   ├── analyze_GSE103001.R
│   ├── differential_expression.R
│   └── make_GSE103001_figures.R
├── CITATION.cff
└── README.md
```

## Citation

If you use this workflow, please cite the software using the repository's `CITATION.cff` file.

## Reproducibility

The GitHub Actions workflow runs the analysis in a Bioconductor Docker environment and stores the generated outputs as a downloadable artifact. The workflow's latest status is shown by the badge at the top of this page.
