# DESeq2-MultiBatch

Batch correction for multi-factorial RNA-seq experiments, from a model you have already fitted with DESeq2.

DESeq2 handles batch inside its model, so differential expression needs no corrected counts. PCA, heatmaps, clustering, boxplots and network analyses do need them. `MultiBatch()` produces that matrix from the fitted model, including when the batch effect differs between biological groups, such as males and females.

> **Intended use.** Corrected counts are for visualization and other downstream analysis. Run every differential expression test on the original counts, with batch in the design. Do not rerun DESeq2 on corrected counts: see [why](#why-not-test-corrected-counts).

![PCA of the day 0 samples before correction, after single correction and after double correction](figures/multibatch_pca.png)

*Day 0 samples of the example dataset. Before correction, samples separate by batch (filled or open symbols). A single correction leaves a gap in each sex, because the batch effect differs between sexes. The double correction removes it. The two groups that remain within each sex are the two genotypes.*

**Contents:** [Quick start](#quick-start) · [How it works](#how-it-works) · [Your own design](#your-own-design) · [Arguments and output](#arguments-and-output) · [Limits](#limits) · [Other tools](#other-tools) · [Example data](#example-data) · [Files](#files) · [Citation](#citation)

**Guides**, with the code and its results on one page:

1. [Correct a batch effect and check the result](https://julienroyulaval.github.io/DESeq2-MultiBatch/docs/1_batch_correction.html)
2. [Ask questions with contrasts](https://julienroyulaval.github.io/DESeq2-MultiBatch/docs/2_contrasts.html)
3. [Complex designs: genotypes, unbalanced groups, size of the batch effect](https://julienroyulaval.github.io/DESeq2-MultiBatch/docs/3_complex_design.html)
4. [How the example data were made](https://julienroyulaval.github.io/DESeq2-MultiBatch/docs/data_creation.html)

## Quick start

Install DESeq2 once:

```
install.packages("BiocManager")
BiocManager::install("DESeq2")
```

Download or clone this repository, set R's working directory to its top folder, then run:

```r
library(DESeq2)
source("R/MultiBatch.R")

# 1. Load the example data
coldata <- read.csv("data/coldata.csv", row.names = "SampleID", stringsAsFactors = TRUE)
coldata$Day <- factor(coldata$Day)
counts <- read.csv("data/counts.csv", row.names = 1, check.names = FALSE)
colnames(counts) <- rownames(coldata)

# 2. Fit the model, with batch and its interaction with sex
dds <- DESeqDataSetFromMatrix(counts, coldata,
  design = ~ Day + Batch + Genotype + Sex + Sex:Batch + Sex:Day + Treatment)
dds <- DESeq(dds)

# 3. Test on this original model
treatment_xy <- results(dds, name = "Treatment_treat1_vs_ctrl")

# 4. Correct the counts, for plots
adj <- MultiBatch(dds, batch_factor = "Batch", interact_factor = "Sex")
corrected <- adj$adjusted_counts

# 5. PCA of the corrected counts
vsd <- vst(DESeqDataSetFromMatrix(corrected, coldata, design = ~ 1))
plotPCA(vsd, intgroup = c("Sex", "Batch"))
```

For a single correction, leave `Sex:Batch` out of the design and `interact_factor` out of the call.

## How it works

The fitted model predicts what each sample would have looked like in every batch, everything else unchanged. `MultiBatch()` moves each sample from the prediction for its own batch to the average over batches.

Example with two batches: if a gene is 4 times higher in batch B than in batch A, A is multiplied by 2 and B is divided by 2. They meet at the midpoint, and neither batch serves as the reference.

- **Single correction:** one batch effect for all samples (equations 1 and 2 of the article).
- **Double correction:** a separate batch effect for each level of an interacting factor, here sex (equations 3 to 6).

Use a double correction only when the data support it, because each extra effect adds noise. Test the interaction first:

```r
interaction <- results(dds, name = "Batchb.Sexxy")
sum(interaction$padj < 0.1, na.rm = TRUE)   # genes whose batch effect differs by sex
```

Batches lining up after correction is guaranteed by the arithmetic. It is not evidence that the correction was needed.

## Your own design

`MultiBatch()` accepts any design in which the batch effect can be estimated. Interactions with batch are read from the design.

| Situation | Call |
|---|---|
| One batch factor, with or without interactions | `MultiBatch(dds, "Batch")` |
| Two batch factors | `MultiBatch(dds, c("Site", "Run"))` |
| A numeric nuisance variable as well | `MultiBatch(dds, "Run", batch_covariates = "RIN")` |
| Design written as `~ group`, or given as a matrix | `MultiBatch(dds, "Batch", model = ~ Sex * Batch)` |

It stops with an explanation when batch is missing from the design, when the metadata changed after `DESeq()`, or when batch cannot be separated from the other terms.

## Arguments and output

| Argument | Meaning |
|---|---|
| `dds` | Fitted `DESeqDataSet` |
| `batch_factor` | Batch column, or several columns |
| `interact_factor` | Optional. Checks that this interaction with batch is in the design |
| `mode` | `"center"` (default): batches meet at their average. `"reference"`: all move to one batch |
| `reference` | Batch used by `mode = "reference"`. Default: the first level |
| `use_normalized` | `TRUE` (default): correct counts normalized by size factor. `FALSE`: raw counts |
| `round_out` | `TRUE` (default): round to integers |
| `model` | Equivalent formula, when the design does not name batch |
| `batch_covariates` | Numeric nuisance columns to remove as well |
| `center_over` | `"shared"` (default): average over the batches that contain every interacting group. `"within"`: align batches inside each group only |
| `zero_batches` | `"exclude"` (default): for a gene with no reads in a batch, leave that batch out of the average. `"include"`: earlier behaviour |
| `verbose` | Print what is removed |

The function returns a list. The main elements are:

- `adjusted_counts`: the corrected matrix
- `log2_shift`: the correction applied to each gene and sample
- `gene_flags`: genes with no reads in a batch, or that did not converge
- `support`: number of samples per group and batch

Genes with no reads in one batch cannot be corrected. Filter low counts, and drop these genes before a PCA or clustering:

```r
corrected <- adj$adjusted_counts[!adj$gene_flags$zero_batch, ]
```

## Limits

- **Comparable samples are needed across batches.** If batch is fully confounded with a condition, no method can separate them.
- **The batch effect must be stable.** In the example it is assumed to be the same at day 0 and day 1. A change over time would be read as a treatment effect, and the design cannot detect it.
- **A factor that interacts with batch changes meaning.** After double correction, the difference between sexes is the average over batches, not the difference in the first batch.
- **Only means are corrected.** Differences in variance between batches remain.
- **An interaction left out of the design stays in the corrected counts.**

### Why not test corrected counts?

A rerun without batch treats the estimated batch effect as if it were known exactly, so p values come out too small. In the example dataset, fold changes are preserved but many more genes appear significant:

| Genes with adjusted p < 0.05 | Original model | DESeq2 rerun on corrected counts |
|---|---|---|
| Treatment, XY plants | 106 | 329 |
| Treatment, XX plants | 80 | 313 |

This applies to counts corrected by other tools too ([Nygaard et al. 2016](https://doi.org/10.1093/biostatistics/kxv027)).

## Other tools

limma's `removeBatchEffect` and ComBat-seq can also correct a batch effect that differs by sex, if they are given that information. On the example data the results are then nearly the same:

![PCA after double correction by MultiBatch, limma and ComBat-seq](figures/double_correction_comparison.png)

*Day 0 samples after a correction specific to each sex, by three tools. The code is in [analysis/figures.R](analysis/figures.R).*

| Situation | Suggestion |
|---|---|
| Differential expression | No corrected matrix: put batch in the DESeq2 design |
| Plots on the count scale, with a DESeq2 model already fitted | MultiBatch |
| You already work with log-scale values (VST, logCPM) | limma `removeBatchEffect` |
| Variance clearly differs between batches | ComBat-seq, on raw counts |
| Batch fully confounded with the condition | None |

## Example data

The dataset is simulated: 1,000 genes and 48 samples from a dioecious plant (XX and XY), with two genotypes, two batches and three replicates per group. Day 0 is vegetative and day 1 is early flowering.

| | Batch A | Batch B |
|---|---|---|
| Day 0, XX and XY | control | control |
| Day 1, XX | control | treated (`treat2`) |
| Day 1, XY | treated (`treat1`) | control |

Each cell holds 6 samples per sex. The day 0 controls, present in both batches, make the batch effect measurable.

Each gene is affected by every factor, so there are no true null genes. The data show how the method works and are not a benchmark of error rates. The true log2 fold changes are in `data/fold_changes.csv`, and the [data creation page](https://julienroyulaval.github.io/DESeq2-MultiBatch/docs/data_creation.html) shows every step.

## Files

| Path | Content |
|---|---|
| `R/MultiBatch.R` | The function |
| `tests/test_MultiBatch.R` | Its tests: `testthat::test_file("tests/test_MultiBatch.R")` |
| `data/` | `counts.csv`, `coldata.csv` and the true `fold_changes.csv` |
| `analysis/1_batch_correction.Rmd`, `2_contrasts.Rmd`, `3_complex_design.Rmd` | Code of the three guides |
| `analysis/data_creation.Rmd` | Creates the example data |
| `analysis/build_guides.R` | Rebuilds every page and figure: `Rscript analysis/build_guides.R` |
| `analysis/figures.R` | Draws the two figures above and Supplementary Figure S3 |
| `R/plot_style.R` | Colours, symbols and plot functions shared by all pages and figures |
| `docs/` | The guides as web pages. `JR_data_method_v9_15-01-2026.html` and `JR_data_creation_html_08-09-2025.html` are the earlier versions, kept so that existing links still work |
| `figures/` | Figures of this page and of the article's supplementary material |

Tested with R 4.5.3, DESeq2 1.50.2, limma 3.66.0 and sva 3.58.0.

<details>
<summary><b>Supplementary figures of the article</b></summary>

**Figure S1.** PCA of the day 0 samples before correction.

![Figure S1](figures/pca_raw.png)

**Figure S2.** After correction of a single batch effect with MultiBatch, limma and ComBat-seq.

![Figure S2](figures/pca_single_comp.png)

**Figure S3.** After correction of batch and its interaction with sex. limma and ComBat-seq received batches relabelled A, B (XX) and C (XY). The colour of XY B in the right panel is corrected here; it is grey in the published file.

![Figure S3](figures/pca_comp.png)

**Figure S4.** Expression of G441 at day 0, before correction, after ComBat-seq with the same A/B/C labels, and after MultiBatch. With these labels only batch A contains both sexes, so the sex difference of batch A is kept. This comes from the labels, not from ComBat-seq: run once per sex, it gives a result close to MultiBatch.

![Figure S4](figures/combat_comparison.png)

</details>

## Citation

Roy, J., Monthony, A.S., and Torkamaneh, D. 2026. DESeq2-MultiBatch: batch correction for multi-factorial RNA-seq experiments. *Genome* 69: 1–6. [doi:10.1139/gen-2025-0049](https://doi.org/10.1139/gen-2025-0049)

Preprint: [doi:10.1101/2025.04.20.649392](https://doi.org/10.1101/2025.04.20.649392)

## Licence and further reading

The code is released under the [MIT licence](LICENSE).

- [Analyzing RNA-seq data with DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html), the package vignette
- [RNA-seq workflow: gene-level exploratory analysis and differential expression](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html)
- [A guide to creating design matrices for gene expression experiments](https://doi.org/10.12688/f1000research.27893.1) (Law et al. 2020)
