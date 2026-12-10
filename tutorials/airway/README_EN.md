# Differential gene expression (DEG) and functional annotation of RNA-seq data from the airway experiment

This tutorial guides you through the analysis of RNA-seq data from human airway smooth muscle cells exposed to dexamethasone. We use `DESeq2` to identify differentially expressed genes (DEG), `ggplot2` and `pheatmap` to visualize data, and `gprofiler2` for functional enrichment (GO, KEGG and Reactome).

It is the counterpart of the [Pasilla analysis](../pasilla/README.md), extended to cover paired experimental designs, log2 fold-change shrinkage, human gene annotation and selection of the statistical background for enrichment. The methodological foundations are the official Bioconductor [rnaseqGene workflow](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html) and [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

The [airway_EN.R script](airway_EN.R) contains the same code in the same order, with numbered RStudio sections. [Polish version](README.md) · [Archived example results](../../example-results/airway/README.md).

> **How to use this tutorial:** run the R code chunks sequentially in one R/RStudio session. Later chunks use objects created earlier. No FASTQ download or read mapping is required. Internet access is needed for package installation and live g:Profiler queries. Optional extensions may be skipped without changing the basic analysis. Archived results can be explored separately without contacting g:Profiler.

> **Research theme:** The impact of bioinformatic decisions on analytical results and biological conclusions.
>
> **Part I — Practical Workshop:** from raw counts to publication-oriented tables and figures. **Part II — Scientific Exploration & Discussion:** formulating questions, testing parameters and evaluating the stability of DEG and functional enrichment. Do the same data lead to the same biological conclusions?

## Contents

1. [Introduction](#1-introduction)
2. [Required R packages](#2-required-r-packages)
3. [Loading and preparing data](#3-loading-and-preparing-data)
4. [Experimental design and the DESeqDataSet object](#4-experimental-design-and-the-deseqdataset-object)
5. [Quality control and exploratory data analysis](#5-quality-control-and-exploratory-data-analysis)
6. [Differential expression analysis with DESeq2](#6-differential-expression-analysis-with-deseq2)
7. [Filtering results and identifying DEG](#7-filtering-results-and-identifying-deg)
8. [Gene annotation](#8-gene-annotation)
9. [Visualization of results](#9-visualization-of-results)
10. [Functional analysis with gprofiler2](#10-functional-analysis-with-gprofiler2)
11. [Additional analyses and discussion](#11-additional-analyses-and-discussion)
12. [Export and reproducibility](#12-export-and-reproducibility)
13. [Summary](#13-summary)
14. [Literature and source materials](#14-literature-and-source-materials)
15. [Scientific questions and experimental plan](#15-scientific-questions-and-experimental-plan)
16. [Fitting models: pre-filtering, design and independent filtering (Q1, Q2, Q4)](#16-fitting-models-pre-filtering-design-and-independent-filtering-q1-q2-q4)
17. [DEG variants: individual decisions and combinations (Q1–Q6)](#17-deg-variants-individual-decisions-and-combinations-q1q6)
18. [Venn diagrams, UpSet and gene stability (Q1–Q6, Q10)](#18-venn-diagrams-upset-and-gene-stability-q1q6-q10)
19. [Impact of DEG selection on functional enrichment (Q7, Q9)](#19-impact-of-deg-selection-on-functional-enrichment-q7-q9)
20. [Impact of g:Profiler parameters with a fixed gene list (Q8, Q9)](#20-impact-of-gprofiler-parameters-with-a-fixed-gene-list-q8-q9)
21. [Functional term comparison — diagrams, heatmaps and stability (Q7–Q10)](#21-functional-term-comparison--diagrams-heatmaps-and-stability-q7q10)
22. [Experimental summary and scientific discussion (Q1–Q10)](#22-experimental-summary-and-scientific-discussion-q1q10)

# PART I. Workshop — from raw counts to publication-ready results

## 1. Introduction

### 1.1. Biological context

The data originate from Himes et al. (2014), who investigated the transcriptomic response of primary human airway smooth muscle (ASM) cells to dexamethasone, a synthetic glucocorticoid. Cells from four donors were exposed to 1 µM dexamethasone for 18 hours or to the corresponding vehicle in the control group.

The `airway` package provides eight samples: one untreated and one dexamethasone-treated sample for each of four cell lines. The source data are available in GEO under accession [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).

### 1.2. Aim of the analysis

We want to identify genes whose expression changes in response to dexamethasone after accounting for differences between cell lines. We then assess whether specific functions, biological processes or pathways are over-represented among the identified genes.

| Cell line (`cell`) | Control (`untrt`) | Dexamethasone (`trt`) |
|---|---|---|
| N61311 | SRR1039508 | SRR1039509 |
| N052611 | SRR1039512 | SRR1039513 |
| N080611 | SRR1039516 | SRR1039517 |
| N061011 | SRR1039520 | SRR1039521 |

There are four biological pairs, not eight independent donors. The statistical model includes the cell line as a blocking factor.

### 1.3. Analysis workflow

```mermaid
flowchart TD
    A[airway: raw counts and metadata] --> B[Data checks and filtering]
    B --> C[DESeqDataSet: cell + dex]
    C --> D[VST, PCA and sample distances]
    C --> E[Normalization, dispersion, NB model]
    E --> F[Wald test and BH correction]
    F --> G[DEG and gene annotation]
    G --> H[MA, Volcano, heatmap, counts plot]
    G --> I[g:Profiler: GO, KEGG, Reactome]
    H --> J[Export results]
    I --> J
```

## 2. Required R packages

> **DO THIS BEFORE THE SEMINAR:** complete installation and environment checks before class. Packages already installed do not need to be reinstalled.

Install compatible versions of R and Bioconductor, and RStudio or another R IDE. Use `BiocManager` for Bioconductor packages and `install.packages()` for CRAN packages. The following code installs only missing packages.

```r
# Install BiocManager if needed
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

# Bioconductor packages
bioc_packages <- c("airway", "DESeq2", "SummarizedExperiment",
                   "apeglm", "AnnotationDbi", "org.Hs.eg.db")

# CRAN packages
cran_packages <- c("RColorBrewer", "pheatmap", "ggplot2", "dplyr",
                   "ggrepel", "gprofiler2", "svglite",
                   "ggVennDiagram")

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

# Load libraries
library(airway)
library(DESeq2)
library(SummarizedExperiment)
library(RColorBrewer)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(gprofiler2)
stopifnot(all(vapply(c(bioc_packages, cran_packages), requireNamespace,
                     logical(1), quietly = TRUE)))
```

We use `apeglm` to stabilize effect-size estimates and `AnnotationDbi` and `org.Hs.eg.db` for local gene ID mapping. Their functions are called with `::` to avoid namespace conflicts.

```r
# Check the environment
R.version.string
BiocManager::version()
packageVersion("DESeq2")
packageVersion("airway")
packageVersion("gprofiler2")

# Set the repository root as the working directory if needed.
# Example path — uncomment and adapt to your own system:
# setwd("D:/GIT/GitHub/DESeq2-tutorial/")
getwd()
out_dir <- file.path("results", "airway")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
```

## 3. Loading and preparing data

### 3.1. Loading the airway object

Unlike the `pasilla` package, where counts and metadata are imported from separate files, `airway` provides a `RangedSummarizedExperiment` object. It integrates measurements, sample descriptions and genomic feature information. For teaching, we also export two separate files corresponding to typical outputs of fragment counting (e.g. featureCounts or HTSeq) and the experimental design table. These are actual unfiltered package data, not simulated data or a new FASTQ mapping experiment.

```r
# Load data from the installed package
data("airway", package = "airway")
se <- airway

# Basic information about the object
class(se)
se
dim(se)
assayNames(se)
```

The number of genomic features may vary with the package version. The reference run used airway 1.32.0 and contained 63,677 features and eight samples. Not all features have detectable expression. Check the exact dimensions of your installed version.

### 3.2. Raw count matrix

```r
# Rows = genes; columns = samples
cts <- assay(se)
dim(cts)
head(cts)
head(rownames(cts))
colnames(cts)

# Counts must be non-negative integers with no missing values
stopifnot(all(is.finite(cts)), all(cts >= 0),
          all(cts == floor(cts)), !anyDuplicated(rownames(cts)))

# Export the full matrix before filtering for distribution via GitHub.
# FALSE: retain existing downloaded files.
export_input_files <- TRUE
input_dir <- file.path("datasets", "airway")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
if (export_input_files) {
  write.table(data.frame(gene_id = rownames(cts), cts, check.names = FALSE),
              file.path(input_dir, "counts.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
}
```

DESeq2 requires raw counts (here, numbers of fragments assigned to genes), not TPM, FPKM, CPM, logarithms or previously normalized counts. DESeq2 estimates its own normalization factors and models the mean–variance relationship.

### 3.3. Sample metadata

```r
coldata <- as.data.frame(colData(se))
coldata
coldata[, c("cell", "dex")]

# Are sample IDs identical and in the same order?
stopifnot(identical(colnames(cts), rownames(coldata)))

# Experimental design
with(coldata, table(cell, dex))

# Export metadata with an explicit sample identifier.
if (export_input_files) {
  write.table(data.frame(sample_id = rownames(coldata), coldata, check.names = FALSE),
              file.path(input_dir, "coldata.tsv"), sep = "\t",
              quote = TRUE, row.names = FALSE)
  writeLines(c(paste("airway version:", packageVersion("airway")),
               paste("Dimensions:", nrow(cts), "genes x", ncol(cts), "samples"),
               "Source: Himes et al. (2014), GSE52778; Bioconductor airway"),
             file.path(input_dir, "data_provenance.txt"))
}
```

`cell` identifies the cell line/donor and `dex` denotes the experimental condition (`untrt` or `trt`). Other metadata fields document the origin of the samples but are not necessarily required in the model. The `albut` column, if present, does not distinguish the eight samples in this dataset.

### 3.4. Genomic information

```r
# Inspect the genomic ranges of genes
head(rowRanges(se), 3)
head(rowData(se))
```

Genes are identified by Ensembl IDs (e.g. ENSG...). We retain these as the primary key even after adding gene symbols. The package uses historical genome annotation, so current databases may not recognize every ID. Current annotation is not an exact reproduction of the annotation used during read counting.

### 3.5. Classical import from two files (alternative)

The files `datasets/airway/counts.tsv` and `coldata.tsv` can be used as if they were outputs from your own analytical pipeline. Generate them in sections 3.2–3.3 or run `scripts/01_export_airway_inputs.R` from the repository root. The full raw matrix is not included in the repository update. The exporter records the package version and provenance in `data_provenance.txt`. To use previously exported files without overwriting them, set `export_input_files <- FALSE` in 3.2. This tutorial checks agreement with the local airway object; explain any discrepancy between package versions rather than combining incompatible inputs. `DESeqDataSetFromMatrix()` itself does not require the airway data package when applied to your own data. Do not confuse raw counts with normalized counts. The matrix route does not retain genomic coordinates; section 3.4 uses the package object.

```r
# Classical import: identifiers in the first column of both files.
cts_file <- as.matrix(read.delim(file.path(input_dir, "counts.tsv"),
                                 row.names = 1, check.names = FALSE))
coldata_file <- read.delim(file.path(input_dir, "coldata.tsv"),
                          row.names = 1, check.names = FALSE,
                          stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(colnames(cts_file)), !anyDuplicated(rownames(coldata_file)),
          setequal(colnames(cts_file), rownames(coldata_file)),
          is.numeric(cts_file), all(is.finite(cts_file)), all(cts_file >= 0),
          all(cts_file == floor(cts_file)), !anyDuplicated(rownames(cts_file)))
coldata_file <- coldata_file[colnames(cts_file), , drop = FALSE]
coldata_file$cell <- factor(coldata_file$cell)
coldata_file$dex <- factor(coldata_file$dex, levels = c("untrt", "trt"))
stopifnot(!anyNA(coldata_file$cell), !anyNA(coldata_file$dex),
          identical(colnames(cts_file), rownames(coldata_file)),
          identical(as.character(coldata_file$cell), as.character(coldata$cell)),
          identical(as.character(coldata_file$dex), as.character(coldata$dex)),
          isTRUE(all.equal(cts_file, cts, check.attributes = TRUE)) ||
            (identical(dimnames(cts_file), dimnames(cts)) && all(cts_file == cts)))
# Alternative object: use this instead of the packaged object in 4.1.
dds_from_files <- DESeqDataSetFromMatrix(countData = cts_file,
                                       colData = coldata_file,
                                       design = ~ cell + dex)
print(dds_from_files)
# TRUE: use file data in 4.1; FALSE: retain genomic information from the package.
use_count_files <- FALSE
```

## 4. Experimental design and the DESeqDataSet object

### 4.1. Design formula

DESeq2 integrates counts, metadata and the model specification in a `DESeqDataSet` object. We use an additive multifactor model:

```r
# Set factor levels explicitly
se$cell <- factor(se$cell)
se$dex <- factor(se$dex, levels = c("untrt", "trt"))
stopifnot(!anyNA(se$cell), !anyNA(se$dex))
stopifnot(all(table(se$cell, se$dex) == 1))

# Check the design matrix
model_matrix <- model.matrix(~ cell + dex, data = as.data.frame(colData(se)))
model_matrix
stopifnot(qr(model_matrix)$rank == ncol(model_matrix))

# Construct the object directly from SummarizedExperiment
dds <- if (use_count_files) dds_from_files else DESeqDataSet(se, design = ~ cell + dex)
dds
design(dds)
levels(dds$dex)
```

The model `~ cell + dex` estimates the dexamethasone effect after accounting for differences between cell lines. It assumes a common treatment effect on the log scale across lines; it does not test a different treatment effect for each donor. The interaction model `~ cell * dex` would be saturated in this design (one sample per combination), preventing ordinary residual-based dispersion estimation.

Using `untrt` as the reference level makes a positive log2FoldChange correspond to higher expression after dexamethasone exposure.

> Set `use_count_files <- TRUE` in 3.5 to use the classical import instead of the packaged object. Both contain the same counts and design. By default, the packaged object retains genomic information. Part II still uses the full `se` as its source of the same counts.

### 4.2. Gene pre-filtering

Very low counts provide little information and increase computational costs. We use a transparent teaching rule: retain a gene if it has at least 10 counts in at least four samples (the number of samples in one group). Expression need not be present in both groups, because treatment might switch a gene on or off.

```r
n_genes_original <- nrow(dds)
min_samples <- min(table(dds$dex))
keep <- rowSums(counts(dds) >= 10) >= min_samples

dds <- dds[keep, ]
cat("Genes before filtering:", n_genes_original, "\n")
cat("Genes after filtering:", nrow(dds), "\n")
cat("Genes removed:", sum(!keep), "\n")

# Keep an unfitted object for later model comparison
dds_input <- dds
```

This is not a universal threshold and may differ from the official `rnaseqGene` example. Pre-filtering is separate from independent filtering in `results()`. Specify the rule before examining statistical results, rather than choosing it to obtain a desired result.

## 5. Quality control and exploratory data analysis

### 5.1. Library sizes and number of detected genes

The count matrix supports expression-level quality assessment but does not replace earlier checks of read quality, alignment or library composition. Calculate whole-library metrics using the unfiltered matrix.

```r
sample_qc <- data.frame(
  sample = colnames(cts),
  cell = se$cell,
  dex = se$dex,
  library_size = colSums(cts),
  detected_genes = colSums(cts > 0)
)
sample_qc

library_plot <- ggplot(sample_qc, aes(x = sample, y = library_size / 1e6,
                                      fill = dex)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c(untrt = "#4575B4", trt = "#D73027")) +
  labs(x = "Sample", y = "Assigned fragments (millions)",
       fill = "Treatment", title = "Library sizes") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(library_plot)

# Common theme and colors for publication figures
treatment_colors <- c(untrt = "#4575B4", trt = "#D73027")
theme_publication <- function(base_size = 12) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
          plot.title = element_text(face = "bold"),
          legend.position = "bottom")
}
```

Different numbers of assigned fragments do not necessarily indicate technical problems; they are one reason normalization is needed. Do not automatically discard samples based on one plot.

### 5.2. Variance stabilizing transformation (VST)

In raw counts, high means generally accompany high variances. We use VST for exploratory analysis to reduce the dominance of highly expressed genes in distance calculations and PCA.

```r
# Initial normalization for exploratory analysis
# Inference will still use raw counts
dds <- estimateSizeFactors(dds)

# Initial exploration without using the design
vsd_qc <- vst(dds, blind = TRUE)
head(assay(vsd_qc))

# Alternative transformation (optional; slower)
# rld_qc <- rlog(dds, blind = TRUE)
```

`blind` controls **how the mean–variance relationship is estimated**, not whether PCA knows sample labels. VST transforms normalized counts; it is not used to calculate DEG tests.

| Argument | What DESeq2 does | Intended use |
|---|---|---|
| `blind = TRUE` | Ignores the design while estimating the dispersion trend, treating differences between samples as variation not explained by predictors. | Initial quality assessment without relying on the experimental design. |
| `blind = FALSE` | Accounts for the design in dispersion estimation; `varianceStabilizingTransformation()` can reuse a fitted trend, whereas fast `vst()` estimates a trend from a subset of genes. | Exploration and heatmaps when the design is known and biological differences may be large. |

For example, if dexamethasone consistently increases expression in all four pairs, `blind=TRUE` may treat part of that systematic difference as variability. With `blind=FALSE`, the design can account for treatment during trend estimation, potentially changing the scaling of low-expression genes. **Neither choice subtracts the cell-line or treatment effect from the VST matrix**, corrects batch effects, or changes the raw counts used for inference. In section 9.3 we compare PCA after both transformations using the same number of genes. PCA axes are estimated separately and can flip or rotate; compare sample relationships, not the signs of coordinates.

### 5.3. PCA plot (Principal Component Analysis)

PCA reduces the dimensionality of expression data to display samples as points. The first two components describe the two directions of greatest variation among the selected genes. By default, `plotPCA()` uses the 500 genes with highest variance in transformed data.

```r
pca_data <- plotPCA(vsd_qc, intgroup = c("dex", "cell"),
                    ntop = 500, returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)
# Standard DESeq2 plot as a reference
print(plotPCA(vsd_qc, intgroup = c("dex", "cell")))
# Sample identifiers — name comes from plotPCA()
pca_data$sample <- pca_data$name

pca_plot <- ggplot(pca_data, aes(PC1, PC2)) +
  geom_line(aes(group = cell), color = "grey65", linewidth = 0.5) +
  geom_point(aes(color = dex, shape = cell), size = 4) +
  geom_text_repel(aes(label = sample), size = 3, seed = 42,
                  max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = treatment_colors,
                     labels = c(untrt = "Untreated", trt = "Treated")) +
  labs(title = "PCA of airway samples (VST)",
       x = paste0("PC1: ", percent_var[1], "% variance"),
       y = paste0("PC2: ", percent_var[2], "% variance"),
       color = "Treatment", shape = "Cell line") +
  coord_equal() + theme_publication()
print(pca_plot)
```

Color indicates treatment, shape indicates donor/cell line, labels identify SRR samples, and lines connect paired samples. Consider both treatment and donor variation. VST does not remove `cell`, and PCA is not a test of differential expression. The percentages of explained variance refer to the genes used in PCA.

### 5.4. Sample distance heatmap

Calculate Euclidean distances between samples from the VST matrix. A small distance indicates similar expression profiles. The heatmap helps identify sample groupings and possible outliers.

```r
sample_dists <- dist(t(assay(vsd_qc)))
sample_dist_matrix <- as.matrix(sample_dists)
sample_labels <- paste(vsd_qc$cell, vsd_qc$dex, sep = " / ")
rownames(sample_dist_matrix) <- colnames(sample_dist_matrix) <- sample_labels

sample_ann <- as.data.frame(colData(vsd_qc)[, c("cell", "dex")])
rownames(sample_ann) <- sample_labels
colors_dist <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

sample_heatmap <- pheatmap(
  sample_dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  annotation_col = sample_ann,
  col = colors_dist,
  main = "Sample distances (VST)",
  angle_col = 45, silent = TRUE
)
grid::grid.newpage()
grid::grid.draw(sample_heatmap$gtable)
```

## 6. Differential expression analysis with DESeq2

### 6.1. Statistical model

DESeq2 uses a generalized linear model (GLM) with a negative binomial distribution. For each gene, expected counts depend on the normalization factor and the model predictors. Variance depends on both the mean and gene-specific dispersion, allowing overdispersion relative to a Poisson model.

Here the estimated effect of `dex` accounts for differences in baseline expression between cell lines. A simplified model is `log2(q) = intercept + cell_effect + dex_effect`, where `q` is expected expression after accounting for normalization. The model is fitted separately for each gene.

### 6.2. Normalization — size factors

The default median-of-ratios method uses relative count ratios between samples. For genes with a positive geometric mean, counts are divided by that mean; the median of these ratios in each sample is the basis for its size factor. The method assumes a sufficiently stable part of the transcriptome to estimate relative count scaling.

```r
# Size factors were already estimated during quality control
sizeFactors(dds)

# Normalized counts
norm_counts <- counts(dds, normalized = TRUE)
head(norm_counts)

normalization_tab <- data.frame(
  sample = colnames(dds),
  cell = dds$cell, dex = dds$dex,
  library_size = colSums(cts)[colnames(dds)],
  size_factor = sizeFactors(dds)
)
normalization_tab
```

Normalized counts can describe the expression of the same gene across samples. They do not automatically correct donor effects, measure absolute RNA molecule numbers or account for gene length, so they should not be directly interpreted as comparable expression levels of different genes.

### 6.3. Running the main DESeq analysis

`DESeq()` performs normalization (if not already performed), dispersion estimation, model fitting and coefficient testing. Gene-specific dispersions are stabilized using information from the overall trend. We use the default Wald test.

```r
dds <- DESeq(dds)
resultsNames(dds)
```

> For teaching, these steps can be separated into `estimateSizeFactors()`, `estimateDispersions()` and `nbinomWaldTest()`. There is no need to repeat them after `DESeq()`.

### 6.4. Extracting results

Specify the contrast explicitly to avoid ambiguity about the direction of change. `alpha = 0.05` is the target FDR used when optimizing independent filtering. **It is not a filter on nominal `pvalue`, nor does it remove all rows with `padj >= 0.05`.** DESeq2 selects a threshold on mean normalized counts to increase the number of rejections at the target FDR. We apply `padj < 0.05` explicitly later. `summary(res)` also uses this alpha value.

```r
padj_threshold <- 0.05
log2FC_threshold <- 1

res <- results(dds, contrast = c("dex", "trt", "untrt"),
               alpha = padj_threshold)
head(res)
summary(res)

# Definitions of result-table columns
mcols(res)$description
```

| Column | Meaning |
|---|---|
| `baseMean` | Mean normalized counts across all samples. |
| `log2FoldChange` | Estimated dexamethasone effect on the log2 scale, accounting for cell line. |
| `lfcSE` | Standard error of the log2FoldChange estimate. |
| `stat` | Wald test statistic. |
| `pvalue` | Nominal p-value for testing a zero effect. |
| `padj` | p-value adjusted by Benjamini–Hochberg (BH). |

#### 6.4.1. Fold change and log2 fold change

Fold change (FC) is the ratio of estimated expression in treated versus untreated cells. Decreases lie between 0 and 1, whereas increases exceed 1 and have no upper bound. On a log2 scale reciprocal changes have equal magnitude and opposite signs; no change is zero. `FC = 2^log2FC`; FC equal to zero has no finite logarithm. In DESeq2 the effect is estimated from the model, not simply calculated as the ratio of group means.

![Linear FC and symmetric log2FC scales — teaching example](figures/fold_change_scales.svg)

*Teaching illustration: reciprocal increases and decreases are symmetric on the log2 scale. The R code below produces an analogous figure.*

| FC | log2FC | Interpretation |
|---:|---:|---|
| 0.125 | −3 | Eightfold lower |
| 0.25 | −2 | Fourfold lower |
| 0.5 | −1 | Twofold lower |
| 1 | 0 | No change |
| 2 | 1 | Twofold higher |
| 4 | 2 | Fourfold higher |
| 8 | 3 | Eightfold higher |

```r
# Teaching figure: identical changes on linear and log2 scales.
fc_example <- data.frame(log2FC = -3:3, FC = 2^(-3:3))
fc_example$change <- factor(sign(fc_example$log2FC), levels = c(-1, 0, 1),
                            labels = c("Down", "No change", "Up"))
fc_long <- rbind(data.frame(fc_example, scale = "Fold change", value = fc_example$FC),
                 data.frame(fc_example, scale = "Log2 fold change", value = fc_example$log2FC))
fc_ref <- data.frame(scale = c("Fold change", "Log2 fold change"), baseline = c(1, 0))
fc_plot <- ggplot(fc_long, aes(factor(log2FC), value, fill = change)) +
  geom_col(width = 0.65) + geom_hline(data = fc_ref, aes(yintercept = baseline), linetype = 2) +
  geom_text(aes(label = value), vjust = ifelse(fc_long$value < 0, 1.3, -0.3), size = 3) +
  facet_wrap(~ scale, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c(Down = "#4575B4", "No change" = "grey55", Up = "#D73027")) +
  scale_y_continuous(expand = expansion(mult = c(0.16, 0.16))) +
  labs(x = "Equivalent log2 fold change", y = NULL, fill = NULL,
       title = "Fold change vs log2 fold change") + theme_publication()
print(fc_plot)
```

#### 6.4.2. Wald test — effect relative to uncertainty

The null hypothesis H0 is that the true log2FC coefficient for `dex` equals zero; H1 is that the coefficient differs from zero. DESeq2 estimates the effect and its standard error under the negative binomial model. The Wald statistic for this contrast is approximately `z = log2FoldChange / lfcSE`. For the default two-sided test, `pvalue = 2 * pnorm(-abs(z))`, using an asymptotic standard normal distribution. The sign of z indicates direction; its absolute value reflects evidence against H0. The same LFC with greater uncertainty yields a smaller absolute z. A p-value is not the probability that H0 is true.

```r
wald_example <- data.frame(log2FC = c(1, 1, -1), SE = c(0.2, 1, 0.2))
wald_example$z <- with(wald_example, log2FC / SE)
wald_example$pvalue <- 2 * pnorm(-abs(wald_example$z))
print(wald_example)
# Verify on real results before shrinkage.
wald_check <- data.frame(gene_id = rownames(res), LFC = res$log2FoldChange,
                         SE = res$lfcSE, stat = res$stat, pvalue = res$pvalue)
wald_check$z_calculated <- with(wald_check, LFC / SE)
wald_check$p_calculated <- 2 * pnorm(-abs(wald_check$z_calculated))
print(head(wald_check[order(wald_check$pvalue), ], 6))
```

#### 6.4.3. Benjamini–Hochberg (BH) adjustment

Thousands of genes are tested. With 10,000 true null hypotheses, a nominal threshold of 0.05 yields about 500 false rejections on average. BH controls the expected proportion of false rejections among all rejections (FDR), under suitable assumptions about test dependence. It does not imply a 95% probability that each selected gene is truly differentially expressed.

1. Sort m p-values in ascending order: p(1), ..., p(m).
2. For each rank i calculate `m * p(i) / i`.
3. Starting from the largest rank, take the running minimum to enforce monotonicity and cap values at 1. Return adjusted values to their original gene order.

Example with five tests (illustrative data):

```r
bh_example <- data.frame(p = c(0.001, 0.01, 0.025, 0.04, 0.20))
bh_example$rank <- seq_len(nrow(bh_example))
bh_example$raw_BH <- with(bh_example, nrow(bh_example) * p / rank)
bh_example$BH_manual <- pmin(1, rev(cummin(rev(bh_example$raw_BH))))
bh_example$BH_R <- p.adjust(bh_example$p, method = "BH")
bh_example$Holm <- p.adjust(bh_example$p, method = "holm")
bh_example$Bonferroni <- p.adjust(bh_example$p, method = "bonferroni")
print(bh_example)
stopifnot(isTRUE(all.equal(bh_example$BH_manual, bh_example$BH_R)))
# Without independent filtering: BH on available nominal p-values.
res_bh_all <- results(dds, contrast = c("dex", "trt", "untrt"),
                      alpha = padj_threshold, independentFiltering = FALSE)
bh_ok <- is.finite(res_bh_all$pvalue)
print(all.equal(unname(res_bh_all$padj[bh_ok]),
                unname(p.adjust(res_bh_all$pvalue, "BH")[bh_ok])))
```

In the default analysis, m refers to the test family retained by independent filtering, subject to the implementation's handling of missing p-values. Do not recalculate BH only on selected DEG: that would be a different, selected family of tests.

#### 6.4.4. Alternative tests, adjustments and missing results

| Approach | What does it test or control? |
|---|---|
| DESeq2 Wald | A particular coefficient or contrast, e.g. dex effect. |
| DESeq2 LRT | Full vs reduced models (e.g. `~ cell + dex` vs `~ cell`); useful for multi-level factors. |
| edgeR quasi-likelihood F-test | Differential expression in count models accounting for dispersion uncertainty. |
| limma-voom | Weighted linear model with mean–variance weights and moderated t/F tests. |
| BH / BY | FDR control; BY is more conservative under general dependence. |
| Holm / Bonferroni | Control of the probability of at least one false rejection (FWER). |

Changing the test is not the same as changing the multiple-testing adjustment. LRT or another method may be appropriate for a different hypothesis or assumptions, but is not an automatic substitute for missing `padj`. First establish the cause of NA: all-zero counts (no information), an influential observation (Cook's distance), non-convergence or independent filtering (p available but padj missing). In the latter case, one can disable independent filtering for a teaching comparison and adjust the entire test family, as in section 16. Do not disable safeguards or switch tests merely to obtain significance.

- How does p change if the same LFC has twice the SE?
- Why does adjustment depend on the number and distribution of all tests?

### 6.5. Log2 fold-change shrinkage

Large estimated changes from low counts or imprecise data can be unstable. `apeglm` uses a prior distribution to regularize such extreme estimates while preserving well-supported large effects. It is especially useful for visualization and gene ranking.

```r
coef_name <- "dex_trt_vs_untrt"
stopifnot(coef_name %in% resultsNames(dds))
res_shrunk <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm")
head(res_shrunk)
```

For the primary DEG selection, use the Wald results `res`. Store shrunken estimates separately to avoid mixing selection criteria and visualization. The `lfcSE` returned by `apeglm` describes posterior uncertainty rather than the classical standard error used in the Wald test.

## 7. Filtering results and identifying DEG

### 7.1. Conversion to data.frame

```r
res_tab <- as.data.frame(res)
res_tab$gene_id <- rownames(res_tab)

# Join by identifier rather than accidental row order
idx <- match(res_tab$gene_id, rownames(res_shrunk))
stopifnot(!anyNA(idx))
res_tab$log2FC_shrunk <- res_shrunk$log2FoldChange[idx]
res_tab$lfcSD_shrunk <- res_shrunk$lfcSE[idx]

head(res_tab)
```

### 7.2. Missing values and independent filtering

A missing `padj` does not mean a gene does not respond to dexamethasone. It can reflect low mean expression and independent filtering, all-zero counts, or exclusion from testing based on Cook's distance. All-zero rows should not remain after pre-filtering. In the archived run, all 16,139 pre-filtered genes had nominal p-values, but 313 had `padj = NA` (15,826 available adjusted p-values). This illustrates independent filtering, not evidence of no treatment effect.

```r
na_summary <- data.frame(
  category = c("All analyzed genes", "Missing pvalue", "Missing padj only",
               "Available padj"),
  n = c(nrow(res_tab), sum(is.na(res_tab$pvalue)),
        sum(!is.na(res_tab$pvalue) & is.na(res_tab$padj)),
        sum(!is.na(res_tab$padj)))
)
na_summary
metadata(res)$filterThreshold

# Genes eligible for the specified selection criteria
res_sig <- res_tab[!is.na(res_tab$padj) & is.finite(res_tab$log2FoldChange), ]
```

### 7.3. Thresholds and gene classification

We adopt two teaching criteria: `padj < 0.05` and `abs(log2FoldChange) > 1`. The first addresses statistical significance and the second the estimated effect size (a change greater than twofold). An effect-size cutoff is an analytical decision, not a universal definition of biological importance.

```r
res_sig$significant <- "Not selected"
res_sig$significant[res_sig$padj < padj_threshold &
                     res_sig$log2FoldChange > log2FC_threshold] <- "Up-regulated"
res_sig$significant[res_sig$padj < padj_threshold &
                     res_sig$log2FoldChange < -log2FC_threshold] <- "Down-regulated"
res_sig$significant <- factor(res_sig$significant,
                             levels = c("Down-regulated", "Not selected", "Up-regulated"))

DEG <- res_sig[res_sig$significant != "Not selected", ]
DEG <- DEG[order(DEG$padj), ]
DEG_up <- DEG[DEG$significant == "Up-regulated", ]
DEG_down <- DEG[DEG$significant == "Down-regulated", ]

cat("Liczba DEG:", nrow(DEG), "\n")
cat("Up-regulated genes:", nrow(DEG_up), "\n")
cat("Down-regulated genes:", nrow(DEG_down), "\n")
table(res_sig$significant)
head(DEG)
```

This selection combines a test against zero effect and a filter on the estimated magnitude. It is not equivalent to formally testing whether the true effect exceeds twofold, nor does it guarantee separate FDR control for every additionally filtered list.

### 7.4. Formal testing of a minimum effect size (extension)

If the research hypothesis requires evidence that the true absolute log2 change exceeds 1, a thresholded test can be performed directly in DESeq2.

```r
res_threshold <- results(dds, contrast = c("dex", "trt", "untrt"),
                         alpha = padj_threshold,
                         lfcThreshold = log2FC_threshold,
                         altHypothesis = "greaterAbs")
summary(res_threshold)
cat("DEG in the formal minimum-effect test:",
    sum(res_threshold$padj < padj_threshold, na.rm = TRUE), "\n")
```

Compare **numbers of selected genes**, not `nrow(res_sig)` with `nrow(res_threshold)`: the former counts genes with available adjusted p-values, while the latter is the total number of rows in the formal test table. Section 7.3 tests H0: LFC = 0, then filters estimates with absolute LFC > 1. Section 7.4 tests H0: absolute LFC ≤ 1 against absolute LFC > 1. The second test requires evidence that the true effect exceeds the threshold, not merely that the point estimate does.

```r
ids_posthoc <- DEG$gene_id
ids_formal_workshop <- rownames(res_threshold)[which(res_threshold$padj < padj_threshold)]
formal_workshop_summary <- data.frame(
  category = c("Post hoc DEG", "Formal effect test", "Shared", "Post hoc only", "Formal only"),
  n = c(length(ids_posthoc), length(ids_formal_workshop),
        length(intersect(ids_posthoc, ids_formal_workshop)),
        length(setdiff(ids_posthoc, ids_formal_workshop)),
        length(setdiff(ids_formal_workshop, ids_posthoc))))
print(formal_workshop_summary)
write.csv(formal_workshop_summary, file.path(out_dir, "formal_effect_comparison.csv"), row.names = FALSE)
# Venn based on original gene_id, also in 18.2.
formal_workshop_venn <- NULL
if (length(union(ids_posthoc, ids_formal_workshop))) {
  formal_workshop_venn <- tryCatch({
    p <- ggVennDiagram::ggVennDiagram(
    list(A = ids_posthoc, B = ids_formal_workshop), label = "count", label_alpha = 0) +
    scale_fill_gradient(low = "white", high = "#6699CC") +
    labs(title = "Post hoc vs formal effect test", caption = "A: Post hoc DEG   |   B: Formal test") +
    scale_x_continuous(expand = expansion(mult = .20)) +
    scale_y_continuous(expand = expansion(mult = .15)) +
    theme(plot.margin = margin(15, 30, 15, 30), plot.caption = element_text(hjust = 0.5))
    ggplot2::ggplotGrob(p)
    p
  }, error = function(e) {
    message("Venn: ", conditionMessage(e), "; showing exact counts instead.")
    ggplot(formal_workshop_summary[3:5, ], aes(category, n)) +
      geom_col(fill = "#6699CC") + labs(x = NULL, y = "Genes", title = "Exact intersection counts") + theme_publication()
  })
  print(formal_workshop_venn)
}
```

- How many genes are shared and how many occur only in one approach?
- Should the formal test identify fewer DEG? Check the data rather than assuming nesting; independent filtering and adjustment may differ.

For subsequent steps retain `DEG`, `DEG_up` and `DEG_down` from 7.3, to preserve comparability with Pasilla.

## 8. Gene annotation

Ensembl IDs uniquely connect the result table to the expression matrix. HGNC symbols and gene names improve the readability of figures and tables. We use the local `org.Hs.eg.db` package for mapping.

```r
# Remove optional ID version suffix for mapping only
# Original gene_id is unchanged
res_tab$ensembl_id <- sub("\\.[0-9]+$", "", res_tab$gene_id)
annotation_db <- org.Hs.eg.db::org.Hs.eg.db
valid_keys <- intersect(unique(res_tab$ensembl_id),
                        AnnotationDbi::keys(annotation_db, keytype = "ENSEMBL"))

# Use NA for ambiguous mappings rather than an arbitrary symbol
map_gene <- function(column) {
  mapped <- setNames(rep(NA_character_, length(valid_keys)), valid_keys)
  if (length(valid_keys) > 0) {
    mapped <- AnnotationDbi::mapIds(annotation_db, keys = valid_keys,
                                    keytype = "ENSEMBL", column = column,
                                    multiVals = "asNA")
  }
  unname(mapped[res_tab$ensembl_id])
}
res_tab$symbol <- map_gene("SYMBOL")
res_tab$gene_name <- map_gene("GENENAME")
res_tab$label <- ifelse(is.na(res_tab$symbol) | res_tab$symbol == "",
                        res_tab$gene_id, res_tab$symbol)

# Add classification while retaining all analyzed genes
res_tab$significant <- as.character(res_sig$significant[match(res_tab$gene_id, res_sig$gene_id)])
res_tab$significant[is.na(res_tab$significant)] <- "Not classified"

# Refresh tables without changing selection
res_sig <- res_tab[res_tab$significant != "Not classified", ]
DEG <- res_sig[res_sig$significant != "Not selected", ]
DEG <- DEG[order(DEG$padj), ]
DEG_up <- DEG[DEG$significant == "Up-regulated", ]
DEG_down <- DEG[DEG$significant == "Down-regulated", ]

head(DEG[, c("gene_id", "symbol", "gene_name", "log2FoldChange", "padj")])
cat("Geny bez jednoznacznego symbolu:", sum(is.na(res_tab$symbol)), "\n")
```

A missing symbol is not a reason to exclude a gene from results. Some genes lack a symbol, may have been retired or may have ambiguous mappings. Use Ensembl IDs directly in g:Profiler without requiring prior symbol assignment.

## 9. Visualization of results

### 9.1. Dispersion plot

Dispersion describes how much counts vary between samples beyond random counting variation, after accounting for the experimental model. Genes with similar mean expression can have quite different variability. In the DESeq2 negative binomial model, variance is `mu + dispersion * mu^2`, with `mu` the expected count. Greater dispersion makes it harder to distinguish treatment effects from natural variability.

How to read `plotDispEsts()`:

- X-axis: mean normalized counts of a gene (logarithmic scale).
- Y-axis: dispersion (logarithmic scale), not log2FC or p-value.
- Black points: initial gene-wise dispersion estimates.
- Red line: mean-dependent dispersion trend estimated using many genes.
- Blue points: final dispersion estimates used in the model, generally stabilized toward the trend.

With only four pairs, individual dispersion estimates may be uncertain. DESeq2 borrows information across genes for stability. Unusually high-dispersion genes may remain unshrunk. Not all points should fall exactly on the red line. This is a diagnostic of model fitting, not a method for selecting DEG or automatically rejecting genes.

```r
plotDispEsts(dds, main = "Dispersion estimates - airway")
```

### 9.2. MA plot

The X-axis shows mean normalized expression and the Y-axis log2FoldChange. Standard `plotMA()` highlights genes according to `padj` and does not distinguish our additional effect-size criterion. Triangles at plot boundaries indicate values beyond the Y-axis limits.

#### 9.2.1. Standard MA plot — before and after shrinkage

The left panel displays unshrunken model coefficients used in the Wald test. The test divides the effect by its SE, whereas the MA plot displays **LFC**, not z. The right panel shows `apeglm` estimates: when information is weak (e.g. low counts or large SE), the prior favors estimates closer to zero; well-supported effects usually change less. This is neither mechanical clipping nor recalculation of p-values. Both panels use the same Wald-test significance (`res` passed to `lfcShrink`) but different effect estimates. Compare the spread, especially on the left of the X-axis. The `lfcSE` from apeglm is posterior SD, not Wald-test SE.

- Which genes move after shrinkage, and why?
- Does a smaller absolute LFC change the nominal Wald-test significance?

```r
# Compare effects before and after shrinkage on identical axes
old_par <- par(mfrow = c(1, 2))
plotMA(res, alpha = padj_threshold, ylim = c(-5, 5), main = "Wald estimates")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
plotMA(res_shrunk, alpha = padj_threshold, ylim = c(-5, 5), main = "apeglm shrinkage")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
par(old_par)
```

#### 9.2.2. Custom MA plot — four gene categories

Prepare a common classification for MA and Volcano plots. Both publication-oriented figures use unshrunken `log2FoldChange` and `padj` from the same Wald test as the list in section 7. Genes without `padj` cannot be classified by these criteria: they remain in the full table but are not displayed in the four-category plots.

| Category | Criterion | Color |
|---|---|---|
| Neither criterion | Neither condition satisfied | Gray |
| LFC only | `abs(log2FoldChange) > 1`, `padj >= 0.05` | Orange |
| Adjusted p only | `abs(log2FoldChange) <= 1`, `padj < 0.05` | Blue |
| Both criteria (DEG) | `abs(log2FoldChange) > 1`, `padj < 0.05` | Red |

If thresholds are changed in 6.4, repeat DEG selection and downstream steps. Red on MA and Volcano denotes both criteria, regardless of direction; read direction from log2FC.

```r
# Classify genes once for both plots
plot_levels <- c("Neither criterion", "LFC only", "Adjusted p only",
                 "Both criteria (DEG)")
plot_colors <- setNames(c("grey75", "#E69F00", "#0072B2", "#D73027"),
                       plot_levels)

lfc_ok <- abs(res_sig$log2FoldChange) > log2FC_threshold
padj_ok <- res_sig$padj < padj_threshold
res_sig$plot_class <- factor(ifelse(lfc_ok & padj_ok, plot_levels[4],
                                    ifelse(lfc_ok, plot_levels[2],
                                           ifelse(padj_ok, plot_levels[3], plot_levels[1]))),
                             levels = plot_levels)
res_tab$plot_class <- as.character(res_sig$plot_class[match(res_tab$gene_id, res_sig$gene_id)])
res_tab$plot_class[is.na(res_tab$plot_class)] <- "Not classified"
DEG <- res_sig[res_sig$plot_class == plot_levels[4], ]
DEG <- DEG[order(DEG$padj), ]
DEG_up <- DEG[DEG$significant == "Up-regulated", ]
DEG_down <- DEG[DEG$significant == "Down-regulated", ]
table(res_sig$plot_class)

# Three genes to label: change symbols or Ensembl IDs
selected_genes <- c("CRISPLD2", "FKBP5", "DUSP1")
label_ids <- character()
for (g in selected_genes) {
  hits <- which(res_sig$gene_id == g | res_sig$ensembl_id == g |
                  (!is.na(res_sig$symbol) & res_sig$symbol == g))
  if (length(hits) == 1) {
    label_ids <- c(label_ids, res_sig$gene_id[hits])
  } else {
    message("No unambiguous gene found in the plot table: ", g,
            ". Specify the full Ensembl ID if needed.")
  }
}
label_ids <- unique(label_ids)
res_sig[res_sig$gene_id %in% label_ids,
        c("gene_id", "label", "log2FoldChange", "padj", "plot_class")]
```

The three symbols are suggestions and can be changed. Missing genes are not automatically replaced, so labels reflect the user's choice. If a symbol maps ambiguously, specify an Ensembl ID. Labeled genes need not be DEG.

```r
ma_data <- res_sig[is.finite(res_sig$baseMean) & res_sig$baseMean > 0, ]
ma_data <- ma_data[order(ma_data$plot_class), ]
ma_labels <- ma_data[ma_data$gene_id %in% label_ids, ]

ma_plot <- ggplot(ma_data, aes(baseMean, log2FoldChange, color = plot_class)) +
  geom_point(alpha = 0.55, size = 1.2) +
  scale_x_log10() +
  scale_color_manual(values = plot_colors, drop = FALSE) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = c(-log2FC_threshold, log2FC_threshold),
             linetype = "dashed", color = "grey40") +
  geom_text_repel(data = ma_labels, aes(label = label), color = "black",
                  size = 3, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  labs(title = "MA plot: dexamethasone vs control",
       x = "Mean normalized counts (log10 scale)", y = "Log2 fold change",
       color = NULL) + theme_publication() +
  guides(color = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 3)))
print(ma_plot)
```

### 9.3. VST after model fitting

```r
vsd <- vst(dds, blind = FALSE)
head(assay(vsd))
# Two PCAs using the same genes isolate the transformation effect.
qc_mat <- assay(vsd_qc)
fixed_ids <- names(sort(apply(qc_mat, 1, var), decreasing = TRUE))[seq_len(min(500, nrow(qc_mat)))]
pca_blind_plot_data <- function(obj, title) {
  z <- prcomp(t(assay(obj)[fixed_ids, , drop = FALSE]))
  pv <- 100 * z$sdev^2 / sum(z$sdev^2)
  data.frame(PC1 = z$x[, 1], PC2 = z$x[, 2], sample = rownames(z$x),
             cell = obj$cell, dex = obj$dex,
             panel = paste0(title, " (PC1 ", round(pv[1], 1), "%, PC2 ", round(pv[2], 1), "%)"))
}
blind_comparison <- rbind(pca_blind_plot_data(vsd_qc, "blind = TRUE"),
                          pca_blind_plot_data(vsd, "blind = FALSE"))
blind_pca_plot <- ggplot(blind_comparison, aes(PC1, PC2)) +
  geom_line(aes(group = cell), color = "grey70") +
  geom_point(aes(color = dex, shape = cell), size = 3) +
  geom_text_repel(aes(label = sample), size = 2.7, seed = 42, show.legend = FALSE) +
  scale_color_manual(values = treatment_colors) + facet_wrap(~ panel, scales = "free") +
  labs(title = "VST: impact of design-aware dispersion trend", color = "Treatment", shape = "Cell line") +
  theme_publication()
print(blind_pca_plot)
```

Here the dispersion trend accounts for the experimental design. The transformation still does not subtract `cell` or `dex` effects. VST values are for visualization, clustering and PCA, not the primary differential expression tests in DESeq2.

### 9.4. Volcano plot

The Volcano plot displays effect size on X and `-log10(padj)` on Y. High points have small adjusted p-values; points far from zero have large estimated effects. Use the same four colors and three selected genes as in the MA plot. Dashed lines indicate selection thresholds.

#### 9.4.1. Full-range plot

```r
volcano_data <- res_sig[order(res_sig$plot_class), ]
# Protect against -log10(0) due to numerical rounding
volcano_data$minus_log10_padj <- -log10(pmax(volcano_data$padj, .Machine$double.xmin))
label_data <- volcano_data[volcano_data$gene_id %in% label_ids, ]

volcano_plot <- ggplot(volcano_data, aes(log2FoldChange, minus_log10_padj,
                                         color = plot_class)) +
  geom_point(alpha = 0.55, size = 1.25) +
  scale_color_manual(values = plot_colors, drop = FALSE) +
  geom_vline(xintercept = c(-log2FC_threshold, log2FC_threshold),
             linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(padj_threshold),
             linetype = "dashed", color = "grey40") +
  geom_text_repel(data = label_data, aes(label = label), color = "black",
                  size = 3, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  labs(title = "Differential expression: dexamethasone vs control",
       x = "Log2 fold change", y = "-Log10 adjusted p-value", color = NULL) +
  theme_publication() +
  guides(color = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 3)))
print(volcano_plot)
```

#### 9.4.2. Restricted plot: log2FC from −5 to 5 and −log10(padj) up to 50

This publication-oriented version helps when extreme values obscure most points. No gene is discarded for exceeding the limits. Upward triangles at the upper boundary represent `-log10(padj) > 50`. Points exceeding only the X-axis range are diamonds at the corresponding side, so they are not falsely assigned very small adjusted p-values. If both limits are exceeded, use a triangle at the upper corner. Original table coordinates remain unchanged.

```r
x_limit <- 5
y_limit <- 50
volcano_capped <- volcano_data
volcano_capped$outside_x <- abs(volcano_capped$log2FoldChange) > x_limit
volcano_capped$outside_y <- volcano_capped$minus_log10_padj > y_limit
volcano_capped$x_plot <- pmax(-x_limit, pmin(x_limit, volcano_capped$log2FoldChange))
volcano_capped$y_plot <- pmin(y_limit, volcano_capped$minus_log10_padj)
volcano_capped$point_type <- factor(
  ifelse(volcano_capped$outside_y, "Above Y limit",
         ifelse(volcano_capped$outside_x, "Beyond X limit", "Within limits")),
  levels = c("Within limits", "Beyond X limit", "Above Y limit"))
print(table(volcano_capped$point_type))

capped_labels <- volcano_capped[volcano_capped$gene_id %in% label_ids, ]
volcano_capped_plot <- ggplot(volcano_capped, aes(x_plot, y_plot, color = plot_class)) +
  geom_point(aes(shape = point_type), alpha = 0.65, size = 1.65) +
  scale_color_manual(values = plot_colors, drop = FALSE) +
  scale_shape_manual(values = c("Within limits" = 16, "Beyond X limit" = 18,
                                "Above Y limit" = 17), drop = FALSE) +
  geom_vline(xintercept = c(-log2FC_threshold, log2FC_threshold),
             linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(padj_threshold),
             linetype = "dashed", color = "grey40") +
  geom_text_repel(data = capped_labels, aes(label = label), color = "black",
                  size = 3, seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  scale_x_continuous(breaks = seq(-5, 5, 1)) +
  scale_y_continuous(breaks = seq(0, 50, 10)) +
  coord_cartesian(xlim = c(-x_limit, x_limit), ylim = c(0, y_limit)) +
  labs(title = "Differential expression: restricted display",
       x = "Log2 fold change", y = "-Log10 adjusted p-value",
       color = NULL, shape = NULL,
       caption = "Boundary symbols indicate values outside the displayed range.") +
  theme_publication() +
  guides(color = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 3)))
print(volcano_capped_plot)
```

### 9.5. Gene heatmap

#### 9.5.1. Heatmap in the style of the official rnaseqGene workflow

First reproduce the official workflow's approach: the 20 most variable genes in VST data regardless of DEG classification. Subtract the gene mean and cluster both genes and samples. Values are centered but not divided by their standard deviation.

```r
vst_mat <- assay(vsd)
row_var <- apply(vst_mat, 1, var)
top_var_ids <- head(order(row_var, decreasing = TRUE), 20)
mat_var <- vst_mat[top_var_ids, , drop = FALSE]
mat_var <- sweep(mat_var, 1, rowMeans(mat_var), FUN = "-")
annotation <- as.data.frame(colData(vsd)[, c("cell", "dex")])
heatmap_original <- pheatmap(mat_var, annotation_col = annotation,
                             main = "Top variable genes (centered VST)",
                             silent = TRUE)
grid::grid.newpage()
grid::grid.draw(heatmap_original$gtable)
```

#### 9.5.2. Publication heatmap — selected DEG, green–black–red

Select up to 50 DEG with the smallest `padj` (absolute log2FC > 1 and padj < 0.05). Standardize each gene to a z-score. Green means relatively low expression, black the mean and red relatively high expression for that gene. The scale is symmetric about zero; colors are not direct indicators of negative or positive LFC. Order samples first by condition (all untreated, then all treated), with the same cell-line order within each group. Disable column clustering to preserve this order; genes are still clustered.

```r
heatmap_n_genes <- 50
# NULL = automatic DEG choice; optionally specify full DEG gene_id values
heatmap_gene_ids <- NULL
gene_heatmap <- NULL
heatmap_matrix <- NULL
if (is.null(heatmap_gene_ids)) {
  top_ids <- head(DEG$gene_id, heatmap_n_genes)
} else {
  top_ids <- intersect(unique(heatmap_gene_ids), DEG$gene_id)
  if (length(top_ids) < length(unique(heatmap_gene_ids))) {
    message("IDs absent from the DEG list were skipped.")
  }
}
if (length(top_ids) >= 2) {
  mat <- vst_mat[top_ids, , drop = FALSE]
  # Remove zero-variance rows before standardization
  mat <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]
  if (nrow(mat) >= 2) {
    mat_z <- t(scale(t(mat)))
    rn <- res_tab$label[match(rownames(mat_z), res_tab$gene_id)]
    # Retain original IDs in the exported matrix
    ord <- order(vsd$dex, vsd$cell)
    heatmap_matrix <- mat_z[, ord, drop = FALSE]
    plot_mat <- heatmap_matrix
    rownames(plot_mat) <- make.unique(rn)
    z_lim <- max(abs(plot_mat))
    ann_colors <- list(dex = treatment_colors)
    gene_heatmap <- pheatmap(plot_mat,
                             annotation_col = annotation,
                             annotation_colors = ann_colors,
                             labels_col = paste(vsd$cell[ord], vsd$dex[ord], sep = " / "),
                             cluster_cols = FALSE,
                             gaps_col = sum(vsd$dex == "untrt"),
                             col = colorRampPalette(c("#00B050", "#000000", "#E31A1C"))(101),
                             breaks = seq(-z_lim, z_lim, length.out = 102),
                             main = "Top DEG - row z-scores",
                             fontsize_row = 7, angle_col = 45, silent = TRUE)
    grid::grid.newpage()
    grid::grid.draw(gene_heatmap$gtable)
  } else {
    message("Too few genes with nonzero variance for a heatmap.")
  }
} else {
  message("Too few DEG for a heatmap.")
}
```

Clustering genes selected through DE results is not independent evidence of group separation. It illustrates patterns already identified by the statistical model. The top-variable heatmap has a different purpose: it explores variation without selection based on DE tests.

### 9.6. Counts plot for a single gene

Select the most statistically significant DEG. Three visualizations display the same samples: the standard DESeq2 plot, a paired plot and a bar plot with individual observations. Replace `top_gene` with a specific Ensembl ID from `dds` if desired.

```r
counts_plot <- NULL
counts_barplot <- NULL
gene_summary <- NULL
if (nrow(DEG) > 0) {
  top_gene <- DEG$gene_id[1]
  top_label <- DEG$label[1]

  # 1. Standard plot as in the official tutorial
  plotCounts(dds, gene = top_gene, intgroup = "dex")

  # 2. Plot biological pairs (pseudocount 0.5 for log scale)
  gene_counts <- plotCounts(dds, gene = top_gene,
                            intgroup = c("dex", "cell"), returnData = TRUE,
                            normalized = TRUE, pc = 0.5)
  counts_plot <- ggplot(gene_counts, aes(dex, count, color = cell, group = cell)) +
    geom_line(linewidth = 0.7) + geom_point(size = 3) +
    scale_y_log10() +
    labs(title = paste("Normalized counts:", top_label), subtitle = top_gene,
         x = "Treatment", y = "Normalized counts + 0.5 (log10 scale)",
         color = "Cell line") + theme_publication()
  print(counts_plot)

  # 3. Bar plot: mean +/- SD and all four measurements per group
  # Use counts without pseudocount on the linear Y-axis.
  gene_bar_data <- data.frame(sample = colnames(dds), cell = dds$cell,
                              dex = dds$dex,
                              count = as.numeric(counts(dds, normalized = TRUE)[top_gene, ]))
  gene_summary <- gene_bar_data %>%
    group_by(dex) %>%
    summarise(n = n(), mean_count = mean(count), sd_count = sd(count), .groups = "drop")
  print(gene_summary)
  counts_barplot <- ggplot(gene_summary, aes(dex, mean_count)) +
    geom_col(aes(fill = dex), width = 0.6, alpha = 0.7, color = "black") +
    geom_errorbar(aes(ymin = pmax(0, mean_count - sd_count),
                      ymax = mean_count + sd_count), width = 0.15) +
    geom_point(data = gene_bar_data, aes(x = dex, y = count, shape = cell),
               inherit.aes = FALSE, size = 3,
               position = position_jitter(width = 0.10, height = 0, seed = 42)) +
    scale_fill_manual(values = treatment_colors, guide = "none") +
    labs(title = paste("Normalized counts:", top_label), subtitle = top_gene,
         x = "Treatment", y = "Normalized counts (mean +/- SD)", shape = "Cell line",
         caption = "Points: biological samples; bars: mean; whiskers: SD.") +
    theme_publication()
  print(counts_barplot)
} else {
  message("No DEG — single-gene plot skipped.")
}
```

**Relevance to publication:** RT-qPCR is frequently used to confirm RNA-seq findings for selected genes using another technique, but is not a universal journal requirement. Measuring the same samples by another technique supports method concordance; new independent samples provide biological validation. The bar plot resembles a qPCR figure but displays only normalized RNA-seq counts, not Ct, ΔΔCt or qPCR measurements. SD describes variation within a group, not the uncertainty of the paired-model effect estimate. Lower error-bar limits are clipped at zero because counts are non-negative. Inference about treatment still comes from DESeq2, not a separate test on bar heights.

### 9.7. Plotting a biologically selected gene (extension)

The source study investigated `CRISPLD2`, among other genes. Check whether it is present and inspect its estimated effect. We do not force its inclusion in the DEG list.

```r
res_tab[which(res_tab$symbol == "CRISPLD2"),
        c("gene_id", "symbol", "baseMean", "log2FoldChange", "log2FC_shrunk", "padj")]
```

## 10. Functional analysis with gprofiler2

### 10.1. Introduction — Over-Representation Analysis (ORA)

A DEG list does not directly tell us which functions are associated with the response. ORA asks whether genes assigned to a term occur in the list more often than expected from the specified background. g:Profiler uses a hypergeometric test and multiple-testing adjustment.

| Source | Scope |
|---|---|
| GO:BP | Gene Ontology — Biological Process |
| GO:MF | Gene Ontology — Molecular Function |
| GO:CC | Gene Ontology — Cellular Component |
| KEGG | Molecular and metabolic pathways |
| REAC | Reactome pathways |

### 10.2. Preparing gene lists and the statistical background

Prepare three lists: all DEG, up-regulated genes and down-regulated genes. Analyzing directions separately avoids mixing opposite signals but does not establish activation or inhibition of entire pathways.

The background should represent genes that could have been selected as DEG. Here these are pre-filtered genes with available `padj` and finite effect in the primary comparison. g:Profiler further restricts the effective background according to mapping and annotation for each source.

```r
background_genes <- unique(res_sig$ensembl_id)
queries <- list(
  All_DEG = unique(DEG$ensembl_id),
  Up_regulated = unique(DEG_up$ensembl_id),
  Down_regulated = unique(DEG_down$ensembl_id)
)
queries <- queries[lengths(queries) > 0]

cat("Genes in the specified background:", length(background_genes), "\n")
lengths(queries)
stopifnot(all(unlist(queries, use.names = FALSE) %in% background_genes))
```

Do not limit the input to genes with HGNC symbols: g:Profiler may recognize their Ensembl IDs. Custom background is a deliberate experiment-specific choice. Alternative DEG selection rules may require a different universe. ORA does not automatically remove bias due to gene length or expression level.

### 10.3. Running functional analysis

```r
functional_sources <- c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC")
gost_res <- NULL

# Query the online g:Profiler service
if (length(queries) > 0) {
  gost_res <- tryCatch(
    gprofiler2::gost(query = queries,
                     organism = "hsapiens",
                     ordered_query = FALSE,
                     multi_query = FALSE,
                     significant = TRUE,
                     user_threshold = 0.05,
                     correction_method = "g_SCS",
                     domain_scope = "custom_annotated",
                     custom_bg = background_genes,
                     sources = functional_sources,
                     evcodes = TRUE),
    error = function(e) {
      message("g:Profiler connection or analysis error: ", conditionMessage(e))
      NULL
    }
  )
} else {
  message("No DEG for functional analysis.")
}

if (!is.null(gost_res)) {
  head(gost_res$result)
  str(gost_res$meta, max.level = 2)
} else {
  message("No enrichment table returned. Check service messages and list sizes.")
}
```

`g_SCS` is a g:Profiler-specific adjustment and should not be confused with DESeq2's BH method. Treat each list as a separate query. The three lists are dependent, so we do not claim joint error control over all analyses. `custom_annotated` restricts the universe to genes in the custom background that have relevant annotations.

### 10.4. Interpreting the result table

| Column | Meaning |
|---|---|
| `query` | Name of the gene list submitted. |
| `source` | Annotation database. |
| `term_id`, `term_name` | Term identifier and name. |
| `p_value` | p-value adjusted for multiple testing by g:Profiler. |
| `term_size` | Number of genes assigned to the term in the effective universe. |
| `query_size` | Effective query size. |
| `intersection_size` | Number of genes shared by the query and the term. |
| `effective_domain_size` | Effective background size for the source. |
| `precision`, `recall` | Fraction of shared genes in the query and the term, respectively. |

```r
functional_table <- NULL
if (!is.null(gost_res) && nrow(gost_res$result) > 0) {
  functional_table <- gost_res$result
  functional_table$fold_enrichment <- with(functional_table,
    (intersection_size / query_size) / (term_size / effective_domain_size))
  functional_table <- functional_table[order(functional_table$query,
                                               functional_table$p_value), ]
  show_cols <- c("query", "source", "term_id", "term_name", "p_value",
                 "intersection_size", "query_size", "fold_enrichment")
  print(head(functional_table[, show_cols], 20))
}
```

Fold enrichment expresses how many times the observed proportion of term genes in the query exceeds its expected proportion in the background. Interpret it with the intersection size and adjusted p-value. GO terms are often hierarchically related and redundant. Several significant terms do not necessarily represent several independent biological processes.

### 10.5. Standard g:Profiler plot

```r
gost_static_plot <- NULL
if (!is.null(gost_res) && nrow(gost_res$result) > 0) {
  gost_plot <- gprofiler2::gostplot(gost_res, capped = TRUE, interactive = TRUE)
  print(gost_plot)
  # Static version for publication and export
  gost_static_plot <- gprofiler2::gostplot(gost_res, capped = TRUE, interactive = FALSE)
  print(gost_static_plot)
}
```

The Manhattan-style plot groups terms by annotation source. Interactive mode allows inspection of individual terms. `capped = TRUE` limits the displayed significance range.

### 10.6. Dot plot — custom visualization

Select up to 12 GO:BP terms for each direction, ordered by adjusted p-value. Point size represents intersection size, color statistical significance and X-axis fold enrichment. Y-axis ordering is calculated separately for each query to handle identical term names.

```r
functional_plot <- NULL
if (!is.null(functional_table)) {
  dot_data <- functional_table %>%
    filter(query %in% c("Up_regulated", "Down_regulated"), source == "GO:BP") %>%
    group_by(query) %>%
    slice_min(order_by = p_value, n = 12, with_ties = FALSE) %>%
    ungroup()

  if (nrow(dot_data) > 0) {
    dot_data$score <- -log10(pmax(dot_data$p_value, .Machine$double.xmin))
    dot_data$term_label <- paste0(dot_data$term_name, " (", dot_data$term_id, ")")
    dot_data$term_key <- paste(dot_data$term_label, dot_data$query, sep = "___")
    dot_data <- dot_data[order(dot_data$score), ]
    dot_data$term_key <- factor(dot_data$term_key, levels = unique(dot_data$term_key))

    functional_plot <- ggplot(dot_data, aes(fold_enrichment, term_key)) +
      geom_point(aes(size = intersection_size, color = score)) +
      scale_y_discrete(labels = function(x) {
        terms <- sub("___.*$", "", x)
        vapply(terms, function(z) paste(strwrap(z, width = 46), collapse = "\n"), character(1))
      }) +
      scale_color_gradient(low = "#4575B4", high = "#D73027") +
      facet_wrap(~ query, scales = "free_y", ncol = 1) +
      labs(title = "GO biological process enrichment",
           x = "Fold enrichment", y = NULL,
           size = "Genes", color = "-Log10 adjusted p") +
      theme_bw() + theme(legend.position = "right")
    print(functional_plot)
  } else {
    message("No significant GO:BP terms for separate directions.")
  }
}
```

If one list yields no significant results, do not relax the p-value threshold merely to make an attractive figure. Results can depend on list size, biology, annotation coverage and background choice.

### 10.7. g:Profiler in the web browser

The same analysis can be run at [g:GOSt](https://biit.cs.ut.ee/gprofiler/gost). Paste Ensembl IDs, choose *Homo sapiens*, provide `background_genes` as the custom background, and use the same sources and correction method. Export and compare results with R, ensuring database versions and parameters match.

```r
# Lists for use in the browser
writeLines(background_genes, file.path(out_dir, "background_ensembl.txt"))
for (nm in names(queries)) {
  writeLines(queries[[nm]], file.path(out_dir, paste0(nm, "_ensembl.txt")))
}
```

### 10.8. Ordered gene-list analysis (extension)

ORA depends on DEG selection thresholds. g:Profiler also offers ordered queries, which examine successive prefixes of a ranking to find enrichment toward its beginning. This is not classical GSEA based on a running-sum statistic and permutations.

Here select genes with available Wald statistic and `padj` and create two rankings in opposite directions. Do not remove genes based on DEG thresholds: the two rankings differ in order, not membership.

```r
# Extension: run to compare approaches
rank_tab <- res_sig[is.finite(res_sig$stat), ]
rank_up <- unique(rank_tab$ensembl_id[order(rank_tab$stat, decreasing = TRUE)])
rank_down <- unique(rank_tab$ensembl_id[order(rank_tab$stat, decreasing = FALSE)])

ranked_res <- NULL
if (length(rank_up) > 0) {
  ranked_res <- tryCatch(
    gprofiler2::gost(query = list(Positive_rank = rank_up, Negative_rank = rank_down),
                     organism = "hsapiens", ordered_query = TRUE,
                     multi_query = FALSE, significant = TRUE,
                     user_threshold = 0.05, correction_method = "g_SCS",
                     domain_scope = "custom_annotated",
                     custom_bg = unique(rank_tab$ensembl_id), sources = functional_sources),
    error = function(e) { message(conditionMessage(e)); NULL }
  )
}
if (!is.null(ranked_res)) {
  print(head(ranked_res$result))
  saveRDS(ranked_res, file.path(out_dir, "gprofiler_ranked.rds"))
}
```

Compare whether the leading functions appear in both threshold-based and ordered approaches. Agreement is complementary evidence, not independent validation. Long rankings can take more time to query online. In the archived run, ordered-query adjusted p-values were all 1; this is a result to investigate, not an instruction to tune until significant.

## 11. Additional analyses and discussion

### 11.1. Comparison of paired and simple designs

Compare two models. In the paired model (`~ cell + dex`), each cell line has a separate baseline and the treatment effect is common across pairs; control and treated samples from the same donor are accounted for. The simple model (`~ dex`) ignores donor identity, leaving between-line variation in unexplained variability. Fit the simple model as a sensitivity experiment, not as a candidate to select merely because it yields more DEG. The paired model is justified by the experimental design.

```r
# Extension: fit an additional model
dds_simple <- dds_input
design(dds_simple) <- ~ dex
dds_simple <- DESeq(dds_simple)
res_simple <- results(dds_simple, contrast = c("dex", "trt", "untrt"),
                      alpha = padj_threshold)

select_ids <- function(x) {
  rownames(x)[which(!is.na(x$padj) & is.finite(x$log2FoldChange) &
                     x$padj < padj_threshold & abs(x$log2FoldChange) > log2FC_threshold)]
}
ids_simple <- select_ids(res_simple)
ids_paired <- DEG$gene_id

model_comparison <- data.frame(
  category = c("Paired model", "Simple model", "Shared", "Paired only", "Simple only"),
  n = c(length(ids_paired), length(ids_simple),
        length(intersect(ids_paired, ids_simple)),
        length(setdiff(ids_paired, ids_simple)),
        length(setdiff(ids_simple, ids_paired)))
)
model_comparison

compare_tab <- data.frame(
  gene_id = rownames(res),
  lfc_paired = res$log2FoldChange,
  lfc_simple = res_simple$log2FoldChange[match(rownames(res), rownames(res_simple))],
  se_paired = res$lfcSE,
  se_simple = res_simple$lfcSE[match(rownames(res), rownames(res_simple))]
)
# Colors indicate DEG classification in both models.
in_paired <- compare_tab$gene_id %in% ids_paired
in_simple <- compare_tab$gene_id %in% ids_simple
compare_tab$class <- factor(ifelse(in_paired & in_simple, "Both",
  ifelse(in_paired, "Paired only", ifelse(in_simple, "Simple only", "Neither"))),
  levels = c("Neither", "Both", "Paired only", "Simple only"))
compare_tab <- compare_tab[order(compare_tab$class), ]
model_colors <- c(Neither = "grey75", Both = "#009E73", "Paired only" = "#0072B2", "Simple only" = "#D55E00")
compare_plot <- ggplot(compare_tab, aes(lfc_paired, lfc_simple, color = class)) +
  geom_point(alpha = 0.6, size = 1.2, na.rm = TRUE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_vline(xintercept = c(-log2FC_threshold, log2FC_threshold), linetype = 3) +
  geom_hline(yintercept = c(-log2FC_threshold, log2FC_threshold), linetype = 3) +
  scale_color_manual(values = model_colors, drop = FALSE) +
  labs(x = "Log2FC: paired model (cell + dex)", y = "Log2FC: simple model (dex)",
       color = "DEG selection", title = "Effect of experimental design") + coord_equal() + theme_publication()
print(compare_plot)
compare_se_plot <- ggplot(compare_tab, aes(se_paired, se_simple, color = class)) +
  geom_point(alpha = 0.55, size = 1, na.rm = TRUE) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  scale_color_manual(values = model_colors, drop = FALSE) +
  coord_equal() + labs(title = "Precision of effect estimates", x = "SE: paired model",
                        y = "SE: simple model", color = "DEG selection") + theme_publication()
print(compare_se_plot)
compare_counts <- model_comparison[model_comparison$category %in% c("Shared", "Paired only", "Simple only"), ]
compare_counts_plot <- ggplot(compare_counts, aes(category, n, fill = category)) +
  geom_col(width = 0.7) + geom_text(aes(label = n), vjust = -0.4) +
  scale_fill_manual(values = c(Shared = "#009E73", "Paired only" = "#0072B2", "Simple only" = "#D55E00")) +
  scale_y_continuous(expand = expansion(mult = c(0, .12))) +
  labs(title = "DEG overlap by model", x = NULL, y = "Genes") + theme_publication() + theme(legend.position = "none")
print(compare_counts_plot)
write.csv(compare_tab, file.path(out_dir, "model_comparison_by_gene.csv"), row.names = FALSE)
write.csv(model_comparison, file.path(out_dir, "model_comparison.csv"), row.names = FALSE)
```

Compare standard errors as well as DEG counts. In a balanced experiment effect estimates can be similar, while accounting for the donor may improve precision; it does not guarantee more DEG in every dataset.

On the LFC plot each point represents a gene, X is paired and Y simple. The diagonal y=x means equal effect estimates and lines at ±1 mark LFC thresholds. Colors represent combined LFC and padj classification. Even points on the diagonal can be classified differently because SE and padj differ. On the SE plot, points above the diagonal have greater uncertainty in the simple model. The third plot counts disjoint set regions. The archived run (DESeq2 1.52.0, airway 1.32.0) produced 951 paired DEG, 785 simple DEG, 764 shared, 187 paired only and 21 simple only. These are observed results, not required values in other versions.

- Do changes mainly affect LFC estimates or precision?
- Why choose the model based on the experimental design rather than DEG counts?

### 11.2. Impact of selection thresholds

```r
# Compare cutoffs using the same result table (alpha = 0.05)
threshold_grid <- expand.grid(padj = c(0.01, 0.05), abs_log2FC = c(0, 0.5, 1, 1.5, 2))
threshold_grid$n_DEG <- mapply(function(p, lfc) {
  sum(res_sig$padj < p & abs(res_sig$log2FoldChange) > lfc)
}, threshold_grid$padj, threshold_grid$abs_log2FC)
threshold_grid

threshold_plot <- ggplot(threshold_grid, aes(abs_log2FC, n_DEG,
                                               color = factor(padj))) +
  geom_line() + geom_point(size = 3) +
  labs(x = "Absolute log2FC threshold", y = "Number of selected genes",
       color = "Adjusted p threshold") + theme_bw()
print(threshold_plot)
```

This sensitivity analysis uses a fixed result table; it does not re-optimize independent filtering for each `alpha`. If a different FDR threshold is the primary study target, explicitly change `alpha` in `results()` and reconsider the ORA universe.

### 11.3. Discussion questions

- Why not normalize counts to TPM before DESeq2?
- What does `dex_trt_vs_untrt` mean, and why include `cell`?
- Does sample separation in PCA prove significant differential expression?
- Why might a gene have a small `pvalue` but missing `padj`?
- How do `padj` + LFC selection and the formal `lfcThreshold` test differ?
- How does the MA plot change after `apeglm`?
- Why does ORA need a suitable background? Are all genes in the genome appropriate?
- Does pathway enrichment mean activation? What additional evidence would establish this?
- Can a change in gene-level RNA abundance establish protein abundance or splicing changes?

## 12. Export and reproducibility

### 12.1. Exporting tables

```r
# Summary tables for publication (English headings)
sample_metadata <- data.frame(sample = rownames(coldata), coldata, check.names = FALSE)
write.csv(sample_metadata, file.path(out_dir, "sample_metadata.csv"), row.names = FALSE)
deg_summary <- data.frame(category = c("Input genes", "After pre-filtering",
                                       "Genes with available padj and finite LFC",
                                       "DEG", "Up-regulated", "Down-regulated"),
                          n = c(n_genes_original, nrow(dds), nrow(res_sig),
                                nrow(DEG), nrow(DEG_up), nrow(DEG_down)))
write.csv(deg_summary, file.path(out_dir, "DEG_summary.csv"), row.names = FALSE)
top_deg_table <- rbind(head(DEG_up, 10), head(DEG_down, 10))
write.csv(top_deg_table, file.path(out_dir, "top_DEG.csv"), row.names = FALSE)
if (!is.null(gene_summary)) {
  write.csv(gene_summary, file.path(out_dir, "single_gene_summary.csv"), row.names = FALSE)
}
if (!is.null(heatmap_matrix)) {
  write.csv(data.frame(gene_id = rownames(heatmap_matrix), heatmap_matrix,
                       check.names = FALSE),
            file.path(out_dir, "heatmap_DEG_zscores.csv"), row.names = FALSE)
}
write.csv(sample_qc, file.path(out_dir, "sample_QC.csv"), row.names = FALSE)
write.csv(normalization_tab, file.path(out_dir, "size_factors.csv"), row.names = FALSE)
write.csv(na_summary, file.path(out_dir, "missing_values_summary.csv"), row.names = FALSE)
write.csv(res_tab[order(res_tab$padj, na.last = TRUE), ],
          file.path(out_dir, "DESeq2_all_results.csv"), row.names = FALSE)
write.csv(DEG, file.path(out_dir, "DEG_all.csv"), row.names = FALSE)
write.csv(DEG_up, file.path(out_dir, "DEG_up.csv"), row.names = FALSE)
write.csv(DEG_down, file.path(out_dir, "DEG_down.csv"), row.names = FALSE)
write.csv(data.frame(gene_id = rownames(norm_counts), norm_counts, check.names = FALSE),
          file.path(out_dir, "normalized_counts.csv"), row.names = FALSE)

# Export ORA results including metadata and any gene lists
if (!is.null(gost_res)) {
  saveRDS(gost_res, file.path(out_dir, "gprofiler_full.rds"))
  if (!is.null(functional_table)) {
    export_table <- functional_table
    # CSV cannot store list columns; convert them to text
    for (nm in names(export_table)) {
      if (is.list(export_table[[nm]])) {
        export_table[[nm]] <- vapply(export_table[[nm]], function(x) {
          paste(unlist(x), collapse = ";")
        }, character(1))
      }
    }
    write.csv(export_table, file.path(out_dir, "gprofiler_ORA.csv"), row.names = FALSE)
  }
  capture.output(str(gost_res$meta), file = file.path(out_dir, "gprofiler_metadata.txt"))
}
```

### 12.2. Exporting publication figures

PDF and SVG retain vector graphics; 600 dpi PNG files may be useful for presentations and teaching. Choose dimensions and aspect ratios appropriate for the intended publication.

```r
# Function to save a ggplot in three formats
save_figure <- function(plot, name, width = 7, height = 5) {
  if (!is.null(plot)) {
    ggsave(file.path(out_dir, paste0(name, ".pdf")), plot = plot,
           width = width, height = height, units = "in")
    ggsave(file.path(out_dir, paste0(name, ".svg")), plot = plot,
           device = svglite::svglite, width = width, height = height, units = "in")
    ggsave(file.path(out_dir, paste0(name, ".png")), plot = plot,
           width = width, height = height, units = "in", dpi = 600)
  }
}
save_figure(fc_plot, "fold_change_vs_log2FC", width = 8, height = 7)
save_figure(blind_pca_plot, "VST_blind_comparison", width = 11, height = 5)
if (exists("formal_workshop_venn")) save_figure(formal_workshop_venn, "formal_effect_venn", width = 8, height = 6)
if (exists("compare_plot")) save_figure(compare_plot, "model_comparison_LFC", width = 8, height = 6)
if (exists("compare_se_plot")) save_figure(compare_se_plot, "model_comparison_SE", width = 8, height = 6)
if (exists("compare_counts_plot")) save_figure(compare_counts_plot, "model_comparison_counts")
save_figure(library_plot, "library_sizes")
save_figure(pca_plot, "PCA")
save_figure(ma_plot, "MA_publication", width = 8, height = 6)
save_figure(volcano_plot, "volcano", width = 8, height = 6)
save_figure(volcano_capped_plot, "volcano_restricted", width = 9, height = 7)
save_figure(counts_barplot, "single_gene_barplot", width = 6, height = 5)
save_figure(gost_static_plot, "gprofiler_Manhattan", width = 12, height = 8)
save_figure(counts_plot, "single_gene_counts")
save_figure(functional_plot, "GO_BP_dotplot", width = 10, height = 12)

# Export heatmaps (grid/gtable objects)
save_figure(sample_heatmap$gtable, "sample_distances", width = 8, height = 7)
save_figure(heatmap_original$gtable, "top_variable_genes_heatmap", width = 8, height = 8)
if (!is.null(gene_heatmap)) {
  save_figure(gene_heatmap$gtable, "top_DEG_heatmap", width = 8, height = 12)
}

# Save base R graphics on a graphics device
pdf(file.path(out_dir, "dispersion.pdf"), width = 7, height = 5)
plotDispEsts(dds, main = "Dispersion estimates - airway")
dev.off()

pdf(file.path(out_dir, "MA_comparison.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
plotMA(res, alpha = padj_threshold, ylim = c(-5, 5), main = "Wald estimates")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
plotMA(res_shrunk, alpha = padj_threshold, ylim = c(-5, 5), main = "apeglm shrinkage")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
dev.off()

if (nrow(DEG) > 0) {
  pdf(file.path(out_dir, "single_gene_counts_standard.pdf"), width = 6, height = 5)
  plotCounts(dds, gene = top_gene, intgroup = "dex")
  dev.off()
}
```

### 12.3. Saving R objects, parameters and software versions

```r
saveRDS(dds, file.path(out_dir, "dds.rds"))
saveRDS(res, file.path(out_dir, "DESeq2_results.rds"))
saveRDS(res_shrunk, file.path(out_dir, "DESeq2_shrunk_results.rds"))
saveRDS(vsd, file.path(out_dir, "vst.rds"))

parameters <- list(
  dataset = "airway", design = deparse(design(dds)),
  contrast = c("dex", "trt", "untrt"),
  min_count = 10, min_samples = as.integer(min_samples),
  alpha = padj_threshold, abs_log2FC = log2FC_threshold,
  DEG_rule = "padj < alpha and abs(unshrunk log2FoldChange) > abs_log2FC",
  selected_genes = selected_genes, label_gene_ids = label_ids,
  heatmap_n_genes = heatmap_n_genes, heatmap_gene_ids = top_ids,
  volcano_limits = c(x = x_limit, y = y_limit), figure_dpi = 600,
  shrinkage = "apeglm", organism = "hsapiens",
  enrichment_sources = functional_sources, enrichment_correction = "g_SCS",
  enrichment_domain = "custom_annotated",
  analysis_date = as.character(Sys.Date())
)
saveRDS(parameters, file.path(out_dir, "analysis_parameters.rds"))
capture.output(dput(parameters), file = file.path(out_dir, "analysis_parameters.txt"))
capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))

# Also record versions of packages used via ::
pkgs <- unique(c(bioc_packages, cran_packages))
write.csv(data.frame(package = pkgs,
                     version = vapply(pkgs, function(x) as.character(packageVersion(x)), character(1))),
          file.path(out_dir, "package_versions.csv"), row.names = FALSE)

sessionInfo()
list.files(out_dir)
```

`sessionInfo()` and package versions document the environment but do not alone guarantee identical reproduction. g:Profiler updates its remote annotation database; save full metadata and result objects. Strict reproduction may require the appropriate archive of the service and restoration of the original R environment.

## 13. Summary

We performed a gene-level analysis starting from raw counts: four biological pairs in `~ cell + dex`, normalization, dispersion estimation, differential testing with multiple-testing adjustment, human gene annotation and functional enrichment with a custom background. We prepared diagnostic and publication-oriented figures and recorded analytical parameters.

Distinguish effect estimates, statistical significance and biological interpretation. DEG and enrichment suggest associations worth investigating but do not by themselves establish molecular mechanisms, protein activity or splicing regulation. Read DEG counts, p-values, figures and functional terms from your own analysis. The linked archived examples illustrate one documented run and are not universal expected outputs.

## 14. Literature and source materials

- Himes BE et al. (2014). RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells. *PLoS ONE* 9(6): e99625. [DOI: 10.1371/journal.pone.0099625](https://doi.org/10.1371/journal.pone.0099625).
- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [DOI: 10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8).
- Love MI, Anders S, Kim V, Huber W. [RNA-seq workflow: gene-level exploratory analysis and differential expression](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html). Bioconductor.
- Love MI, Anders S, Huber W. [Analyzing RNA-seq data with DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html). Bioconductor.
- [airway package — Bioconductor](https://bioconductor.org/packages/release/data/experiment/html/airway.html).
- Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084–2092. [DOI: 10.1093/bioinformatics/bty895](https://doi.org/10.1093/bioinformatics/bty895).
- [gprofiler2 — R package documentation](https://cran.r-project.org/package=gprofiler2) and [g:Profiler documentation](https://biit.cs.ut.ee/gprofiler/page/docs).
- [Gene Expression Omnibus: GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).

# PART II. Scientific Exploration and Discussion

> **Research theme: The impact of bioinformatic decisions on analytical results and biological conclusions.**

Part I investigated the transcriptional response to dexamethasone. In Part II, the analytical methodology itself becomes a subject of investigation. Keep the data fixed but change the analytical approach. Before each experiment, formulate a prediction, make the comparison, evaluate the results and propose an explanation. Neither a small overlap nor a single correct variant is assumed in advance. Agreement does not prove biological correctness; disagreement does not automatically indicate error.

## 15. Scientific questions and experimental plan

| ID | Discussion question | Sections |
|---|---|---|
| Q1 | Does removing lowly expressed genes change the final results? | 16–18 |
| Q2 | How does accounting for biological variation affect DEG identification? | 11.1, 16–18 |
| Q3 | What are the consequences of selecting by nominal rather than adjusted p-values? | 17–18 |
| Q4 | How do alpha and independent filtering affect the results? | 16–18 |
| Q5 | How does changing FDR from 0.05 to 0.01 affect the DEG list? | 17–18 |
| Q6 | How do LFC cutoffs, shrinkage and formal minimum-effect tests influence selection? | 7.4, 17–18 |
| Q7 | Do different DEG lists lead to similar functional conclusions? | 19, 21 |
| Q8 | How do correction methods and significance thresholds in g:Profiler change enrichment results? | 20–21 |
| Q9 | How does the choice of statistical background affect identified processes? | 19–21 |
| Q10 | Which genes and functional terms remain stable across choices? | 18, 21–22 |

**Organization:** run Part I (sections 2–12) first. If extensions 7.4, 10.8 or 11 were skipped, Part II reconstructs the necessary objects or performs its own queries. Prioritize Q1, Q3–Q5 and Q7–Q9 in class; other questions can be distributed among groups. Refitting models and querying online may take considerable time. Comparisons are stored in a separate run directory without overwriting Part I. The archived results and offline helper can support discussion without repeating live queries.

```r
# 15. Configure experiments ----
comparison_root <- file.path(out_dir, "scientific_exploration")
dir.create(comparison_root, recursive = TRUE, showWarnings = FALSE)
comparison_dir <- file.path(comparison_root, paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
# Separate directory for each run: do not mix old and new results.
if (dir.exists(comparison_dir)) comparison_dir <- tempfile("run_", tmpdir = comparison_root)
dir.create(comparison_dir, recursive = TRUE, showWarnings = FALSE)
message("Comparison output: ", comparison_dir)
comparison_alpha <- 0.05
comparison_fdr <- 0.05
comparison_lfc <- 1
strict_alpha <- 0.01
strict_fdr <- 0.01
strict_lfc <- 2
comparison_contrast <- c("dex", "trt", "untrt")
run_enrichment_comparisons <- TRUE # FALSE: DEG comparisons only
run_ranked_comparisons <- TRUE # FALSE: skip additional ordered queries
comparison_sources <- c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC")
comparison_organism <- "hsapiens"
gp_threshold <- 0.05

# Common theme and figure export (English labels, publication formats)
comparison_theme <- theme_bw(base_size = 11) +
  theme(legend.position = "right", plot.title.position = "plot")
comparison_save <- function(p, name, width = 8, height = 6) {
  print(p)
  for (ext in c("pdf", "svg", "png")) {
    ggsave(file.path(comparison_dir, paste0(name, ".", ext)), plot = p,
           device = if (ext == "svg") svglite::svglite else ext,
           width = width, height = height, units = "in", dpi = 600,
           bg = "white", limitsize = FALSE)
  }
  invisible(p)
}
comparison_csv <- function(x, name) {
  write.csv(x, file.path(comparison_dir, paste0(name, ".csv")), row.names = FALSE)
}
```

## 16. Fitting models: pre-filtering, design and independent filtering (Q1, Q2, Q4)

The reference analysis is the same as the main analysis: `~ cell + dex`, at least 10 counts in at least four samples, Wald test, BH, `alpha = 0.05`, independent filtering enabled, `padj < 0.05` and `abs(log2FoldChange) > 1`. Settings are explicit here, independently of any threshold changes in Part I. Pre-filtering removes entire gene rows, not individual reads. The unfiltered variant still uses standard DESeq2 handling of zero counts, outliers and independent filtering.

There is no need to refit a model for each alpha or selection cutoff. Three fits are needed: reference, unfiltered and simple. Alpha acts during `results()`, not `DESeq()`. Pre-filtering can also change normalization and dispersion estimates, a real consequence of removing genes before fitting.

```r
# 16.1. Statistical models ----
# Reuse the fitted model from Part I.
stopifnot(identical(all.vars(design(dds)), c("cell", "dex")))
stopifnot(identical(rownames(dds), rownames(se)[rowSums(assay(se) >= 10) >= 4]))
comparison_dds_filtered <- dds
# No pre-filtering: rebuild from full se.
comparison_dds_unfiltered <- DESeq(DESeqDataSet(se, design = ~ cell + dex))
# Simple model with the same pre-filtering.
if (exists("dds_simple", inherits = FALSE) &&
    identical(rownames(dds_simple), rownames(dds)) &&
    identical(all.vars(design(dds_simple)), "dex")) {
  comparison_dds_simple <- dds_simple
} else {
  comparison_dds_simple <- dds_input
  design(comparison_dds_simple) <- ~ dex
  comparison_dds_simple <- DESeq(comparison_dds_simple)
}
comparison_models <- list(Filtered = comparison_dds_filtered,
                          Unfiltered = comparison_dds_unfiltered,
                          Simple = comparison_dds_simple)
```

### 16.2. Six result tables — what do the abbreviations mean?

Each `comparison_results` element is a DESeqResults table (rows = genes; columns = baseMean, LFC, SE, stat, pvalue, padj). `F` means pre-filtered, `U` unfiltered, and `a05/a01` alpha 0.05/0.01. **No DEG selection takes place yet.**

| Object | Pre-filtering | Design | alpha | Independent filtering | Purpose |
|---|---|---|---:|---|---|
| `F_a05` | Yes | ~ cell + dex | 0.05 | Yes | Reference |
| `F_a01` | Yes | ~ cell + dex | 0.01 | Yes | Alpha effect |
| `U_a05` | No | ~ cell + dex | 0.05 | Yes | Pre-filtering effect |
| `U_a01` | No | ~ cell + dex | 0.01 | Yes | Combined effects |
| `Simple` | Yes | ~ dex | 0.05 | Yes | Design effect |
| `No_IF` | Yes | ~ cell + dex | 0.05 | No | Independent filtering effect |

`filter_threshold` is the threshold on mean normalized counts selected by the algorithm, not the minimum raw-count criterion from 4.2. NA for `No_IF` means no such threshold was estimated. `available_pvalue` counts available nominal tests; `available_padj` counts available adjusted p-values.

```r
# 16.2. Result tables and independent filtering ----
get_comparison_results <- function(model, a, independent = TRUE) {
  results(model, contrast = comparison_contrast, alpha = a,
          independentFiltering = independent, pAdjustMethod = "BH")
}
comparison_results <- list(
  F_a05 = get_comparison_results(comparison_models$Filtered, comparison_alpha),
  F_a01 = get_comparison_results(comparison_models$Filtered, strict_alpha),
  U_a05 = get_comparison_results(comparison_models$Unfiltered, comparison_alpha),
  U_a01 = get_comparison_results(comparison_models$Unfiltered, strict_alpha),
  Simple = get_comparison_results(comparison_models$Simple, comparison_alpha),
  No_IF = get_comparison_results(comparison_models$Filtered, comparison_alpha, FALSE)
)
# Record thresholds and available tests.
filter_diagnostics <- do.call(rbind, lapply(names(comparison_results), function(nm) {
  x <- comparison_results[[nm]]
  ft <- metadata(x)$filterThreshold
  data.frame(result = nm, input_genes = nrow(x),
             available_pvalue = sum(!is.na(x$pvalue)),
             available_padj = sum(!is.na(x$padj)),
             filter_threshold = if (length(ft)) as.numeric(ft)[1] else NA_real_)
}))
print(filter_diagnostics)
comparison_csv(filter_diagnostics, "DESeq2_filter_diagnostics")
filter_plot_data <- rbind(data.frame(result = filter_diagnostics$result, type = "Input genes", n = filter_diagnostics$input_genes),
                          data.frame(result = filter_diagnostics$result, type = "Available p", n = filter_diagnostics$available_pvalue),
                          data.frame(result = filter_diagnostics$result, type = "Available padj", n = filter_diagnostics$available_padj))
filter_plot <- ggplot(filter_plot_data, aes(result, n, fill = type)) +
  geom_col(position = "dodge") + labs(title = "Impact of filtering on test availability", x = NULL, y = "Genes", fill = NULL) + comparison_theme
comparison_save(filter_plot, "DESeq2_filter_counts", 10, 5)
```

**Discussion (Q4):** alpha is the target FDR used when optimizing independent filtering. It neither cuts off nominal p-values nor replaces selection by `padj`. Changing alpha can change the number of available adjusted p-values and their values for some genes even at a fixed final cutoff. Inspect `filter_diagnostics` before the Venn diagrams. See the [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#independent-filtering-of-results).

- Which variant has the most available adjusted p-values?
- Does omitting pre-filtering mean every gene has a nominal p-value?
- What changes between F_a05 and F_a01, and what remains identical?

## 17. DEG variants: individual decisions and combinations (Q1–Q6)

Compare original gene IDs, not symbols. Distinguish the number of available nominal tests from the number of genes eligible for selection. A missing `padj` does not establish absence of differential expression. `Nominal_p` uses the same model and LFC cutoff but selects using available nominal p-values; it does not control FDR and is a demonstration, not a recommended analysis.

Vary `padj` cutoff and alpha independently: nominal vs adjusted p, alpha 0.05 vs 0.01 at fixed cutoff, and padj 0.05 vs 0.01 from the same table. Construct a full 2 × 2 × 2 design (pre-filtering × alpha × FDR), i.e. eight combinations. Compare other decisions individually against the reference. For shrinkage, use the apeglm effect estimate with the same Wald adjusted p-values, not a new test. The formal `greaterAbs` test addresses a different hypothesis and is compared separately.

### 17.1. Variant registry: from six tables to thirteen rules

`variant_spec` is an instruction table, not a gene table. Each row specifies the source (`result`), significance column (`p_column`), significance cutoff (`cutoff`), effect cutoff (`lfc_cutoff`) and LFC type (`shrunk`). `combination_grid` contains eight configurations in the order of `expand.grid()`. Four already occur in the registry, so only four are added. There are 13 rules (9 initial + 4 extra), with the formal effect test separate.

| Variant | Table | Column | Cutoff | \|LFC\| > | Effect |
|---|---|---|---:|---:|---|
| Reference | F_a05 | padj | .05 | 1 | Wald |
| No_pre_filter | U_a05 | padj | .05 | 1 | Wald |
| Simple_design | Simple | padj | .05 | 1 | Wald |
| Nominal_p | F_a05 | pvalue | .05 | 1 | Wald |
| No_independent_filter | No_IF | padj | .05 | 1 | Wald |
| Alpha_001 | F_a01 | padj | .05 | 1 | Wald |
| FDR_001 | F_a05 | padj | .01 | 1 | Wald |
| LFC_2 | F_a05 | padj | .05 | 2 | Wald |
| Shrunken_LFC | F_a05 | padj | .05 | 1 | apeglm |
| U_a01_FDR05 | U_a01 | padj | .05 | 1 | Wald |
| U_a05_FDR01 | U_a05 | padj | .01 | 1 | Wald |
| F_a01_FDR01 | F_a01 | padj | .01 | 1 | Wald |
| U_a01_FDR01 | U_a01 | padj | .01 | 1 | Wald |

Variant names reflect the default settings of section 15. If settings change, read actual parameters from `variant_spec`, not just names.

```r
# 17.1. Variant registry ----
variant_spec <- data.frame(
  variant = c("Reference", "No_pre_filter", "Simple_design", "Nominal_p",
              "No_independent_filter", "Alpha_001", "FDR_001", "LFC_2", "Shrunken_LFC"),
  result = c("F_a05", "U_a05", "Simple", "F_a05", "No_IF", "F_a01",
             "F_a05", "F_a05", "F_a05"),
  p_column = c("padj", "padj", "padj", "pvalue", "padj", "padj", "padj", "padj", "padj"),
  cutoff = c(rep(comparison_fdr, 6), strict_fdr, comparison_fdr, comparison_fdr),
  lfc_cutoff = c(rep(comparison_lfc, 7), strict_lfc, comparison_lfc),
  shrunk = c(rep(FALSE, 8), TRUE), stringsAsFactors = FALSE
)
# Eight combinations, four already in the registry above.
combination_grid <- expand.grid(pre_filter = c(TRUE, FALSE),
                                alpha = c(comparison_alpha, strict_alpha),
                                fdr = c(comparison_fdr, strict_fdr),
                                KEEP.OUT.ATTRS = FALSE)
combination_grid$result <- paste0(ifelse(combination_grid$pre_filter, "F", "U"),
                                   ifelse(combination_grid$alpha == comparison_alpha, "_a05", "_a01"))
combination_grid$variant <- c("Reference", "No_pre_filter", "Alpha_001",
                               "U_a01_FDR05", "FDR_001", "U_a05_FDR01",
                               "F_a01_FDR01", "U_a01_FDR01")
extra <- combination_grid[!combination_grid$variant %in% variant_spec$variant, ]
variant_spec <- rbind(variant_spec, data.frame(
  variant = extra$variant, result = extra$result, p_column = "padj",
  cutoff = extra$fdr, lfc_cutoff = comparison_lfc, shrunk = FALSE))
variant_spec$pre_filter <- !startsWith(variant_spec$result, "U_")
variant_spec$alpha <- ifelse(endsWith(variant_spec$result, "a01"), strict_alpha, comparison_alpha)
variant_spec$independent_filter <- variant_spec$result != "No_IF"
variant_spec$model <- ifelse(variant_spec$result == "Simple", "~ dex", "~ cell + dex")
stopifnot(!anyDuplicated(variant_spec$variant))
print(combination_grid)
print(variant_spec)
comparison_csv(combination_grid, "factorial_design")
comparison_csv(variant_spec, "DEG_variant_specification")
```

### 17.2. Applying every rule to every gene

`select_variant()` chooses the result table, adds `gene_id`, sets `effect` (unshrunken or shrunken LFC) and `selection_p` (p or padj). `eligible` means both criteria have finite values; `selected` is TRUE only if both cutoffs are satisfied. `direction` describes the direction of selected genes. `variant_tables` holds full tables including eligibility and selection; `deg_sets` contains only vectors of selected **gene_id** values. Use those vectors for intersections, unions and g:Profiler.

`lengths(deg_sets)` reports list sizes, not overlap. Check that the reference matches Part I and that lists obtained by tightening only the selection cutoff are subsets of the reference.

```r
# 17.2. Common selection function and full results ----
comparison_shrunk <- if (exists("res_shrunk", inherits = FALSE)) res_shrunk else
  lfcShrink(comparison_dds_filtered, coef = "dex_trt_vs_untrt", type = "apeglm")
select_variant <- function(spec) {
  x <- comparison_results[[spec$result]]
  tab <- as.data.frame(x)
  tab$gene_id <- rownames(x)
  tab$effect <- tab$log2FoldChange
  if (spec$shrunk) {
    tab$effect <- comparison_shrunk$log2FoldChange[match(tab$gene_id, rownames(comparison_shrunk))]
  }
  tab$selection_p <- tab[[spec$p_column]]
  tab$eligible <- is.finite(tab$selection_p) & is.finite(tab$effect)
  tab$selected <- tab$eligible & tab$selection_p < spec$cutoff &
    abs(tab$effect) > spec$lfc_cutoff
  tab$direction <- ifelse(tab$selected, ifelse(tab$effect > 0, "Up", "Down"), "Not selected")
  tab
}
variant_tables <- setNames(lapply(seq_len(nrow(variant_spec)), function(i)
  select_variant(variant_spec[i, ])), variant_spec$variant)
deg_sets <- lapply(variant_tables, function(x) x$gene_id[x$selected])
# Check that identical Part I parameters give identical lists.
if (padj_threshold == comparison_fdr && log2FC_threshold == comparison_lfc) {
  stopifnot(setequal(deg_sets$Reference, DEG$gene_id))
}
# Changing only the cutoff must yield nested lists.
stopifnot(all(deg_sets$FDR_001 %in% deg_sets$Reference))
stopifnot(all(deg_sets$LFC_2 %in% deg_sets$Reference))
print(lengths(deg_sets))
selection_preview <- do.call(rbind, lapply(names(variant_tables), function(nm) {
  x <- variant_tables[[nm]]
  data.frame(variant = nm, eligible = sum(x$eligible), selected = sum(x$selected),
             Up = sum(x$direction == "Up"), Down = sum(x$direction == "Down"))
}))
print(selection_preview)
comparison_csv(selection_preview, "DEG_selection_preview")
selection_long <- rbind(data.frame(variant = selection_preview$variant, direction = "Up", n = selection_preview$Up),
                        data.frame(variant = selection_preview$variant, direction = "Down", n = selection_preview$Down))
selection_plot <- ggplot(selection_long, aes(reorder(variant, n, FUN = sum), n, fill = direction)) +
  geom_col() + coord_flip() + scale_fill_manual(values = c(Up = "#D73027", Down = "#4575B4")) +
  labs(title = "DEG selected under alternative analytical decisions", x = NULL, y = "Genes", fill = NULL) + comparison_theme
comparison_save(selection_plot, "DEG_selection_by_variant", 9, 7)
# Q6 extension: formal minimum-effect test.
comparison_formal <- results(comparison_models$Filtered, contrast = comparison_contrast,
                             alpha = comparison_alpha, lfcThreshold = comparison_lfc,
                             altHypothesis = "greaterAbs")
formal_ids <- rownames(comparison_formal)[which(comparison_formal$padj < comparison_fdr)]
saveRDS(list(results = comparison_results, variants = variant_tables, formal = comparison_formal),
        file.path(comparison_dir, "DESeq2_comparative_results.rds"))
```

**Example from a real run** (airway 1.32.0, DESeq2 1.52.0): the following counts were reconstructed from the author's `DESeq2_all_results.csv` without fitting new models. They are not results for unfiltered models or other alpha values.

| Selection rule | DEG |
|---|---:|
| Reference: padj < 0.05, abs(LFC) > 1 | 951 |
| FDR_001: padj < 0.01, abs(LFC) > 1 | 852 |
| LFC_2: padj < 0.05, abs(LFC) > 2 | 196 |
| Nominal_p: pvalue < 0.05, abs(LFC) > 1 | 1048 |
| Shrunken_LFC: padj < 0.05, abs(shrunken LFC) > 1 | 760 |

- Which decision changes the number of genes most? Does it change the Up/Down balance?
- Must two lists of the same size contain identical genes? Check in 18.
- Why should nominal p-values not be the primary selection criterion when testing thousands of genes?

## 18. Venn diagrams, UpSet and gene stability (Q1–Q6, Q10)

Diagrams show exact set counts, not area-proportional regions. Empty sets retain their zero counts. Use a four-set Venn and UpSet for all eight factorial combinations and all 13 variants. UpSet displays mutually exclusive intersections; show up to the 30 largest intersections and always the all-set core (including zero). Venn labels A–D are short and the caption gives full names and counts. A custom base R UpSet avoids the [ComplexUpset 1.3.3 / ggplot2 4.x conflict](https://github.com/krassowski/complex-upset/issues/213) encountered in the author's environment; it does not depend on g:Profiler. The upper bars give exact intersection sizes; filled connected dots identify member sets, and counts next to labels give set sizes. Core DEG depends on the family of variants, not an independent biological gold standard. Report the eight factorial combinations separately from all variants, including the nominal-p demonstration.

```r
# 18.1. Set comparison functions ----
jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) return(NA_real_) # two empty sets: no information
  length(intersect(a, b)) / length(u)
}
set_membership <- function(sets, id_name = "gene_id") {
  ids <- sort(unique(unlist(sets, use.names = FALSE)))
  d <- data.frame(id = as.character(ids), stringsAsFactors = FALSE)
  names(d)[1] <- id_name
  for (nm in names(sets)) d[[nm]] <- ids %in% sets[[nm]]
  d
}
set_similarity <- function(sets) {
  out <- expand.grid(A = names(sets), B = names(sets), stringsAsFactors = FALSE)
  out$Jaccard <- mapply(function(a, b) jaccard(sets[[a]], sets[[b]]), out$A, out$B)
  out$shared <- mapply(function(a, b) length(intersect(sets[[a]], sets[[b]])), out$A, out$B)
  out
}
plot_similarity <- function(sets, title, filename) {
  x <- set_similarity(sets)
  x$A <- factor(x$A, levels = names(sets))
  x$B <- factor(x$B, levels = rev(names(sets)))
  p <- ggplot(x, aes(A, B, fill = Jaccard)) + geom_tile(color = "white") +
    geom_text(aes(label = ifelse(is.na(Jaccard), "NA", sprintf("%.2f", Jaccard))), size = 2.7) +
    scale_fill_gradient(low = "white", high = "#6699CC", limits = c(0, 1), na.value = "grey75") +
    labs(title = title, x = NULL, y = NULL) + comparison_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) + coord_equal()
  comparison_save(p, filename, max(7, length(sets) * 0.7), max(6, length(sets) * 0.55))
  comparison_csv(x, filename)
}
# Venn helper; fall back to exact disjoint region counts if empty sets cause issues.
plot_venn_comparison <- function(sets, title, filename) {
  m <- set_membership(sets, "id")
  pattern <- if (nrow(m)) apply(m[-1], 1, function(x) paste(names(sets)[as.logical(x)], collapse = " + ")) else character(0)
  regions <- as.data.frame(table(region = pattern), stringsAsFactors = FALSE)
  comparison_csv(regions, paste0(filename, "_regions"))
  if (length(sets) < 2) return(invisible(NULL))
  # Short A–D labels in the diagram; full names and counts below.
  short <- LETTERS[seq_along(sets)]
  display_sets <- setNames(sets, short)
  key <- data.frame(label = short, set = names(sets), n = lengths(sets))
  comparison_csv(key, paste0(filename, "_labels"))
  key_lines <- paste0(short, ": ", names(sets), " (n = ", lengths(sets), ")")
  p <- if (nrow(m)) tryCatch({
    p0 <- ggVennDiagram::ggVennDiagram(display_sets, label = "count", label_alpha = 0) +
      scale_fill_gradient(low = "white", high = "#6699CC") +
      labs(title = paste(strwrap(title, 65), collapse = "\n"),
           subtitle = paste("Shared by all:", length(Reduce(intersect, sets))),
           caption = paste(key_lines, collapse = "\n")) +
      scale_x_continuous(expand = expansion(mult = .20)) +
      scale_y_continuous(expand = expansion(mult = .15)) +
      theme(plot.title.position = "plot", plot.margin = margin(18, 35, 18, 35),
            plot.caption = element_text(hjust = 0, size = 10), plot.caption.position = "plot")
    ggplot2::ggplotGrob(p0) # check plot construction before export
    p0
  }, error = function(e) {message(conditionMessage(e)); NULL}) else NULL
  if (is.null(p)) {
    if (!nrow(regions)) regions <- data.frame(region = "All sets empty", Freq = 0)
    p <- ggplot(regions, aes(Freq, region)) + geom_col(fill = "#6699CC") +
      labs(title = title, subtitle = "Exact intersection counts", x = "Count", y = NULL) + comparison_theme
  }
  comparison_save(p, filename, 10, if (length(sets) > 2) 8 else 7)
}
# Base R UpSet: no ComplexUpset or patchwork dependency.
# Encode mutually exclusive intersections as binary patterns and count once.
plot_upset_comparison <- function(sets, title, filename) {
  if (length(sets) < 2) return(invisible(NULL))
  m <- set_membership(sets, "id")
  k <- length(sets)
  core_n <- length(Reduce(intersect, sets))
  bits <- if (nrow(m)) apply(m[-1], 1, function(x) paste(as.integer(x), collapse = "")) else character(0)
  freq <- sort(table(bits), decreasing = TRUE)
  patterns <- names(freq)
  all_bits <- paste(rep("1", k), collapse = "")
  # Include the all-set intersection even if it is zero.
  if (!all_bits %in% patterns) {
    patterns <- c(patterns, all_bits)
    freq <- c(as.integer(freq), 0L)
  } else freq <- as.integer(freq)
  mat <- t(vapply(strsplit(patterns, "", fixed = TRUE), as.integer, integer(k)))
  labels <- apply(mat, 1, function(z) paste(names(sets)[z == 1], collapse = " + "))
  exact <- data.frame(intersection = labels, n = freq, shared_by_all = patterns == all_bits)
  stopifnot(sum(exact$n) == nrow(m), sum(exact$n[exact$shared_by_all]) == core_n,
            all(as.numeric(crossprod(exact$n, mat)) == as.numeric(lengths(sets))))
  comparison_csv(exact, paste0(filename, "_exact_intersections"))
  comparison_csv(data.frame(set = names(sets), n = lengths(sets)), paste0(filename, "_set_sizes"))
  keep <- unique(c(head(order(freq, decreasing = TRUE), 30), which(patterns == all_bits)))
  shown <- mat[keep, , drop = FALSE]; n <- freq[keep]
  draw_upset <- function() {
    old <- par(no.readonly = TRUE); on.exit({layout(matrix(1L)); par(old)}, add = TRUE)
    layout(matrix(c(1, 2), 2, 1), heights = c(3, max(2, k * 0.35)))
    left <- min(26, max(10, max(nchar(names(sets))) * 0.62 + 3))
    par(mar = c(0.6, left, 4.5, 1.5), xaxs = "i")
    x <- seq_along(n); ymax <- max(1, max(n))
    plot(NA, xlim = c(0.4, length(n) + 0.6), ylim = c(0, ymax * 1.22),
         xaxt = "n", xlab = "", ylab = "Intersection size", bty = "n")
    rect(x - .32, 0, x + .32, n, col = ifelse(patterns[keep] == all_bits, "#D55E00", "#3979B9"), border = NA)
    text(x, n, labels = n, pos = 3, cex = .7, xpd = NA)
    title(main = paste(strwrap(title, 78), collapse = "\n"), cex.main = 1)
    mtext(paste("Exact intersections; shared by every set:", core_n), side = 3, line = .2, cex = .8)
    par(mar = c(2.2, left, 0.3, 1.5), xaxs = "i", yaxs = "i")
    plot(NA, xlim = c(0.4, length(n) + 0.6), ylim = c(.5, k + .5),
         axes = FALSE, xlab = "", ylab = "", bty = "n")
    y <- rev(seq_len(k))
    axis(2, at = y, labels = paste0(names(sets), " (", lengths(sets), ")"), las = 1, tick = FALSE, cex.axis = .72)
    for (i in seq_along(n)) {
      points(rep(i, k), y, pch = 16, col = "grey85", cex = .8)
      hit <- y[shown[i, ] == 1]
      if (length(hit) > 1) segments(i, min(hit), i, max(hit), lwd = 1.6)
      points(rep(i, length(hit)), hit, pch = 16, col = "#263746", cex = .9)
    }
    mtext("Filled dots define exact membership; numbers at left are total set sizes.", side = 1, line = .7, cex = .75)
  }
  # Export without ggplot/patchwork. Close every device even on error.
  w <- max(13, length(n) * .34 + 5); h <- max(6, k * .36 + 3.5)
  for (ext in c("pdf", "svg", "png")) {
    path <- file.path(comparison_dir, paste0(filename, ".", ext))
    if (ext == "pdf") grDevices::pdf(path, width = w, height = h)
    if (ext == "svg") svglite::svglite(path, width = w, height = h)
    if (ext == "png") grDevices::png(path, width = w, height = h, units = "in", res = 600)
    tryCatch(draw_upset(), finally = grDevices::dev.off())
  }
  # RStudio Plots pane may be too small; exported figures remain available.
  tryCatch(draw_upset(), error = function(e) message("Open exported UpSet PDF: ", conditionMessage(e)))
  invisible(exact)
}
```

### 18.2. Pairwise and collective Venn diagrams

Compare each single-decision list with the reference, the four selected variants, and the formal minimum-effect test with the post hoc effect filter. Use exact gene IDs and examine the exported region counts.

```r
# 18.2. Pairwise and collective Venn diagrams ----
# Compare each single-decision variant to the reference.
pair_variants <- c("No_pre_filter", "Simple_design", "Nominal_p", "No_independent_filter",
                   "Alpha_001", "FDR_001", "LFC_2", "Shrunken_LFC")
for (nm in pair_variants) {
  plot_venn_comparison(deg_sets[c("Reference", nm)], paste("DEG: Reference vs", nm),
                       paste0("DEG_venn_", nm))
}
plot_venn_comparison(list(Reference = deg_sets$Reference, Formal_test = formal_ids),
                     "DEG: post hoc cutoff vs formal effect test", "DEG_venn_formal_test")
# Four variants: three specific decisions plus the reference.
plot_venn_comparison(deg_sets[c("Reference", "No_pre_filter", "Alpha_001", "FDR_001")],
                     "DEG: selected analytical decisions", "DEG_venn_four")
factorial_sets <- deg_sets[combination_grid$variant]
plot_upset_comparison(factorial_sets, "DEG: all eight factorial combinations", "DEG_upset_factorial")
plot_upset_comparison(deg_sets, "DEG: all analytical variants", "DEG_upset_all")
plot_similarity(deg_sets, "DEG list similarity (Jaccard)", "DEG_Jaccard")
```

### 18.3. Core DEG, parameter-sensitive genes and summary

Use intersections, unions, Jaccard similarity and the membership matrix. Jaccard is intersection size divided by union size; two empty sets give NA because no informative comparison is possible. Count membership across the factorial family and across all variants. Compare directions only where a gene is selected in more than one variant.

```r
# 18.3. Core DEG, parameter-sensitive genes and summary ----
deg_membership <- set_membership(deg_sets)
deg_membership$n_variants <- rowSums(deg_membership[names(deg_sets)])
deg_membership$n_factorial <- rowSums(deg_membership[names(factorial_sets)])
deg_membership$core_all <- deg_membership$n_variants == length(deg_sets)
deg_membership$core_factorial <- deg_membership$n_factorial == length(factorial_sets)
deg_membership$symbol <- res_tab$symbol[match(deg_membership$gene_id, res_tab$gene_id)]
# Distinguish unavailable tests, non-selection and direction changes.
deg_direction <- data.frame(gene_id = deg_membership$gene_id)
for (nm in names(variant_tables)) {
  x <- variant_tables[[nm]]
  i <- match(deg_direction$gene_id, x$gene_id)
  deg_direction[[nm]] <- ifelse(is.na(i) | !x$eligible[i], "Not eligible", x$direction[i])
}
comparison_csv(deg_direction, "DEG_direction_by_variant")
# Missing symbols outside the reference model do not imply missing genes.
comparison_csv(deg_membership, "DEG_membership")
comparison_csv(deg_membership[deg_membership$core_all, ], "DEG_core_all")
comparison_csv(deg_membership[deg_membership$core_factorial, ], "DEG_core_factorial")
comparison_csv(deg_membership[!deg_membership$core_all, ], "DEG_parameter_sensitive")
core_summary <- data.frame(family = c("All variants", "Factorial combinations"),
  n_variants = c(length(deg_sets), length(factorial_sets)),
  union = c(length(Reduce(union, deg_sets)), length(Reduce(union, factorial_sets))),
  intersection = c(length(Reduce(intersect, deg_sets)), length(Reduce(intersect, factorial_sets))))
core_summary$core_fraction <- with(core_summary, ifelse(union > 0, intersection / union, NA_real_))
print(core_summary)
comparison_csv(core_summary, "DEG_core_summary")
stability_plot <- ggplot(deg_membership, aes(factor(n_variants))) + geom_bar(fill = "#3979B9") +
  labs(title = "Stability of DEG selection", x = "Number of variants selecting a gene", y = "Genes") + comparison_theme
comparison_save(stability_plot, "DEG_stability")
variant_summary <- do.call(rbind, lapply(names(variant_tables), function(nm) {
  x <- variant_tables[[nm]]; ids <- deg_sets[[nm]]
  data.frame(variant = nm, input_genes = nrow(x), available_pvalue = sum(!is.na(x$pvalue)),
    available_padj = sum(!is.na(x$padj)), eligible_genes = sum(x$eligible), DEG = length(ids),
    Up = sum(x$direction == "Up"), Down = sum(x$direction == "Down"),
    shared_reference = length(intersect(ids, deg_sets$Reference)),
    Jaccard = jaccard(ids, deg_sets$Reference))
}))
print(variant_summary)
comparison_csv(variant_summary, "DEG_variant_summary")
```

**Discussion questions:**

- Are differences explained solely by the number of available tests?
- Does changing design have a larger effect than changing the cutoff?
- Why must `FDR_001` be a subset of the reference while `Alpha_001` need not be?
- Do genes selected in every variant have larger effects?
- Can changes in LFC sign under alternative models be observed?
- Do the formal effect test and the post hoc effect filter address the same question?

## 19. Impact of DEG selection on functional enrichment (Q7, Q9)

In this experiment change only the gene list. For all variants use `hsapiens`, the same sources, g:SCS, threshold 0.05, ORA and a common background (union of genes eligible for selection). This is a controlled comparison, not a recommendation to use a universal background for independent studies. Also compare with each variant's own background. Use Ensembl IDs without version suffixes; deduplicate for g:Profiler only. Identify functional terms by the pair `source` + `term_id`, never by term name alone.

The remote service updates its data. Request non-significant results as well (`significant = FALSE`) to distinguish reported non-significant terms from unreported terms. Save responses and metadata. An empty input means no analysis; an error or NULL means an unavailable result, not evidence of no enrichment. Rerunning from section 15 creates a new output directory. Set `run_enrichment_comparisons <- FALSE` to skip online comparative queries; use the archived helper separately for a documented offline comparison.

### 19.1. Input lists and background validation

```r
# 19.1. Input lists and background validation ----
to_ensembl <- function(x) sort(unique(sub("\\.[0-9]+$", "", x[!is.na(x) & nzchar(x)])))
gp_queries <- lapply(deg_sets, to_ensembl)
gp_backgrounds <- lapply(variant_tables, function(x) to_ensembl(x$gene_id[x$eligible]))
gp_common_background <- Reduce(union, gp_backgrounds)
stopifnot(all(vapply(names(gp_queries), function(nm) {
  all(gp_queries[[nm]] %in% gp_backgrounds[[nm]])
}, logical(1))))
writeLines(gp_common_background, file.path(comparison_dir, "common_background.txt"))
for (nm in names(gp_queries)) {
  writeLines(gp_queries[[nm]], file.path(comparison_dir, paste0("query_", nm, ".txt")))
}
```

### 19.2. g:Profiler query function and status tracking

The helper validates the query against its background, caches identical successful requests within the run, records failures, and identifies comparable responses. Check database versions and do not silently pool incompatible versions.

```r
# 19.2. g:Profiler helper and query status ----
# Comparative variants do not overwrite gost_res from Part I.
gp_cache <- new.env(parent = emptyenv())
gp_cache$args <- list()
gp_cache$values <- list()
gp_run <- function(query, background = NULL, correction = "g_SCS", ordered = FALSE) {
  if (!run_enrichment_comparisons) return(list(status = "disabled", result = NULL))
  if (!length(query)) return(list(status = "empty_query", result = NULL))
  if (!is.null(background)) stopifnot(all(query %in% background))
  args <- list(query = query, organism = comparison_organism, ordered_query = ordered,
               multi_query = FALSE, significant = FALSE, user_threshold = gp_threshold,
               correction_method = correction, sources = comparison_sources,
               domain_scope = if (is.null(background)) "annotated" else "custom_annotated")
  if (!is.null(background)) args$custom_bg <- sort(unique(background))
  # Reuse identical successful requests from this run.
  hits <- which(vapply(gp_cache$args, identical, logical(1), y = args))
  if (length(hits)) return(gp_cache$values[[hits[1]]])
  obj <- tryCatch(do.call(gprofiler2::gost, args), error = function(e) e)
  if (inherits(obj, "error")) {
    message("g:Profiler: ", conditionMessage(obj))
    return(list(status = "error", result = NULL, detail = conditionMessage(obj)))
  }
  if (is.null(obj) || is.null(obj$result)) return(list(status = "no_response", result = obj))
  ans <- list(status = "ok", result = obj)
  gp_cache$args <- c(gp_cache$args, list(args))
  gp_cache$values <- c(gp_cache$values, list(ans))
  ans
}
gp_version <- function(x) {
  v <- x$result$meta$version
  if (length(v)) paste(unlist(v), collapse = ";") else NA_character_
}
gp_status <- function(runs) {
  data.frame(variant = names(runs), status = vapply(runs, function(x) x$status, character(1)),
             database_version = vapply(runs, gp_version, character(1)),
             detail = vapply(runs, function(x) if (is.null(x$detail)) "" else x$detail, character(1)))
}
# Comparable responses only; if the database changes, exclude later versions.
gp_usable <- function(runs) {
  s <- gp_status(runs)
  ok <- s$status == "ok"
  versions <- unique(s$database_version[ok & !is.na(s$database_version)])
  if (length(versions) > 1) {
    warning("Multiple g:Profiler database versions: comparing only the first known version; rerun for consistency.")
    ok <- ok & !is.na(s$database_version) & s$database_version == versions[1]
  }
  if (any(ok & is.na(s$database_version))) warning("Some database versions could not be verified.")
  s$variant[ok]
}
gp_terms <- function(run, threshold = gp_threshold) {
  if (run$status != "ok") return(NULL)
  t <- run$result$result
  if (!nrow(t)) return(character(0))
  unique(paste(t$source, t$term_id, sep = "::")[which(t$p_value < threshold)])
}
gp_table <- function(runs) {
  tabs <- lapply(names(runs), function(nm) {
    if (runs[[nm]]$status != "ok") return(NULL)
    t <- runs[[nm]]$result$result
    t$analysis_variant <- rep(nm, nrow(t))
    t$term_key <- if (nrow(t)) paste(t$source, t$term_id, sep = "::") else character(0)
    t
  })
  dplyr::bind_rows(tabs)
}
```

### 19.3. All DEG variants with common and variant-specific background

```r
# 19.3. All DEG variants, common and own backgrounds ----
gp_list_runs <- setNames(lapply(names(gp_queries), function(nm) {
  message("Shared background: ", nm)
  gp_run(gp_queries[[nm]], gp_common_background)
}), names(gp_queries))
# Additional experiment: use each variant’s own background.
# Do not repeat a request if the list and background are identical.
gp_own_runs <- setNames(lapply(names(gp_queries), function(nm) {
  if (setequal(gp_backgrounds[[nm]], gp_common_background)) return(gp_list_runs[[nm]])
  message("Variant-specific background: ", nm)
  gp_run(gp_queries[[nm]], gp_backgrounds[[nm]])
}), names(gp_queries))
comparison_csv(gp_status(gp_list_runs), "GP_list_status")
comparison_csv(gp_status(gp_own_runs), "GP_own_background_status")
saveRDS(list(shared = gp_list_runs, own = gp_own_runs, queries = gp_queries,
             common_background = gp_common_background, backgrounds = gp_backgrounds),
        file.path(comparison_dir, "GP_DEG_variants.rds"))
```

### 19.4. Discussion summary — impact of DEG lists and background

The table contains query status, input size, significant term counts by source and similarity to the reference. An unavailable or incomparable response is NA, not zero. Plots compare common and variant-specific backgrounds. Jaccard compares each variant with the reference under the same background strategy. Equal term counts do not imply identical processes.

```r
# 19.4. Summary table and plot helpers ----
gp_summary_by_source <- function(runs, reference, threshold = gp_threshold, query_sizes = NULL) {
  good <- gp_usable(runs)
  reference_terms <- if (reference %in% good) gp_terms(runs[[reference]], threshold) else NULL
  tab <- do.call(rbind, lapply(names(runs), function(nm) {
    usable <- nm %in% good
    terms <- if (usable) gp_terms(runs[[nm]], threshold) else NULL
    sources <- c(comparison_sources, "ALL")
    n <- if (usable) c(vapply(comparison_sources, function(src)
      sum(startsWith(terms, paste0(src, "::"))), integer(1)), length(terms)) else rep(NA_integer_, length(sources))
    data.frame(variant = nm, source = sources, n_terms = n,
               status = runs[[nm]]$status, comparable = usable,
               input_genes = if (is.null(query_sizes)) NA_integer_ else unname(query_sizes[nm]),
               Jaccard = if (usable && reference %in% good) jaccard(terms, reference_terms) else NA_real_)
  }))
  tab
}
plot_gp_summary <- function(tab, title, filename, group_col = NULL) {
  d <- tab[tab$source != "ALL" & !is.na(tab$n_terms), ]
  totals <- tab[tab$source == "ALL", ]
  lev <- rev(unique(tab$variant))
  d$variant <- factor(d$variant, levels = lev)
  totals$variant <- factor(totals$variant, levels = lev)
  totals$display_n <- ifelse(is.na(totals$n_terms), 0, totals$n_terms)
  totals$display_label <- ifelse(is.na(totals$n_terms), "NA", as.character(totals$n_terms))
  p <- ggplot(d, aes(variant, n_terms, fill = source)) + geom_col() +
    geom_text(data = totals, aes(variant, display_n, label = display_label), inherit.aes = FALSE,
              hjust = -0.15, size = 3) + coord_flip(clip = "off") +
    scale_x_discrete(drop = FALSE) + scale_y_continuous(expand = expansion(mult = c(0, .18), add = c(0, 1))) +
    labs(title = title, subtitle = "NA: unavailable or incomparable; 0: valid result, no significant terms",
         x = NULL, y = "Significant functional terms", fill = "Source") + comparison_theme +
    theme(plot.margin = margin(8, 24, 8, 8))
  if (!is.null(group_col)) p <- p + facet_wrap(as.formula(paste("~", group_col)), ncol = 1)
  comparison_save(p, filename, 10, max(6, length(unique(tab$variant)) * .42 + if (is.null(group_col)) 2 else 6))
}
summary_shared <- gp_summary_by_source(gp_list_runs, "Reference", query_sizes = lengths(gp_queries))
summary_own <- gp_summary_by_source(gp_own_runs, "Reference", query_sizes = lengths(gp_queries))
summary_shared$background <- "Common"; summary_own$background <- "Variant-specific"
section19_summary <- rbind(summary_shared, summary_own)
# Direct background comparison with the same gene list.
section19_background <- data.frame(variant = names(gp_queries),
  Jaccard = vapply(names(gp_queries), function(nm) {
    if (!nm %in% gp_usable(gp_list_runs) || !nm %in% gp_usable(gp_own_runs)) return(NA_real_)
    a <- gp_list_runs[[nm]]; b <- gp_own_runs[[nm]]
    va <- gp_version(a); vb <- gp_version(b)
    if (!is.na(va) && !is.na(vb) && va != vb) return(NA_real_)
    jaccard(gp_terms(a), gp_terms(b))
  }, numeric(1)))
print(section19_background)
comparison_csv(section19_background, "GP_section19_background_Jaccard")
section19_summary$common_vs_own_Jaccard <- section19_background$Jaccard[match(section19_summary$variant, section19_background$variant)]
print(section19_summary[section19_summary$source == "ALL", ])
comparison_csv(section19_summary, "GP_section19_summary")
plot_gp_summary(section19_summary, "Functional enrichment by DEG list and background", "GP_section19_terms", "background")
# Jaccard for all terms versus the reference, separately for both backgrounds.
section19_j <- section19_summary[section19_summary$source == "ALL" & is.finite(section19_summary$Jaccard), ]
if (nrow(section19_j)) {
  p19 <- ggplot(section19_j, aes(variant, Jaccard, color = background)) +
    geom_point(size = 3, position = position_dodge(width = .5)) + coord_flip() +
    scale_y_continuous(limits = c(0, 1)) + labs(title = "Functional similarity to reference",
      x = NULL, y = "Jaccard", color = "Background") + comparison_theme
  comparison_save(p19, "GP_section19_Jaccard", 9, 7)
}
```

**Discussion questions:**

- Does a larger DEG list necessarily yield more GO, KEGG and Reactome terms?
- Which lists have similar term counts but low Jaccard? Inspect terms in 21.
- Under a common background, does changing gene membership affect results more than changing the background for a fixed list?
- Which responses are unavailable, and why must these not be treated as zero?

## 20. Impact of g:Profiler parameters with a fixed gene list (Q8, Q9)

GP1–GP4 retain the reference list and its own background. Compare g:SCS, FDR and Bonferroni and adjusted p cutoffs of 0.05 and 0.01. Do not apply BH again to g:Profiler's `p_value`, which is already adjusted according to the requested method. GP5 changes background only: default `annotated` vs `custom_annotated` with genes eligible for selection. GP6 changes list composition (all, up, down). GP7 compares ORA with ordered queries: the statistical question changes, and this exploratory analysis is not classical GSEA. Keep organism and sources fixed.

```r
# 20.1. GP1–GP5: correction, significance and background ----
gp_reference_query <- gp_queries$Reference
gp_reference_bg <- gp_backgrounds$Reference
gp_parameter_runs <- list(
  gSCS = gp_own_runs$Reference,
  FDR = gp_run(gp_reference_query, gp_reference_bg, correction = "fdr"),
  Bonferroni = gp_run(gp_reference_query, gp_reference_bg, correction = "bonferroni"),
  Default_background = gp_run(gp_reference_query, background = NULL)
)
# Apply the 0.01 cutoff to the same gSCS table from GP1–GP3.
# GP6: direction-specific lists and the same background.
ref_tab <- variant_tables$Reference
gp_direction_runs <- list(
  All_DEG = gp_parameter_runs$gSCS,
  Up = gp_run(to_ensembl(ref_tab$gene_id[ref_tab$direction == "Up"]), gp_reference_bg),
  Down = gp_run(to_ensembl(ref_tab$gene_id[ref_tab$direction == "Down"]), gp_reference_bg)
)
```

### 20.2. GP7 — ordered gene lists based on Wald statistics

The positive and negative rankings contain the same eligible genes in reverse order. Query order matters. Treat their results separately from ORA.

```r
# 20.2. GP7: ordered lists by Wald statistic ----
rank_reference <- ref_tab[ref_tab$eligible & is.finite(ref_tab$stat), ]
# Do not sort alphabetically: query order matters.
ranked_ids <- function(decreasing) {
  ids <- rank_reference$gene_id[order(rank_reference$stat, decreasing = decreasing)]
  unique(sub("\\.[0-9]+$", "", ids))
}
gp_rank_runs <- list(ORA = gp_parameter_runs$gSCS)
if (run_ranked_comparisons) {
  gp_rank_runs$Positive_rank <- gp_run(ranked_ids(TRUE), gp_reference_bg, ordered = TRUE)
  gp_rank_runs$Negative_rank <- gp_run(ranked_ids(FALSE), gp_reference_bg, ordered = TRUE)
}
comparison_csv(gp_status(gp_parameter_runs), "GP_parameters_status")
comparison_csv(gp_status(gp_direction_runs), "GP_direction_status")
comparison_csv(gp_status(gp_rank_runs), "GP_rank_status")
saveRDS(list(parameters = gp_parameter_runs, direction = gp_direction_runs, ranked = gp_rank_runs),
        file.path(comparison_dir, "GP_parameter_results.rds"))
```

### 20.3. Discussion summary — g:Profiler parameters

Compare term counts by source and correction method with the same DEG list and its own background, except for the explicitly labeled alternative background. Apply the 0.01 threshold to the existing g:SCS table rather than sending another query. Display direction-specific lists and ordered queries separately because they address different statistical questions.

```r
# 20.3. Summary tables and plots ----
section20_params <- gp_summary_by_source(gp_parameter_runs, "gSCS")
section20_strict <- gp_summary_by_source(gp_parameter_runs["gSCS"], "gSCS", threshold = 0.01)
section20_strict$variant <- "gSCS_0.01"
# Jaccard versus gSCS at 0.05, not versus the same list at 0.01.
if ("gSCS" %in% gp_usable(gp_parameter_runs)) {
  section20_strict$Jaccard <- jaccard(gp_terms(gp_parameter_runs$gSCS, 0.01),
                                      gp_terms(gp_parameter_runs$gSCS, gp_threshold))
}
section20_params <- rbind(section20_params, section20_strict)
section20_direction <- gp_summary_by_source(gp_direction_runs, "All_DEG")
section20_ranked <- gp_summary_by_source(gp_rank_runs, "ORA")
print(section20_params[section20_params$source == "ALL", ])
print(section20_direction[section20_direction$source == "ALL", ])
print(section20_ranked[section20_ranked$source == "ALL", ])
comparison_csv(section20_params, "GP_section20_parameter_summary")
comparison_csv(section20_direction, "GP_section20_direction_summary")
comparison_csv(section20_ranked, "GP_section20_ranked_summary")
plot_gp_summary(section20_params, "Effect of g:Profiler correction, threshold and background", "GP_section20_parameters")
plot_gp_summary(section20_direction, "All, up- and down-regulated genes", "GP_section20_direction")
plot_gp_summary(section20_ranked, "ORA vs ordered queries", "GP_section20_ranked")
param_j <- section20_params[section20_params$source == "ALL" & is.finite(section20_params$Jaccard), ]
if (nrow(param_j)) {
  p20 <- ggplot(param_j, aes(reorder(variant, Jaccard), Jaccard)) +
    geom_col(fill = "#3979B9") + coord_flip() + scale_y_continuous(limits = c(0, 1)) +
    labs(title = "Functional similarity to g:SCS (0.05)", x = NULL, y = "Jaccard") + comparison_theme
  comparison_save(p20, "GP_section20_parameter_Jaccard", 8, 5)
}
```

**Discussion questions:**

- How many terms remain after switching from g:SCS to FDR or Bonferroni? Do annotation sources differ?
- Does a term significant at g:SCS 0.05 remain significant at 0.01? What about another correction?
- Is using the entire annotated genome rather than the experimental background justified?
- Are the conclusions for Up and Down the same? Why do ORA and ordered queries address different questions?
- Which processes remain stable across methods? Identify them in 21.

## 21. Functional term comparison — diagrams, heatmaps and stability (Q7–Q10)

As for DEG, compare exact identifiers. Terms with similar biological meaning can have distinct IDs, and a gene can belong to many terms. Jaccard does not account for the GO hierarchy; supplement numerical comparisons with discussion of term content. Record successful queries for each comparison family. Do not replace unavailable queries with empty sets. If not all queries are valid, calculate the core only over available comparable results and explicitly mark incompleteness.

### 21.1. Term sets and export of full tables

```r
# 21.1. Term sets and full table export ----
gp_sets <- function(runs) {
  good <- gp_usable(runs)
  lapply(runs[good], gp_terms)
}
# Convert list columns to text for CSV; RDS preserves complete objects.
export_gp_table <- function(runs, filename) {
  t <- gp_table(runs)
  if (!ncol(t)) return(invisible(NULL))
  for (nm in names(t)) if (is.list(t[[nm]])) {
    t[[nm]] <- vapply(t[[nm]], function(x) paste(unlist(x), collapse = ";"), character(1))
  }
  comparison_csv(t, filename)
}
export_gp_table(gp_list_runs, "GP_all_terms_shared_background")
export_gp_table(gp_own_runs, "GP_all_terms_own_background")
export_gp_table(gp_parameter_runs, "GP_all_terms_parameters")
export_gp_table(gp_direction_runs, "GP_all_terms_direction")
export_gp_table(gp_rank_runs, "GP_all_terms_ranked")
gp_list_sets <- gp_sets(gp_list_runs)
gp_parameter_sets <- gp_sets(gp_parameter_runs)
gp_direction_sets <- gp_sets(gp_direction_runs)
gp_rank_sets <- gp_sets(gp_rank_runs)
```

### 21.2. Venn diagrams — effect of DEG lists and g:Profiler choices

```r
# 21.2. Venn diagrams — DEG lists and g:Profiler choices ----
# Skip unavailable comparisons; their status is recorded in CSV.
gp_venn_if_available <- function(sets, names_to_use, title, filename) {
  if (all(names_to_use %in% names(sets))) {
    plot_venn_comparison(sets[names_to_use], title, filename)
  } else message("Unavailable comparison: ", filename)
}
for (nm in pair_variants) {
  gp_venn_if_available(gp_list_sets, c("Reference", nm), paste("Functional terms: Reference vs", nm),
                       paste0("GP_venn_list_", nm))
}
gp_venn_if_available(gp_list_sets, c("Reference", "No_pre_filter", "Alpha_001", "FDR_001"),
                     "Functional terms: selected analytical decisions", "GP_venn_list_four")
gp_venn_if_available(gp_parameter_sets, c("gSCS", "FDR"), "g:SCS vs FDR", "GP_venn_gSCS_FDR")
gp_venn_if_available(gp_parameter_sets, c("FDR", "Bonferroni"), "FDR vs Bonferroni", "GP_venn_FDR_Bonferroni")
gp_venn_if_available(gp_parameter_sets, c("gSCS", "FDR", "Bonferroni"),
                     "Functional terms: correction methods", "GP_venn_corrections")
gp_venn_if_available(gp_parameter_sets, c("gSCS", "Default_background"),
                     "Functional terms: custom vs default background", "GP_venn_background")
if ("gSCS" %in% names(gp_parameter_sets)) {
  gp_cutoff_sets <- list(gSCS_05 = gp_terms(gp_parameter_runs$gSCS, 0.05),
                         gSCS_01 = gp_terms(gp_parameter_runs$gSCS, 0.01))
  stopifnot(all(gp_cutoff_sets$gSCS_01 %in% gp_cutoff_sets$gSCS_05))
  plot_venn_comparison(gp_cutoff_sets, "g:SCS threshold: 0.05 vs 0.01", "GP_venn_cutoff")
}
gp_venn_if_available(gp_direction_sets, c("All_DEG", "Up", "Down"),
                     "Functional terms: all DEG vs up vs down", "GP_venn_direction")
if (run_ranked_comparisons) gp_venn_if_available(gp_rank_sets,
  c("ORA", "Positive_rank", "Negative_rank"), "ORA vs ordered queries", "GP_venn_ranked")
# Compare backgrounds for each variant while keeping the gene list fixed.
for (nm in names(gp_queries)) {
  if (setequal(gp_backgrounds[[nm]], gp_common_background)) next
  rr <- list(Shared_background = gp_list_runs[[nm]], Own_background = gp_own_runs[[nm]])
  ss <- gp_sets(rr)
  gp_venn_if_available(ss, names(rr), paste("Background choice:", nm), paste0("GP_venn_own_bg_", nm))
}
```

### 21.3. Collective intersections and term similarity matrix

Compare all available DEG variants; retain a record of how many were expected. Export exact term memberships and the core for the comparable subset.

```r
# 21.3. Collective intersections and term similarity matrix ----
if (length(gp_list_sets) >= 2) {
  plot_upset_comparison(gp_list_sets, "Functional terms: available DEG variants", "GP_upset_all")
  plot_similarity(gp_list_sets, "Functional term similarity (Jaccard)", "GP_Jaccard")
  gp_membership <- set_membership(gp_list_sets, "term_key")
  gp_membership$n_variants <- rowSums(gp_membership[names(gp_list_sets)])
  gp_membership$core_available <- gp_membership$n_variants == length(gp_list_sets)
  comparison_csv(gp_membership, "GP_term_membership")
  comparison_csv(gp_membership[gp_membership$core_available, ], "GP_core_available_terms")
  gp_core_summary <- data.frame(available = length(gp_list_sets), expected = length(gp_list_runs),
    complete = length(gp_list_sets) == length(gp_list_runs),
    union = length(Reduce(union, gp_list_sets)), intersection = length(Reduce(intersect, gp_list_sets)))
  print(gp_core_summary)
  comparison_csv(gp_core_summary, "GP_core_summary")
}
if (length(gp_parameter_sets) >= 2) {
  plot_similarity(gp_parameter_sets, "Functional terms: g:Profiler parameters", "GP_parameter_Jaccard")
}
```

### 21.4. Heatmap of term stability and significance

```r
# 21.4. Term stability and significance heatmap ----
plot_gp_heatmap <- function(runs, filename, title, n_terms = 30) {
  good <- gp_usable(runs)
  if (length(good) < 2) return(invisible(NULL))
  t <- gp_table(runs[good])
  if (!nrow(t)) return(invisible(NULL))
  sig <- t[is.finite(t$p_value) & t$p_value < gp_threshold, ]
  if (!nrow(sig)) return(invisible(NULL))
  top <- sig %>% group_by(term_key) %>%
    summarise(n = n_distinct(analysis_variant), best = min(p_value),
              term_name = first(term_name), .groups = "drop") %>%
    arrange(desc(n), best, term_key) %>% head(n_terms)
  # One cell per term × variant.
  cells <- expand.grid(term_key = top$term_key, analysis_variant = good, stringsAsFactors = FALSE)
  observed <- t %>% group_by(term_key, analysis_variant) %>%
    summarise(p_value = if (all(is.na(p_value))) NA_real_ else min(p_value, na.rm = TRUE), .groups = "drop")
  cells <- left_join(cells, observed, by = c("term_key", "analysis_variant"))
  cells$score <- ifelse(is.na(cells$p_value), NA_real_,
    ifelse(cells$p_value < gp_threshold, -log10(pmax(cells$p_value, .Machine$double.xmin)), 0))
  cells$analysis_variant <- factor(cells$analysis_variant, levels = good)
  labels <- setNames(paste0(top$term_name, " (", sub("^.*::", "", top$term_key), ")"), top$term_key)
  cells$term_key <- factor(cells$term_key, levels = rev(top$term_key))
  p <- ggplot(cells, aes(analysis_variant, term_key, fill = score)) + geom_tile(color = "white") +
    scale_fill_gradient(low = "#F7FBFF", high = "#08519C", na.value = "grey75") +
    scale_y_discrete(labels = function(x) vapply(labels[x], function(s)
      paste(strwrap(s, width = 48), collapse = "\n"), character(1))) +
    labs(title = title, subtitle = "Grey: not reported; light: reported but not significant",
         x = NULL, y = NULL, fill = "-Log10 adjusted p\n(significant only)") + comparison_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 8))
  comparison_save(p, filename, max(9, length(good) * 0.65 + 4), max(6, nrow(top) * 0.45 + 2))
  comparison_csv(cells, filename)
}
plot_gp_heatmap(gp_list_runs, "GP_stability_heatmap", "Stability of functional enrichment")
plot_gp_heatmap(gp_parameter_runs, "GP_parameter_heatmap", "Influence of g:Profiler parameters")
```

The heatmap shows up to 30 terms with greatest stability and significance. Color indicates `-log10(p_value)` for significant terms only; gray cells mean unreported terms, and light cells indicate reported but non-significant terms. Unavailable queries are excluded. This visualizes the stability of results, not differences in biological effect size.

## 22. Experimental summary and scientific discussion (Q1–Q10)

The following table combines DEG results and significant term counts. GO and all selected annotation sources are recorded separately. An unavailable query produces NA, not zero. When comparing backgrounds or corrections, term count is not the only metric: examine shared and unique processes and differences between gene-list and functional-result stability.

### 22.1. Combined DEG and g:Profiler summary

```r
# 22.1. Combined DEG and g:Profiler table ----
variant_summary$GP_status <- vapply(gp_list_runs[variant_summary$variant], function(x) x$status, character(1))
variant_summary$GP_comparable <- variant_summary$variant %in% names(gp_list_sets)
variant_summary$GO_terms <- vapply(variant_summary$variant, function(nm) {
  if (!nm %in% names(gp_list_sets)) return(NA_integer_)
  sum(grepl("^GO:", gp_list_sets[[nm]]))
}, integer(1))
variant_summary$all_functional_terms <- vapply(variant_summary$variant, function(nm) {
  if (!nm %in% names(gp_list_sets)) return(NA_integer_)
  length(gp_list_sets[[nm]])
}, integer(1))
variant_summary$functional_Jaccard <- vapply(variant_summary$variant, function(nm) {
  if (!all(c("Reference", nm) %in% names(gp_list_sets))) return(NA_real_)
  jaccard(gp_list_sets$Reference, gp_list_sets[[nm]])
}, numeric(1))
print(variant_summary)
comparison_csv(variant_summary, "FINAL_DEG_and_functional_summary")
parameter_summary <- gp_status(gp_parameter_runs)
parameter_summary$significant_terms <- vapply(parameter_summary$variant, function(nm) {
  if (!nm %in% names(gp_parameter_sets)) return(NA_integer_)
  length(gp_parameter_sets[[nm]])
}, integer(1))
parameter_summary$Jaccard_vs_gSCS <- vapply(parameter_summary$variant, function(nm) {
  if (!all(c("gSCS", nm) %in% names(gp_parameter_sets))) return(NA_real_)
  jaccard(gp_parameter_sets$gSCS, gp_parameter_sets[[nm]])
}, numeric(1))
print(parameter_summary)
comparison_csv(parameter_summary, "GP_parameter_summary")
# Compare gene-list and functional-term similarity.
if (any(is.finite(variant_summary$functional_Jaccard))) {
  p <- ggplot(variant_summary, aes(Jaccard, functional_Jaccard, label = variant)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(color = "#3979B9", size = 3, na.rm = TRUE) +
    ggrepel::geom_text_repel(seed = 42, size = 3, max.overlaps = Inf, na.rm = TRUE) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = "Gene list vs functional result stability", x = "DEG Jaccard", y = "Functional term Jaccard") +
    comparison_theme
  comparison_save(p, "FINAL_gene_vs_functional_similarity")
}
# Save parameters, sets and environment for reproducibility.
saveRDS(list(spec = variant_spec, factorial = combination_grid,
             deg_sets = deg_sets, functional_sets = gp_list_sets,
             gp_parameters = gp_parameter_sets, common_bg = gp_common_background,
             organism = comparison_organism, sources = comparison_sources,
             enrichment_threshold = gp_threshold, run_enrichment = run_enrichment_comparisons,
             run_ranked = run_ranked_comparisons, date = Sys.Date()),
        file.path(comparison_dir, "comparison_parameters_and_sets.rds"))
capture.output(sessionInfo(), file = file.path(comparison_dir, "sessionInfo.txt"))
print(list.files(comparison_dir))
```

### 22.2. Final questions: from results to conclusions

- **Q1–Q2:** Which changes the DEG list more: removing low-expression genes or simplifying the model? How can biological effects be separated from donor variation?
- **Q3–Q5:** Why are nominal p-values insufficient for FDR control? Does alpha have the same effect as the final cutoff? Which set relations follow mathematically from their definitions and which depend on the data?
- **Q6:** Does a large estimated LFC imply a reliable effect? Should shrinkage and the formal minimum-effect test yield the same list?
- **Q7:** Can a small change in gene lists lead to a large change in functional terms? Can functional similarity exceed DEG similarity?
- **Q8–Q9:** How do alternative corrections and backgrounds change results? Are more terms necessarily better? How would you justify the background for your own data?
- **Q10:** Are genes and processes shared by all variants the best candidates for validation? What about parameter-sensitive genes? Which independent data, e.g. RT-qPCR, would support conclusions?

**Final assignment:** justify a chosen workflow and propose one robust conclusion, one sensitive to analytical decisions and one that cannot be resolved from these data. Refer to `FINAL_DEG_and_functional_summary.csv`, Venn diagrams, UpSet plots and g:Profiler results. Do not choose parameters merely to produce a desired biological outcome; justify analytical choices and explicitly report exploration.

### 22.3. Part II outputs

In `results/airway/scientific_exploration/run_.../` you will find variant and factorial specifications, filter diagnostics, RDS objects, gene lists and backgrounds, Venn and UpSet diagrams, Jaccard matrices, heatmaps, shared genes and terms, query status tables, the final summary and environment information. Figures are exported as PDF, SVG and 600 dpi PNG; tables use English headings. When g:Profiler is unavailable, only computable outputs and query statuses are produced. Each execution of section 15 creates a new directory to avoid mixing runs.

Additional documentation: [ggVennDiagram](https://CRAN.R-project.org/package=ggVennDiagram), [UpSet: Lex et al. (2014)](https://doi.org/10.1109/TVCG.2014.2346248), [gprofiler2](https://CRAN.R-project.org/package=gprofiler2), [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

---

*DESeq2-tutorial · Teaching materials · airway dataset*

## Archived results and optional follow-up experiments

The [archived example results](../../example-results/airway/README.md) document the actual December 2026 run. Use [the offline R helper](../../scripts/03_explore_archived_airway.R) to reproduce selected comparisons without g:Profiler requests. Eight factorial combinations shared 833 genes and 109 significant functional terms; all 13 variants shared 182 genes and five terms. Term sets use the common background and source-plus-ID keys. The archived [core progression table](../../example-results/airway/02-scientific-exploration/tables/core_progression.csv) illustrates order-dependent changes when decisions are added. The [mapping and effective domain table](../../example-results/airway/02-scientific-exploration/tables/GP_mapping_and_effective_domain.csv) distinguishes submitted, recognized and source-annotated IDs. The archived correction comparison and the zero significant ordered-query results warrant follow-up rather than generalization. [Optional ordered-query sensitivity script](../../scripts/04_ordered_query_sensitivity.R) prepares full, directional and truncated rankings; online requests are disabled by default and have not been performed in this update. [Standalone input exporter](../../scripts/01_export_airway_inputs.R) generates the original package counts and metadata, not normalized counts.
