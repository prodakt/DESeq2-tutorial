## Before the seminar

::: {.seminar-checklist}

### What to bring

- Your laptop and charger, with R and RStudio (or another suitable R IDE) installed.
- Local copies of the teaching scripts and dataset.
- Basic familiarity with R objects, scripts and data frames.
- Internet access for the online functional enrichment service.

:::

### 1. RNA-seq theory: laboratory workflow, sequencing and bioinformatics

Review these materials before attending. The seminar starts from gene-level counts, so the laboratory workflow and upstream processing are prerequisites rather than live exercises.

| Topic | Recommended resource |
|---|---|
| RNA-seq technology and the overall experimental workflow | [EMBL-EBI: Introduction to RNA-seq and functional interpretation](https://www.ebi.ac.uk/training/materials/introduction-to-rna-seq-materials/) |
| RNA library preparation: RNA selection, fragmentation, cDNA and adapter ligation | [Illumina: RNA library preparation workflows (webinar)](https://knowledge.illumina.com/library-preparation/rna-library-prep/library-preparation-rna-library-prep-reference_material-list/000008044) |
| How Illumina sequencing works: sequencing by synthesis | [Illumina: Overview of Sequencing by Synthesis (video)](https://www.youtube.com/watch?v=fCd6B5HRaZ8) |
| Upstream bioinformatics: sequence data, experimental design and RNA-seq analysis | [Illumina: Introduction to Sequencing Data Analysis (video)](https://www.youtube.com/watch?v=XdoAnsDPMfA) |
| From reads to count matrix and differential expression | [Bioconductor: rnaseqGene workflow](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html) and [EMBL-EBI course content](https://www.ebi.ac.uk/training/materials/introduction-to-rna-seq-materials/course-content/) |

Be prepared to explain what a FASTQ file contains, why read quality and alignment/quantification matter, how a gene-by-sample count matrix is generated, and why biological replication and sample metadata are needed. [Full reference collection](https://github.com/prodakt/DESeq2-tutorial/blob/main/resources/references.md).

### 2. DO THIS BEFORE THE SEMINAR {#do-this-before-the-seminar}

::: {.seminar-checklist}

**Required practical preparation.** Install a compatible version of [R](https://cran.r-project.org/) and [RStudio Desktop](https://posit.co/download/rstudio-desktop/). Run the following complete section in RStudio before the seminar, not during the workshop. Installation is needed only for missing packages.

Download and extract the [repository ZIP](https://github.com/prodakt/DESeq2-tutorial/archive/refs/heads/main.zip), or clone the repository. Open RStudio with the repository root as the working directory. You may run the code below or use [00_install_packages.R](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/00_install_packages.R) and [00_check_installation.R](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/00_check_installation.R).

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
                   "ggrepel", "gprofiler2", "svglite", "ggVennDiagram")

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

# Load packages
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

# Check your environment
R.version.string
BiocManager::version()
packageVersion("DESeq2")
packageVersion("airway")
packageVersion("gprofiler2")

# Quick readiness check (no differential expression analysis)
data("airway", package = "airway")
stopifnot(ncol(airway) == 8L)
print(table(airway$cell, airway$dex))
sessionInfo()
```

You should see eight samples arranged in four pairs, one untreated and one dexamethasone-treated sample per cell line. Resolve installation or loading errors before the seminar. Save your `sessionInfo()` for troubleshooting. The UpSet graphics use base R; ComplexUpset and patchwork are not required.

:::

### 3. Prepare for the scientific discussion

- Review the [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html), focusing on experimental design, log2 fold changes, Wald tests and multiple testing.
- Familiarize yourself with the [g:Profiler web interface](https://biit.cs.ut.ee/gprofiler/gost).
- Review the [scientific questions](#scientific-questions) (Q1–Q10). Think of one analytical decision that might change the final biological interpretation.

The dataset is available locally through the `airway` package; no FASTQ files or prior computation are required. The tutorial also shows how to export and re-import the original gene-count matrix and sample metadata as separate TSV files. Open the [English tutorial](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/airway/README_EN.md) and [English R script](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/airway/airway_EN.R). [Archived example results](https://prodakt.github.io/DESeq2-tutorial/pages/example-results.html) are available for offline discussion.
