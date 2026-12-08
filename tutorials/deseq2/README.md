## Differential expression with DESeq2

*A guided route through the official rnaseqGene workflow*

### Primary reading

- [RNA-seq workflow: gene-level exploratory analysis and differential expression](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html).
- [Analyzing RNA-seq data with DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

We use the real [airway dataset](https://github.com/prodakt/DESeq2-tutorial/blob/main/datasets/airway/README.md) as the provisional example. The full official workflows include upstream data-processing approaches; our guided analysis starts with the packaged count data.

### Guided analysis

1. Inspect count data and sample metadata.
2. Specify the paired design `~ cell + dex` and set untreated as reference.
3. Apply a documented low-count prefilter, inspect sample quality and perform DESeq2 analysis.
4. Review size factors, dispersion, transformed data and PCA.
5. Extract an explicit treatment contrast, interpret log2 fold changes and adjusted p-values, and examine the MA plot.
6. Export a full results table and selected gene lists for functional analysis.

```r
library(airway)
library(DESeq2)
data(airway)
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds$dex <- relevel(dds$dex, ref = "untrt")
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
summary(res)
plotMA(res, alpha = 0.05)
```

The filtering rule is a teaching choice, not a universal recommendation. The donor/cell-line term reflects the experimental pairing. VST is for exploratory graphics, not the input to the differential expression test.

Download the [starter analysis script](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/02_deseq2_airway.R). Run it from the repository root after installing the required packages. Results are generated locally.

### Discussion

Why account for donor identity? How does dispersion influence significance? What can an adjusted p-value establish, and what cannot it establish? How should a biologically meaningful effect size be defined? Compare post hoc fold-change filtering with a formal effect-size threshold test in `results()`.

Next: [visualization](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/visualization/README.md) and [functional enrichment](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/functional-analysis/README.md).
