# Guided teaching draft inspired by the official rnaseqGene and DESeq2 vignettes.
# Run from the repository root. See tutorials/deseq2/README.md for sources.
suppressPackageStartupMessages(library(airway))
suppressPackageStartupMessages(library(DESeq2))
data(airway)
alpha <- 0.05
lfc_cutoff <- 1
out <- "results/airway"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
print(colData(airway))
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds$dex <- relevel(dds$dex, ref = "untrt")
# Illustrative prefilter: at least ten reads in at least four samples.
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = alpha)
print(summary(res, alpha = alpha))
vsd <- vst(dds, blind = FALSE)
res_tab <- data.frame(gene_id = rownames(res), as.data.frame(res), row.names = NULL)
eligible <- !is.na(res_tab$padj) & is.finite(res_tab$log2FoldChange)
# Post hoc teaching selection; not a formal test against a nonzero effect threshold.
up <- eligible & res_tab$padj < alpha & res_tab$log2FoldChange > lfc_cutoff
down <- eligible & res_tab$padj < alpha & res_tab$log2FoldChange < -lfc_cutoff
write.csv(res_tab, file.path(out, "deseq2_results.csv"), row.names = FALSE)
writeLines(res_tab$gene_id[eligible], file.path(out, "background.txt"))
writeLines(res_tab$gene_id[up], file.path(out, "upregulated.txt"))
writeLines(res_tab$gene_id[down], file.path(out, "downregulated.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
saveRDS(list(dds = dds, res = res, vsd = vsd, alpha = alpha, lfc_cutoff = lfc_cutoff),
        file.path(out, "analysis.rds"))
# In interactive R, inspect the standard plots.
if (interactive()) {
  plotDispEsts(dds)
  plotMA(res, alpha = alpha)
  print(plotPCA(vsd, intgroup = c("dex", "cell")))
}
message("Results saved in ", out)
