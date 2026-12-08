# Publication-oriented figure starter examples. Run after 02_deseq2_airway.R.
suppressPackageStartupMessages(library(DESeq2))
library(ggplot2)
library(pheatmap)
out <- "results/airway"
fig <- file.path(out, "figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
a <- readRDS(file.path(out, "analysis.rds"))
palette <- c(untrt = "#3973AC", trt = "#B94D32")
pca <- plotPCA(a$vsd, intgroup = c("dex", "cell"), returnData = TRUE)
percent <- round(100 * attr(pca, "percentVar"), 1)
p <- ggplot(pca, aes(PC1, PC2, color = dex, shape = cell)) +
  geom_point(size = 3) + scale_color_manual(values = palette) +
  labs(x = paste0("PC1 (", percent[1], "%)"), y = paste0("PC2 (", percent[2], "%)"),
       color = "Dexamethasone", shape = "Cell line") + theme_classic(base_size = 12)
ggsave(file.path(fig, "pca.pdf"), p, width = 6, height = 4.5)
d <- as.data.frame(a$res)
d <- d[!is.na(d$padj) & is.finite(d$log2FoldChange), ]
d$group <- "Other"
d$group[d$padj < a$alpha & d$log2FoldChange > a$lfc_cutoff] <- "Up"
d$group[d$padj < a$alpha & d$log2FoldChange < -a$lfc_cutoff] <- "Down"
# Floor numerical zero only for plotting; original adjusted p-values are unchanged.
d$minus_log10_padj <- -log10(pmax(d$padj, .Machine$double.xmin))
p <- ggplot(d, aes(log2FoldChange, minus_log10_padj, color = group)) +
  geom_point(size = 0.9, alpha = 0.65) +
  geom_vline(xintercept = c(-a$lfc_cutoff, a$lfc_cutoff), linetype = 2) +
  geom_hline(yintercept = -log10(a$alpha), linetype = 2) +
  scale_color_manual(values = c(Other = "grey65", Up = "#B94D32", Down = "#3973AC")) +
  labs(x = "log2 fold change (treated / untreated)", y = "-log10 adjusted p-value", color = NULL) +
  theme_classic(base_size = 12)
ggsave(file.path(fig, "volcano.pdf"), p, width = 6, height = 4.5)
# Exploratory heatmap: top variable genes, not selected by significance.
m <- SummarizedExperiment::assay(a$vsd)
v <- apply(m, 1, var)
idx <- head(order(v, decreasing = TRUE), 30)
ann <- as.data.frame(SummarizedExperiment::colData(a$vsd))[, c("dex", "cell"), drop = FALSE]
pheatmap(m[idx, , drop = FALSE], scale = "row", annotation_col = ann,
         annotation_colors = list(dex = palette), fontsize_row = 7,
         filename = file.path(fig, "heatmap.pdf"), width = 7, height = 8)
message("Example vector figures saved to ", fig)
