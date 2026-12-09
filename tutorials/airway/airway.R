# =============================================================================
# AIRWAY — analiza różnicowej ekspresji genów i analiza funkcjonalna
# DESeq2 + g:Profiler | polska wersja dydaktyczna
# Odpowiednik README.md — kod w tej samej kolejności
# =============================================================================
# Uruchamiaj sekcje kolejno w jednej sesji RStudio (Ctrl+Enter).
# Nagłówki z ---- są widoczne w Document Outline / nawigacji sekcji RStudio.
# CZĘŚĆ I: Practical Workshop — od zliczeń do wyników publikacyjnych.
# CZĘŚĆ II: Scientific Exploration & Discussion — eksperymenty z parametrami.
# MYŚL PRZEWODNIA: wpływ decyzji podejmowanych przez bioinformatyka
# na końcowe wyniki i wnioski biologiczne.
# Rozszerzenia 7.4, 10.8 i 11 można pominąć; część II odtworzy potrzebne obiekty.
# Przed każdym eksperymentem sformułuj przewidywanie, potem porównaj wyniki.
# Ustaw katalog roboczy na główny katalog repozytorium.
# Internet jest potrzebny podczas instalacji oraz korzystania z g:Profiler.
# Dokumentacja i szczegółowy opis: README.md w tym samym katalogu.
# Dane: Himes et al. (2014), GSE52778; Bioconductor airway.
# =============================================================================

# -----------------------------------------------------------------------------
# 2. Wymagane pakiety R ----
# -----------------------------------------------------------------------------
# Instalacja BiocManager, jeżeli jest potrzebny
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

# Pakiety Bioconductor
bioc_packages <- c("airway", "DESeq2", "SummarizedExperiment",
                   "apeglm", "AnnotationDbi", "org.Hs.eg.db")

# Pakiety CRAN
cran_packages <- c("RColorBrewer", "pheatmap", "ggplot2", "dplyr",
                   "ggrepel", "gprofiler2", "svglite",
                   "ggVennDiagram", "ComplexUpset", "patchwork")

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

# Ładowanie bibliotek
library(airway)
library(DESeq2)
library(SummarizedExperiment)
library(RColorBrewer)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(ggrepel)
library(gprofiler2)

# Kontynuacja sekcji
# Sprawdzenie środowiska
R.version.string
BiocManager::version()
packageVersion("DESeq2")
packageVersion("airway")
packageVersion("gprofiler2")

# Ustaw katalog główny swojego repozytorium (jeżeli potrzeba).
# Przykład lokalny autora tutorialu – odkomentuj i dostosuj ścieżkę:
# setwd("D:/GIT/GitHub/DESeq2-tutorial/")
getwd()
out_dir <- file.path("results", "airway")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 3.1. Wczytanie obiektu airway ----
# -----------------------------------------------------------------------------
# Wczytanie danych z zainstalowanego pakietu
data("airway", package = "airway")
se <- airway

# Podstawowe informacje o obiekcie
class(se)
se
dim(se)
assayNames(se)

# -----------------------------------------------------------------------------
# 3.2. Macierz surowych zliczeń ----
# -----------------------------------------------------------------------------
# Wiersze = geny; kolumny = próbki
cts <- assay(se)
dim(cts)
head(cts)
head(rownames(cts))
colnames(cts)

# Zliczenia muszą być nieujemne, całkowite i bez braków
stopifnot(all(is.finite(cts)), all(cts >= 0),
          all(cts == floor(cts)), !anyDuplicated(rownames(cts)))

# -----------------------------------------------------------------------------
# 3.3. Metadane próbek ----
# -----------------------------------------------------------------------------
coldata <- as.data.frame(colData(se))
coldata
coldata[, c("cell", "dex")]

# Czy próbki w macierzy i metadanych są identyczne i w tej samej kolejności?
stopifnot(identical(colnames(cts), rownames(coldata)))

# Układ eksperymentu
with(coldata, table(cell, dex))

# -----------------------------------------------------------------------------
# 3.4. Informacje genomowe ----
# -----------------------------------------------------------------------------
# Zobacz, jak zapisano regiony genomowe genów
head(rowRanges(se), 3)
head(rowData(se))

# -----------------------------------------------------------------------------
# 4.1. Formuła projektowa ----
# -----------------------------------------------------------------------------
# Jawne ustawienie poziomów faktorów
se$cell <- factor(se$cell)
se$dex <- factor(se$dex, levels = c("untrt", "trt"))
stopifnot(!anyNA(se$cell), !anyNA(se$dex))
stopifnot(all(table(se$cell, se$dex) == 1))

# Kontrola macierzy modelu
model_matrix <- model.matrix(~ cell + dex, data = as.data.frame(colData(se)))
model_matrix
stopifnot(qr(model_matrix)$rank == ncol(model_matrix))

# Budowa obiektu bezpośrednio z SummarizedExperiment
dds <- DESeqDataSet(se, design = ~ cell + dex)
dds
design(dds)
levels(dds$dex)

# -----------------------------------------------------------------------------
# 4.2. Wstępne filtrowanie genów (pre-filtering) ----
# -----------------------------------------------------------------------------
n_genes_original <- nrow(dds)
min_samples <- min(table(dds$dex))
keep <- rowSums(counts(dds) >= 10) >= min_samples

dds <- dds[keep, ]
cat("Liczba genów przed filtrowaniem:", n_genes_original, "\n")
cat("Liczba genów po filtrowaniu:", nrow(dds), "\n")
cat("Liczba odrzuconych genów:", sum(!keep), "\n")

# Zachowanie obiektu przed dopasowaniem modelu do późniejszego porównania
dds_input <- dds

# -----------------------------------------------------------------------------
# 5.1. Wielkość bibliotek i liczba wykrytych genów ----
# -----------------------------------------------------------------------------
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

# Wspólny motyw i kolory wykresów publikacyjnych
treatment_colors <- c(untrt = "#4575B4", trt = "#D73027")
theme_publication <- function(base_size = 12) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
          plot.title = element_text(face = "bold"),
          legend.position = "bottom")
}

# -----------------------------------------------------------------------------
# 5.2. Transformacja stabilizująca wariancję (VST) ----
# -----------------------------------------------------------------------------
# Normalizacja wstępna do eksploracji
# Właściwe testy nadal będą wykonane na surowych zliczeniach
dds <- estimateSizeFactors(dds)

# Wstępna eksploracja bez korzystania z informacji o projekcie
vsd_qc <- vst(dds, blind = TRUE)
head(assay(vsd_qc))

# Alternatywna transformacja (opcjonalna; wolniejsza)
# rld_qc <- rlog(dds, blind = TRUE)

# -----------------------------------------------------------------------------
# 5.3. PCA Plot (Principal Component Analysis) ----
# -----------------------------------------------------------------------------
pca_data <- plotPCA(vsd_qc, intgroup = c("dex", "cell"),
                    ntop = 500, returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)
# Standardowy wykres DESeq2 jako punkt odniesienia
print(plotPCA(vsd_qc, intgroup = c("dex", "cell")))
# Identyfikatory próbek – kolumna name pochodzi z plotPCA()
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

# -----------------------------------------------------------------------------
# 5.4. Sample Distance Heatmap ----
# -----------------------------------------------------------------------------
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

# -----------------------------------------------------------------------------
# 6.2. Normalizacja – Size Factors ----
# -----------------------------------------------------------------------------
# Size factors oszacowano już podczas kontroli jakości
sizeFactors(dds)

# Znormalizowane zliczenia
norm_counts <- counts(dds, normalized = TRUE)
head(norm_counts)

normalization_tab <- data.frame(
  sample = colnames(dds),
  cell = dds$cell, dex = dds$dex,
  library_size = colSums(cts)[colnames(dds)],
  size_factor = sizeFactors(dds)
)
normalization_tab

# -----------------------------------------------------------------------------
# 6.3. Uruchomienie głównej analizy DESeq ----
# -----------------------------------------------------------------------------
dds <- DESeq(dds)
resultsNames(dds)

# -----------------------------------------------------------------------------
# 6.4. Pobranie wyników ----
# -----------------------------------------------------------------------------
padj_threshold <- 0.05
log2FC_threshold <- 1

res <- results(dds, contrast = c("dex", "trt", "untrt"),
               alpha = padj_threshold)
head(res)
summary(res)

# Definicje kolumn tabeli wyników
mcols(res)$description

# -----------------------------------------------------------------------------
# 6.5. Stabilizacja log2FoldChange (LFC shrinkage) ----
# -----------------------------------------------------------------------------
coef_name <- "dex_trt_vs_untrt"
stopifnot(coef_name %in% resultsNames(dds))
res_shrunk <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm")
head(res_shrunk)

# -----------------------------------------------------------------------------
# 7.1. Konwersja do data.frame ----
# -----------------------------------------------------------------------------
res_tab <- as.data.frame(res)
res_tab$gene_id <- rownames(res_tab)

# Łączenie po identyfikatorze, a nie na podstawie przypadkowej kolejności
idx <- match(res_tab$gene_id, rownames(res_shrunk))
stopifnot(!anyNA(idx))
res_tab$log2FC_shrunk <- res_shrunk$log2FoldChange[idx]
res_tab$lfcSD_shrunk <- res_shrunk$lfcSE[idx]

head(res_tab)

# -----------------------------------------------------------------------------
# 7.2. Brakujące wartości i independent filtering ----
# -----------------------------------------------------------------------------
na_summary <- data.frame(
  category = c("All analyzed genes", "Missing pvalue", "Missing padj only",
               "Available padj"),
  n = c(nrow(res_tab), sum(is.na(res_tab$pvalue)),
        sum(!is.na(res_tab$pvalue) & is.na(res_tab$padj)),
        sum(!is.na(res_tab$padj)))
)
na_summary
metadata(res)$filterThreshold

# Geny, dla których można zastosować ustalone kryteria selekcji
res_sig <- res_tab[!is.na(res_tab$padj) & is.finite(res_tab$log2FoldChange), ]

# -----------------------------------------------------------------------------
# 7.3. Progi i klasyfikacja genów ----
# -----------------------------------------------------------------------------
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
cat("Liczba genów up-regulated:", nrow(DEG_up), "\n")
cat("Liczba genów down-regulated:", nrow(DEG_down), "\n")
table(res_sig$significant)
head(DEG)

# -----------------------------------------------------------------------------
# 7.4. Formalne testowanie minimalnej wielkości efektu (rozszerzenie) ----
# -----------------------------------------------------------------------------
res_threshold <- results(dds, contrast = c("dex", "trt", "untrt"),
                         alpha = padj_threshold,
                         lfcThreshold = log2FC_threshold,
                         altHypothesis = "greaterAbs")
summary(res_threshold)
cat("DEG w formalnym teście progu efektu:",
    sum(res_threshold$padj < padj_threshold, na.rm = TRUE), "\n")

# -----------------------------------------------------------------------------
# 8. Adnotacja genów ----
# -----------------------------------------------------------------------------
# Usuwamy ewentualny sufiks wersji identyfikatora tylko do mapowania
# Oryginalny gene_id pozostaje bez zmian
res_tab$ensembl_id <- sub("\\.[0-9]+$", "", res_tab$gene_id)
annotation_db <- org.Hs.eg.db::org.Hs.eg.db
valid_keys <- intersect(unique(res_tab$ensembl_id),
                        AnnotationDbi::keys(annotation_db, keytype = "ENSEMBL"))

# Przy mapowaniu niejednoznacznym zapisujemy NA zamiast dowolnego symbolu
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

# Dodanie klasyfikacji, z zachowaniem wszystkich analizowanych genów
res_tab$significant <- as.character(res_sig$significant[match(res_tab$gene_id, res_sig$gene_id)])
res_tab$significant[is.na(res_tab$significant)] <- "Not classified"

# Odświeżenie tabel bez zmiany przyjętej selekcji
res_sig <- res_tab[res_tab$significant != "Not classified", ]
DEG <- res_sig[res_sig$significant != "Not selected", ]
DEG <- DEG[order(DEG$padj), ]
DEG_up <- DEG[DEG$significant == "Up-regulated", ]
DEG_down <- DEG[DEG$significant == "Down-regulated", ]

head(DEG[, c("gene_id", "symbol", "gene_name", "log2FoldChange", "padj")])
cat("Geny bez jednoznacznego symbolu:", sum(is.na(res_tab$symbol)), "\n")

# -----------------------------------------------------------------------------
# 9.1. Dispersion Plot ----
# -----------------------------------------------------------------------------
plotDispEsts(dds, main = "Dispersion estimates - airway")

# -----------------------------------------------------------------------------
# 9.2.1. Standardowy MA Plot – przed i po shrinkage ----
# -----------------------------------------------------------------------------
# Porównanie efektów przed i po shrinkage na tych samych osiach
old_par <- par(mfrow = c(1, 2))
plotMA(res, alpha = padj_threshold, ylim = c(-5, 5), main = "Wald estimates")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
plotMA(res_shrunk, alpha = padj_threshold, ylim = c(-5, 5), main = "apeglm shrinkage")
abline(h = c(-log2FC_threshold, log2FC_threshold), lty = 2, col = "grey50")
par(old_par)

# -----------------------------------------------------------------------------
# 9.2.2. Własny MA Plot – cztery kategorie genów ----
# -----------------------------------------------------------------------------
# Wspólna klasyfikacja genów – raz, dla obu wykresów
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

# Trzy geny do oznaczenia: zmień symbole lub identyfikatory Ensembl
selected_genes <- c("CRISPLD2", "FKBP5", "DUSP1")
label_ids <- character()
for (g in selected_genes) {
  hits <- which(res_sig$gene_id == g | res_sig$ensembl_id == g |
                  (!is.na(res_sig$symbol) & res_sig$symbol == g))
  if (length(hits) == 1) {
    label_ids <- c(label_ids, res_sig$gene_id[hits])
  } else {
    message("Nie znaleziono jednoznacznego genu w tabeli do wykresów: ", g,
            ". W razie potrzeby podaj pełny identyfikator Ensembl.")
  }
}
label_ids <- unique(label_ids)
res_sig[res_sig$gene_id %in% label_ids,
        c("gene_id", "label", "log2FoldChange", "padj", "plot_class")]

# Kontynuacja sekcji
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

# -----------------------------------------------------------------------------
# 9.3. Transformacja VST po dopasowaniu modelu ----
# -----------------------------------------------------------------------------
vsd <- vst(dds, blind = FALSE)
head(assay(vsd))

# -----------------------------------------------------------------------------
# 9.4.1. Pełny zakres wykresu ----
# -----------------------------------------------------------------------------
volcano_data <- res_sig[order(res_sig$plot_class), ]
# Ochrona przed -log10(0) wskutek numerycznego zaokrąglenia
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

# -----------------------------------------------------------------------------
# 9.4.2. Wersja ograniczona do log2FC od −5 do 5 i −log10(padj) do 50 ----
# -----------------------------------------------------------------------------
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

# -----------------------------------------------------------------------------
# 9.5.1. Heatmap w stylu oficjalnego rnaseqGene ----
# -----------------------------------------------------------------------------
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

# -----------------------------------------------------------------------------
# 9.5.2. Heatmap publikacyjna – wybrane DEG, zielony–czarny–czerwony ----
# -----------------------------------------------------------------------------
heatmap_n_genes <- 50
# NULL = automatyczny wybór DEG; opcjonalnie wektor pełnych gene_id z DEG
heatmap_gene_ids <- NULL
gene_heatmap <- NULL
heatmap_matrix <- NULL
if (is.null(heatmap_gene_ids)) {
  top_ids <- head(DEG$gene_id, heatmap_n_genes)
} else {
  top_ids <- intersect(unique(heatmap_gene_ids), DEG$gene_id)
  if (length(top_ids) < length(unique(heatmap_gene_ids))) {
    message("Pominięto identyfikatory, których nie ma na liście DEG.")
  }
}
if (length(top_ids) >= 2) {
  mat <- vst_mat[top_ids, , drop = FALSE]
  # Usunięcie wierszy o zerowej wariancji przed standaryzacją
  mat <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]
  if (nrow(mat) >= 2) {
    mat_z <- t(scale(t(mat)))
    rn <- res_tab$label[match(rownames(mat_z), res_tab$gene_id)]
    # Zachowanie oryginalnych identyfikatorów w macierzy do eksportu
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
    message("Za mało genów o niezerowej wariancji do heatmapy.")
  }
} else {
  message("Za mało DEG do przygotowania heatmapy.")
}

# -----------------------------------------------------------------------------
# 9.6. Counts Plot for Single Gene ----
# -----------------------------------------------------------------------------
counts_plot <- NULL
counts_barplot <- NULL
gene_summary <- NULL
if (nrow(DEG) > 0) {
  top_gene <- DEG$gene_id[1]
  top_label <- DEG$label[1]

  # 1. Standardowy wykres jak w oficjalnym tutorialu
  plotCounts(dds, gene = top_gene, intgroup = "dex")

  # 2. Wykres z parami biologicznymi (pseudocount 0.5 dla skali log)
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

  # 3. Wykres słupkowy: średnia +/- SD i wszystkie 4 pomiary w każdej grupie
  # Do wykresu liniowego na osi Y używamy zliczeń bez pseudocount.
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
  message("Brak DEG - pominięto wykres pojedynczego genu.")
}

# -----------------------------------------------------------------------------
# 9.7. Wykres wybranego biologicznie genu (rozszerzenie) ----
# -----------------------------------------------------------------------------
res_tab[which(res_tab$symbol == "CRISPLD2"),
        c("gene_id", "symbol", "baseMean", "log2FoldChange", "log2FC_shrunk", "padj")]

# -----------------------------------------------------------------------------
# 10.2. Przygotowanie list genów i tła statystycznego ----
# -----------------------------------------------------------------------------
background_genes <- unique(res_sig$ensembl_id)
queries <- list(
  All_DEG = unique(DEG$ensembl_id),
  Up_regulated = unique(DEG_up$ensembl_id),
  Down_regulated = unique(DEG_down$ensembl_id)
)
queries <- queries[lengths(queries) > 0]

cat("Liczba genów w zadeklarowanym tle:", length(background_genes), "\n")
lengths(queries)
stopifnot(all(unlist(queries, use.names = FALSE) %in% background_genes))

# -----------------------------------------------------------------------------
# 10.3. Uruchomienie analizy funkcjonalnej ----
# -----------------------------------------------------------------------------
functional_sources <- c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC")
gost_res <- NULL

# Zapytanie do usługi internetowej g:Profiler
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
      message("Błąd połączenia/analizy g:Profiler: ", conditionMessage(e))
      NULL
    }
  )
} else {
  message("Brak DEG do analizy funkcjonalnej.")
}

if (!is.null(gost_res)) {
  head(gost_res$result)
  str(gost_res$meta, max.level = 2)
} else {
  message("Nie uzyskano tabeli wzbogacenia. Sprawdź komunikaty usługi i liczebność list.")
}

# -----------------------------------------------------------------------------
# 10.4. Interpretacja tabeli wyników ----
# -----------------------------------------------------------------------------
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

# -----------------------------------------------------------------------------
# 10.5. Standardowy wykres g:Profiler ----
# -----------------------------------------------------------------------------
gost_static_plot <- NULL
if (!is.null(gost_res) && nrow(gost_res$result) > 0) {
  gost_plot <- gprofiler2::gostplot(gost_res, capped = TRUE, interactive = TRUE)
  print(gost_plot)
  # Wersja statyczna do publikacji i eksportu
  gost_static_plot <- gprofiler2::gostplot(gost_res, capped = TRUE, interactive = FALSE)
  print(gost_static_plot)
}

# -----------------------------------------------------------------------------
# 10.6. Dot Plot – własna wizualizacja wyników ----
# -----------------------------------------------------------------------------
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
    message("Brak istotnych terminów GO:BP dla oddzielnych kierunków zmian.")
  }
}

# -----------------------------------------------------------------------------
# 10.7. g:Profiler w przeglądarce internetowej ----
# -----------------------------------------------------------------------------
# Listy do wykorzystania w przeglądarce
writeLines(background_genes, file.path(out_dir, "background_ensembl.txt"))
for (nm in names(queries)) {
  writeLines(queries[[nm]], file.path(out_dir, paste0(nm, "_ensembl.txt")))
}

# -----------------------------------------------------------------------------
# 10.8. Analiza uporządkowanej listy genów (rozszerzenie) ----
# -----------------------------------------------------------------------------
# Rozszerzenie: uruchom, jeśli chcesz porównać podejścia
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

# -----------------------------------------------------------------------------
# 11.1. Porównanie projektu sparowanego i uproszczonego ----
# -----------------------------------------------------------------------------
# Rozszerzenie: dodatkowe dopasowanie modelu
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
compare_plot <- ggplot(compare_tab, aes(lfc_paired, lfc_simple)) +
  geom_point(alpha = 0.25, size = 1, na.rm = TRUE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(x = "Log2FC: paired model", y = "Log2FC: simple model",
       title = "Effect of experimental design") + coord_equal() + theme_bw()
print(compare_plot)
write.csv(model_comparison, file.path(out_dir, "model_comparison.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 11.2. Wpływ progów selekcji ----
# -----------------------------------------------------------------------------
# Porównanie progów na tej samej tabeli wyników (alpha = 0.05)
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

# -----------------------------------------------------------------------------
# 12.1. Eksport tabel ----
# -----------------------------------------------------------------------------
# Tabele podsumowujące do publikacji (anglojęzyczne nagłówki)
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

# Eksport wyników ORA, w tym pełnych metadanych i ewentualnych list genów
if (!is.null(gost_res)) {
  saveRDS(gost_res, file.path(out_dir, "gprofiler_full.rds"))
  if (!is.null(functional_table)) {
    export_table <- functional_table
    # CSV nie obsługuje kolumn listowych; zamieniamy je na tekst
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

# -----------------------------------------------------------------------------
# 12.2. Eksport wykresów do publikacji ----
# -----------------------------------------------------------------------------
# Funkcja zapisująca wykres ggplot w trzech formatach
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
save_figure(library_plot, "library_sizes")
save_figure(pca_plot, "PCA")
save_figure(ma_plot, "MA_publication", width = 8, height = 6)
save_figure(volcano_plot, "volcano", width = 8, height = 6)
save_figure(volcano_capped_plot, "volcano_restricted", width = 9, height = 7)
save_figure(counts_barplot, "single_gene_barplot", width = 6, height = 5)
save_figure(gost_static_plot, "gprofiler_Manhattan", width = 12, height = 8)
save_figure(counts_plot, "single_gene_counts")
save_figure(functional_plot, "GO_BP_dotplot", width = 10, height = 12)

# Eksport heatmap (obiekty grid/gtable)
save_figure(sample_heatmap$gtable, "sample_distances", width = 8, height = 7)
save_figure(heatmap_original$gtable, "top_variable_genes_heatmap", width = 8, height = 8)
if (!is.null(gene_heatmap)) {
  save_figure(gene_heatmap$gtable, "top_DEG_heatmap", width = 8, height = 12)
}

# Wykresy bazowe R zapisujemy na urządzeniu graficznym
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

# -----------------------------------------------------------------------------
# 12.3. Zapis obiektów R, parametrów i wersji oprogramowania ----
# -----------------------------------------------------------------------------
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

# Dodatkowo wersje pakietów używanych przez ::
pkgs <- unique(c(bioc_packages, cran_packages))
write.csv(data.frame(package = pkgs,
                     version = vapply(pkgs, function(x) as.character(packageVersion(x)), character(1))),
          file.path(out_dir, "package_versions.csv"), row.names = FALSE)

sessionInfo()
list.files(out_dir)

# =============================================================================
# CZĘŚĆ II. Scientific Exploration & Discussion ----
# =============================================================================
# Q1: Czy pre-filtering zmienia końcowe wyniki?
# Q2: Jaki wpływ ma model sparowany?
# Q3: Nominalne p-value vs padj.
# Q4: Alpha i independent filtering.
# Q5: Próg FDR 0.05 vs 0.01.
# Q6: Wielkość efektu, shrinkage i formalny test.
# Q7: Wpływ list DEG na interpretację funkcjonalną.
# Q8: Korekcja i próg istotności w g:Profiler.
# Q9: Wpływ tła statystycznego.
# Q10: Stabilność genów i terminów.
# Czy te same dane prowadzą do tych samych wniosków biologicznych?
# Nie zakładamy z góry małego przecięcia.
# =============================================================================

# -----------------------------------------------------------------------------
# 15. Konfiguracja eksperymentów ----
comparison_root <- file.path(out_dir, "scientific_exploration")
dir.create(comparison_root, recursive = TRUE, showWarnings = FALSE)
comparison_dir <- file.path(comparison_root, paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
# Osobny katalog dla każdego uruchomienia: nie mieszamy starych i nowych wyników.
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
run_enrichment_comparisons <- TRUE # FALSE: tylko porównania DEG
run_ranked_comparisons <- TRUE     # FALSE: bez dodatkowych ordered queries
comparison_sources <- c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC")
comparison_organism <- "hsapiens"
gp_threshold <- 0.05

# Wspólny motyw i zapis rycin (angielskie etykiety, formaty do publikacji)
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

# -----------------------------------------------------------------------------
# 16.1. Modele statystyczne ----
# Zachowujemy istniejący dopasowany model z części I.
stopifnot(identical(all.vars(design(dds)), c("cell", "dex")))
stopifnot(identical(rownames(dds), rownames(se)[rowSums(assay(se) >= 10) >= 4]))
comparison_dds_filtered <- dds
# Bez pre-filteringu: odbudowanie obiektu z pełnego se.
comparison_dds_unfiltered <- DESeq(DESeqDataSet(se, design = ~ cell + dex))
# Model uproszczony z tym samym pre-filteringiem.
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

# -----------------------------------------------------------------------------
# 16.2. Tabele wynikowe i niezależne filtrowanie ----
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
# Zapis informacji o progach i liczbie dostępnych testów.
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

# -----------------------------------------------------------------------------
# 17.1. Rejestr wariantów ----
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
# Osiem kombinacji, cztery z nich są już w rejestrze powyżej.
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
comparison_csv(combination_grid, "factorial_design")
comparison_csv(variant_spec, "DEG_variant_specification")

# -----------------------------------------------------------------------------
# 17.2. Wspólna funkcja selekcji i zachowanie wszystkich wyników ----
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
# Kontrola: jeśli parametry części I są takie same, listy muszą się zgadzać.
if (padj_threshold == comparison_fdr && log2FC_threshold == comparison_lfc) {
  stopifnot(setequal(deg_sets$Reference, DEG$gene_id))
}
# Przy zmianie wyłącznie cutoff listy muszą być zagnieżdżone.
stopifnot(all(deg_sets$FDR_001 %in% deg_sets$Reference))
stopifnot(all(deg_sets$LFC_2 %in% deg_sets$Reference))
print(lengths(deg_sets))
# Rozszerzenie Q6: formalny test minimalnej wielkości efektu.
comparison_formal <- results(comparison_models$Filtered, contrast = comparison_contrast,
                             alpha = comparison_alpha, lfcThreshold = comparison_lfc,
                             altHypothesis = "greaterAbs")
formal_ids <- rownames(comparison_formal)[which(comparison_formal$padj < comparison_fdr)]
saveRDS(list(results = comparison_results, variants = variant_tables, formal = comparison_formal),
        file.path(comparison_dir, "DESeq2_comparative_results.rds"))

# -----------------------------------------------------------------------------
# 18.1. Funkcje porównań zbiorów ----
jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) return(NA_real_) # dwa puste zbiory: brak informacji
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
# Funkcja Venna; w razie problemu z pustymi zbiorami raportuje rozłączne regiony.
plot_venn_comparison <- function(sets, title, filename) {
  m <- set_membership(sets, "id")
  pattern <- if (nrow(m)) apply(m[-1], 1, function(x) paste(names(sets)[as.logical(x)], collapse = " + ")) else character(0)
  regions <- as.data.frame(table(region = pattern), stringsAsFactors = FALSE)
  comparison_csv(regions, paste0(filename, "_regions"))
  if (length(sets) < 2) return(invisible(NULL))
  p <- if (nrow(m)) tryCatch(
    ggVennDiagram::ggVennDiagram(sets, label = "count", label_alpha = 0) +
      scale_fill_gradient(low = "white", high = "#6699CC") +
      labs(title = title, subtitle = paste("Shared by all:", length(Reduce(intersect, sets)))) +
      theme(plot.title.position = "plot"),
    error = function(e) NULL) else NULL
  if (is.null(p)) {
    if (!nrow(regions)) regions <- data.frame(region = "All sets empty", Freq = 0)
    p <- ggplot(regions, aes(Freq, region)) + geom_col(fill = "#6699CC") +
      labs(title = title, subtitle = "Exact intersection counts", x = "Count", y = NULL) + comparison_theme
  }
  comparison_save(p, filename)
}
plot_upset_comparison <- function(sets, title, filename) {
  m <- set_membership(sets, "id")
  core_n <- length(Reduce(intersect, sets))
  patterns <- if (nrow(m)) apply(m[-1], 1, function(x) paste(names(sets)[as.logical(x)], collapse = " + ")) else character(0)
  comparison_csv(as.data.frame(table(intersection = patterns)), paste0(filename, "_exact_intersections"))
  if (!nrow(m)) { message(title, ": all sets empty"); return(invisible(NULL)) }
  p <- ComplexUpset::upset(m, intersect = names(sets), n_intersections = 30,
                           width_ratio = 0.2, name = "Set") +
    patchwork::plot_annotation(title = title,
      subtitle = paste("Exact intersections; shared by every set:", core_n))
  comparison_save(p, filename, 13, max(6, length(sets) * 0.45 + 3))
}

# -----------------------------------------------------------------------------
# 18.2. Venny parami i zbiorcze ----
# Każdy wariant pojedynczej zmiany porównujemy z referencją.
pair_variants <- c("No_pre_filter", "Simple_design", "Nominal_p", "No_independent_filter",
                   "Alpha_001", "FDR_001", "LFC_2", "Shrunken_LFC")
for (nm in pair_variants) {
  plot_venn_comparison(deg_sets[c("Reference", nm)], paste("DEG: Reference vs", nm),
                       paste0("DEG_venn_", nm))
}
plot_venn_comparison(list(Reference = deg_sets$Reference, Formal_test = formal_ids),
                     "DEG: post hoc cutoff vs formal effect test", "DEG_venn_formal_test")
# Cztery warianty: trzy konkretne decyzje plus referencja.
plot_venn_comparison(deg_sets[c("Reference", "No_pre_filter", "Alpha_001", "FDR_001")],
                     "DEG: selected analytical decisions", "DEG_venn_four")
factorial_sets <- deg_sets[combination_grid$variant]
plot_upset_comparison(factorial_sets, "DEG: all eight factorial combinations", "DEG_upset_factorial")
plot_upset_comparison(deg_sets, "DEG: all analytical variants", "DEG_upset_all")
plot_similarity(deg_sets, "DEG list similarity (Jaccard)", "DEG_Jaccard")

# -----------------------------------------------------------------------------
# 18.3. Geny wspólne, wrażliwe na parametry i tabela podsumowująca ----
deg_membership <- set_membership(deg_sets)
deg_membership$n_variants <- rowSums(deg_membership[names(deg_sets)])
deg_membership$n_factorial <- rowSums(deg_membership[names(factorial_sets)])
deg_membership$core_all <- deg_membership$n_variants == length(deg_sets)
deg_membership$core_factorial <- deg_membership$n_factorial == length(factorial_sets)
deg_membership$symbol <- res_tab$symbol[match(deg_membership$gene_id, res_tab$gene_id)]
# Rozróżnienie: brak testu, brak selekcji i zmiana kierunku efektu.
deg_direction <- data.frame(gene_id = deg_membership$gene_id)
for (nm in names(variant_tables)) {
  x <- variant_tables[[nm]]
  i <- match(deg_direction$gene_id, x$gene_id)
  deg_direction[[nm]] <- ifelse(is.na(i) | !x$eligible[i], "Not eligible", x$direction[i])
}
comparison_csv(deg_direction, "DEG_direction_by_variant")
# Brak symbolu dla genu poza modelem referencyjnym nie jest brakiem genu.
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

# -----------------------------------------------------------------------------
# 19.1. Listy wejściowe i kontrola tła ----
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

# -----------------------------------------------------------------------------
# 19.2. Funkcja g:Profiler i zachowanie statusu zapytań ----
# Warianty porównawcze nie nadpisują obiektu gost_res z części I.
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
  # Identyczne skuteczne zapytanie z tego uruchomienia wykorzystujemy ponownie.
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
# Tylko porównywalne odpowiedzi; przy zmianie wersji bazy odrzucamy późniejsze wersje.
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

# -----------------------------------------------------------------------------
# 19.3. Analiza wszystkich wariantów DEG, wspólne i własne tło ----
gp_list_runs <- setNames(lapply(names(gp_queries), function(nm) {
  message("Shared background: ", nm)
  gp_run(gp_queries[[nm]], gp_common_background)
}), names(gp_queries))
# Dodatkowy eksperyment: tło dopasowane do każdego wariantu.
# Jeżeli lista i tło są identyczne, nie wysyłamy ponownie tego samego zapytania.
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

# -----------------------------------------------------------------------------
# 20.1. GP1–GP5: korekcja, istotność i tło ----
gp_reference_query <- gp_queries$Reference
gp_reference_bg <- gp_backgrounds$Reference
gp_parameter_runs <- list(
  gSCS = gp_own_runs$Reference,
  FDR = gp_run(gp_reference_query, gp_reference_bg, correction = "fdr"),
  Bonferroni = gp_run(gp_reference_query, gp_reference_bg, correction = "bonferroni"),
  Default_background = gp_run(gp_reference_query, background = NULL)
)
# Próg 0.01 zastosujemy do tej samej tabeli gSCS z GP1–GP3.
# GP6: listy kierunkowe i to samo tło.
ref_tab <- variant_tables$Reference
gp_direction_runs <- list(
  All_DEG = gp_parameter_runs$gSCS,
  Up = gp_run(to_ensembl(ref_tab$gene_id[ref_tab$direction == "Up"]), gp_reference_bg),
  Down = gp_run(to_ensembl(ref_tab$gene_id[ref_tab$direction == "Down"]), gp_reference_bg)
)

# -----------------------------------------------------------------------------
# 20.2. GP7: uporządkowana lista według statystyki Walda ----
rank_reference <- ref_tab[ref_tab$eligible & is.finite(ref_tab$stat), ]
# Nie sortujemy alfabetycznie: kolejność zapytania ma znaczenie.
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

# -----------------------------------------------------------------------------
# 21.1. Zbiory terminów i eksport pełnych tabel ----
gp_sets <- function(runs) {
  good <- gp_usable(runs)
  lapply(runs[good], gp_terms)
}
# CSV z listami zamienionymi na tekst, RDS zachowuje pełne obiekty.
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

# -----------------------------------------------------------------------------
# 21.2. Venny – wpływ listy DEG i wyborów w g:Profiler ----
# Pomijamy niedostępne porównania, ale ich status jest w plikach CSV.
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
# Wpływ tła dla poszczególnych wariantów, przy niezmienionej liście.
for (nm in names(gp_queries)) {
  if (setequal(gp_backgrounds[[nm]], gp_common_background)) next
  rr <- list(Shared_background = gp_list_runs[[nm]], Own_background = gp_own_runs[[nm]])
  ss <- gp_sets(rr)
  gp_venn_if_available(ss, names(rr), paste("Background choice:", nm), paste0("GP_venn_own_bg_", nm))
}

# -----------------------------------------------------------------------------
# 21.3. Zbiorcze przecięcia i macierz podobieństwa terminów ----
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

# -----------------------------------------------------------------------------
# 21.4. Heatmapa stabilności i istotności terminów ----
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
  # Jedno pole na parę termin × wariant.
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

# -----------------------------------------------------------------------------
# 22.1. Tabela końcowa DEG + g:Profiler ----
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
# Porównanie podobieństwa genów i terminów funkcjonalnych.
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
# Parametry, listy i środowisko do ponownego odtworzenia porównań.
saveRDS(list(spec = variant_spec, factorial = combination_grid,
             deg_sets = deg_sets, functional_sets = gp_list_sets,
             gp_parameters = gp_parameter_sets, common_bg = gp_common_background,
             organism = comparison_organism, sources = comparison_sources,
             enrichment_threshold = gp_threshold, run_enrichment = run_enrichment_comparisons,
             run_ranked = run_ranked_comparisons, date = Sys.Date()),
        file.path(comparison_dir, "comparison_parameters_and_sets.rds"))
capture.output(sessionInfo(), file = file.path(comparison_dir, "sessionInfo.txt"))
print(list.files(comparison_dir))

# 22.2. Dyskusja naukowa ----
# Q1–Q2: Która decyzja zmienia listę DEG bardziej: pre-filtering czy model?
# Q3–Q5: Które relacje zbiorów wynikają z definicji, a które z danych?
# Q6: Czy duży LFC oznacza wiarygodny efekt?
# Q7: Czy stabilność funkcjonalna jest większa niż stabilność list DEG?
# Q8–Q9: Czy więcej istotnych terminów oznacza lepszą analizę?
# Q10: Co wymaga niezależnej walidacji?
# Zadanie końcowe: wskaż wniosek stabilny, wrażliwy na decyzje oraz nierozstrzygalny.
