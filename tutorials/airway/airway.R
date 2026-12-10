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
# 2. DO THIS BEFORE THE SEMINAR — instalacja pakietów ----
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
stopifnot(all(vapply(c(bioc_packages, cran_packages), requireNamespace,
                     logical(1), quietly = TRUE)))

# -----------------------------------------------------------------------------
# 2. DO THIS BEFORE THE SEMINAR — sprawdzenie środowiska ----
# -----------------------------------------------------------------------------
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

# Eksport pełnej macierzy przed filtrowaniem – do udostępnienia na GitHub.
# FALSE: zachowaj wcześniej pobrane, istniejące pliki.
export_input_files <- TRUE
input_dir <- file.path("datasets", "airway")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
if (export_input_files) {
  write.table(data.frame(gene_id = rownames(cts), cts, check.names = FALSE),
              file.path(input_dir, "counts.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
}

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

# Eksport metadanych z jawnym identyfikatorem próbki.
if (export_input_files) {
  write.table(data.frame(sample_id = rownames(coldata), coldata, check.names = FALSE),
              file.path(input_dir, "coldata.tsv"), sep = "\t",
              quote = TRUE, row.names = FALSE)
  writeLines(c(paste("airway version:", packageVersion("airway")),
               paste("Dimensions:", nrow(cts), "genes x", ncol(cts), "samples"),
               "Source: Himes et al. (2014), GSE52778; Bioconductor airway"),
             file.path(input_dir, "data_provenance.txt"))
}

# -----------------------------------------------------------------------------
# 3.4. Informacje genomowe ----
# -----------------------------------------------------------------------------
# Zobacz, jak zapisano regiony genomowe genów
head(rowRanges(se), 3)
head(rowData(se))

# -----------------------------------------------------------------------------
# 3.5. Klasyczne wczytanie danych z dwóch plików (alternatywa) ----
# -----------------------------------------------------------------------------
# Klasyczny import: identyfikatory w pierwszej kolumnie obu plików.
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
# Obiekt alternatywny: można użyć go zamiast obiektu z pakietu w 4.1.
dds_from_files <- DESeqDataSetFromMatrix(countData = cts_file,
                                       colData = coldata_file,
                                       design = ~ cell + dex)
print(dds_from_files)
# TRUE: w 4.1 użyj danych z plików; FALSE: zachowaj informacje genomowe z pakietu.
use_count_files <- FALSE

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
dds <- if (use_count_files) dds_from_files else DESeqDataSet(se, design = ~ cell + dex)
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
# blind = TRUE: pomija design przy estymacji trendu dyspersji; FALSE: uwzględnia design. VST nie usuwa efektów cell/dex i nie służy do testów DEG.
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
# 6.4.1. Fold change a log2 fold change ----
# -----------------------------------------------------------------------------
# FC = 2^LFC, FC = 1 oznacza brak zmiany; log2 daje symetryczne dodatnie i ujemne efekty.
# Rysunek dydaktyczny: te same zmiany na skali liniowej i log2.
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

# -----------------------------------------------------------------------------
# 6.4.2. Test Walda – efekt w stosunku do jego niepewności ----
# -----------------------------------------------------------------------------
# Wald: z = LFC / SE, dwustronne p = 2*pnorm(-abs(z)). Test dotyczy zerowego efektu.
wald_example <- data.frame(log2FC = c(1, 1, -1), SE = c(0.2, 1, 0.2))
wald_example$z <- with(wald_example, log2FC / SE)
wald_example$pvalue <- 2 * pnorm(-abs(wald_example$z))
print(wald_example)
# Weryfikacja na rzeczywistych wynikach, przed shrinkage.
wald_check <- data.frame(gene_id = rownames(res), LFC = res$log2FoldChange,
                         SE = res$lfcSE, stat = res$stat, pvalue = res$pvalue)
wald_check$z_calculated <- with(wald_check, LFC / SE)
wald_check$p_calculated <- 2 * pnorm(-abs(wald_check$z_calculated))
print(head(wald_check[order(wald_check$pvalue), ], 6))

# -----------------------------------------------------------------------------
# 6.4.3. Korekta Benjamini–Hochberg (BH) ----
# -----------------------------------------------------------------------------
# BH: sortowanie p, m*p/ranga, minimum bieżące od końca i ograniczenie do 1. Brak padj wymaga diagnostyki, nie zmiany testu na bardziej korzystny.
bh_example <- data.frame(p = c(0.001, 0.01, 0.025, 0.04, 0.20))
bh_example$rank <- seq_len(nrow(bh_example))
bh_example$raw_BH <- with(bh_example, nrow(bh_example) * p / rank)
bh_example$BH_manual <- pmin(1, rev(cummin(rev(bh_example$raw_BH))))
bh_example$BH_R <- p.adjust(bh_example$p, method = "BH")
bh_example$Holm <- p.adjust(bh_example$p, method = "holm")
bh_example$Bonferroni <- p.adjust(bh_example$p, method = "bonferroni")
print(bh_example)
stopifnot(isTRUE(all.equal(bh_example$BH_manual, bh_example$BH_R)))
# Bez independent filtering: BH na dostępnych nominalnych p.
res_bh_all <- results(dds, contrast = c("dex", "trt", "untrt"),
                      alpha = padj_threshold, independentFiltering = FALSE)
bh_ok <- is.finite(res_bh_all$pvalue)
print(all.equal(unname(res_bh_all$padj[bh_ok]),
                unname(p.adjust(res_bh_all$pvalue, "BH")[bh_ok])))

# - Jak zmieni się wartość p przy tym samym LFC i dwukrotnie większym SE?
# - Dlaczego korekta zależy od liczby i rozkładu wszystkich testów?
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
# Porównuj długości list wybranych gene_id, nie liczbę wierszy całych tabel. Formalny test dotyczy |LFC| > próg.
res_threshold <- results(dds, contrast = c("dex", "trt", "untrt"),
                         alpha = padj_threshold,
                         lfcThreshold = log2FC_threshold,
                         altHypothesis = "greaterAbs")
summary(res_threshold)
cat("DEG w formalnym teście progu efektu:",
    sum(res_threshold$padj < padj_threshold, na.rm = TRUE), "\n")

# -----------------------------------------------------------------------------
# 7.4. Formalne testowanie minimalnej wielkości efektu (rozszerzenie) (fragment 2) ----
# -----------------------------------------------------------------------------
# Porównuj długości list wybranych gene_id, nie liczbę wierszy całych tabel. Formalny test dotyczy |LFC| > próg.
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
# Venn oparty na oryginalnych gene_id, także w 18.2.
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

# - Ile genów jest wspólnych, a ile pojawia się wyłącznie w jednym podejściu?
# - Czy formalny test powinien dać mniej DEG? Sprawdź dane, nie zakładaj relacji zbiorów (independent filtering i korekta mogą się różnić).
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

# - Które geny zmieniają położenie po shrinkage i dlaczego?
# - Czy zmniejszenie |LFC| oznacza zmianę nominalnej istotności testu Walda?
# -----------------------------------------------------------------------------
# 9.2.1. Standardowy MA Plot – przed i po shrinkage ----
# -----------------------------------------------------------------------------
# Wald: niekurczony LFC; apeglm: stabilizuje oszacowanie efektu, nie zmienia p-value testu Walda.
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

# -----------------------------------------------------------------------------
# 9.2.2. Własny MA Plot – cztery kategorie genów (fragment 2) ----
# -----------------------------------------------------------------------------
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
# Dwa PCA z tego samego zestawu genów – izolujemy wpływ transformacji.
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
# Paired ~ cell + dex uwzględnia dawcę, simple ~ dex go pomija. Przekątna: równe efekty lub SE. Kolor: klasyfikacja DEG w obu modelach.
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
# Kolory informują o identyfikacji DEG w obu modelach.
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

# - Czy zmieniają się głównie oszacowania LFC, czy precyzja ich oszacowania?
# - Dlaczego poprawny model wybieramy na podstawie projektu eksperymentu, a nie liczby DEG?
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

# - Dlaczego nie normalizujemy zliczeń do TPM przed uruchomieniem DESeq2?
# - Co oznacza współczynnik `dex_trt_vs_untrt` i dlaczego uwzględniamy `cell`?
# - Czy widoczna separacja próbek na PCA dowodzi istotności różnicowej ekspresji?
# - Dlaczego gen może mieć niewielkie `pvalue`, ale brak `padj`?
# - Czym różnią się wyniki selekcji `padj` + LFC i formalnego testu `lfcThreshold`?
# - Jak zmienia się MA Plot po zastosowaniu `apeglm`?
# - Dlaczego w analizie ORA ważne jest tło i czy wszystkie geny genomu są właściwym tłem?
# - Czy nadreprezentacja genów szlaku oznacza, że szlak jest aktywowany? Jakich dodatkowych danych potrzebowalibyśmy, aby to wykazać?
# - Czy zmiana ilości RNA genu pozwala wnioskować o zmianach ilości białka lub splicingu?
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

# - [Gene Expression Omnibus: GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778).
# Q1 — Czy usuwanie genów o niskiej ekspresji zmienia końcowe wyniki? — 16–18
# Q2 — Jak uwzględnienie zmienności biologicznej wpływa na identyfikację DEG? — 11.1, 16–18
# Q3 — Jakie są konsekwencje stosowania nominalnego p-value zamiast adjusted p-value? — 17–18
# Q4 — Jak `alpha` i independent filtering wpływają na wyniki? — 16–18
# Q5 — Jak zmiana progu FDR z 0.05 na 0.01 wpływa na listę DEG? — 17–18
# Q6 — Jak próg LFC, shrinkage i formalny test minimalnego efektu wpływają na selekcję? — 7.4, 17–18
# Q7 — Czy odmienne listy DEG prowadzą do podobnych wniosków funkcjonalnych? — 19, 21
# Q8 — Jak metoda korekcji i próg istotności w g:Profiler wpływają na wzbogacenie? — 20–21
# Q9 — Jak wybór tła statystycznego wpływa na zidentyfikowane procesy? — 19–21
# Q10 — Które geny i terminy pozostają stabilne przy zmianie parametrów? — 18, 21–22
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
# F/U: z/bez pre-filteringu; a05/a01: alpha; Simple: ~dex; No_IF: bez independent filtering. Są to pełne tabele, nie listy DEG.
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
filter_plot_data <- rbind(data.frame(result = filter_diagnostics$result, type = "Input genes", n = filter_diagnostics$input_genes),
                          data.frame(result = filter_diagnostics$result, type = "Available p", n = filter_diagnostics$available_pvalue),
                          data.frame(result = filter_diagnostics$result, type = "Available padj", n = filter_diagnostics$available_padj))
filter_plot <- ggplot(filter_plot_data, aes(result, n, fill = type)) +
  geom_col(position = "dodge") + labs(title = "Impact of filtering on test availability", x = NULL, y = "Genes", fill = NULL) + comparison_theme
comparison_save(filter_plot, "DESeq2_filter_counts", 10, 5)

# - Który wariant daje najwięcej genów z dostępnym padj?
# - Czy brak pre-filteringu oznacza, że wszystkie geny mają obliczone p-value?
# - Co zmienia się między F_a05 i F_a01, a co pozostaje identyczne?
# -----------------------------------------------------------------------------
# variant_spec: rejestr reguł selekcji; 8 kombinacji + 5 dodatkowych wariantów. alpha i cutoff padj są niezależne.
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
print(variant_spec)
comparison_csv(combination_grid, "factorial_design")
comparison_csv(variant_spec, "DEG_variant_specification")

# -----------------------------------------------------------------------------
# eligible: dostępne kryteria; selected: oba progi spełnione; deg_sets: wybrane gene_id. Up/Down wg znaku efektu.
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
# Rozszerzenie Q6: formalny test minimalnej wielkości efektu.
comparison_formal <- results(comparison_models$Filtered, contrast = comparison_contrast,
                             alpha = comparison_alpha, lfcThreshold = comparison_lfc,
                             altHypothesis = "greaterAbs")
formal_ids <- rownames(comparison_formal)[which(comparison_formal$padj < comparison_fdr)]
saveRDS(list(results = comparison_results, variants = variant_tables, formal = comparison_formal),
        file.path(comparison_dir, "DESeq2_comparative_results.rds"))

# - Która decyzja zmienia liczbę genów najsilniej? Czy zmienia proporcję Up/Down?
# - Czy dwie równie liczne listy muszą zawierać te same geny? Odpowiedź sprawdzimy w 18.
# - Dlaczego nominalne p-value nie powinno być głównym kryterium w analizie tysięcy genów?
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
  # Krótkie etykiety A–D na diagramie, pełne nazwy i liczebności pod nim.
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
    ggplot2::ggplotGrob(p0) # sprawdzenie budowy, zanim rozpocznie się eksport
    p0
  }, error = function(e) {message(conditionMessage(e)); NULL}) else NULL
  if (is.null(p)) {
    if (!nrow(regions)) regions <- data.frame(region = "All sets empty", Freq = 0)
    p <- ggplot(regions, aes(Freq, region)) + geom_col(fill = "#6699CC") +
      labs(title = title, subtitle = "Exact intersection counts", x = "Count", y = NULL) + comparison_theme
  }
  comparison_save(p, filename, 10, if (length(sets) > 2) 8 else 7)
}
# UpSet w base R – brak zależności od ComplexUpset i patchwork.
# Rozłączne przecięcia kodujemy jako wzory 0/1 i liczymy tylko raz.
plot_upset_comparison <- function(sets, title, filename) {
  if (length(sets) < 2) return(invisible(NULL))
  m <- set_membership(sets, "id")
  k <- length(sets)
  core_n <- length(Reduce(intersect, sets))
  bits <- if (nrow(m)) apply(m[-1], 1, function(x) paste(as.integer(x), collapse = "")) else character(0)
  freq <- sort(table(bits), decreasing = TRUE)
  patterns <- names(freq)
  all_bits <- paste(rep("1", k), collapse = "")
  # Osobny wiersz dla pełnego przecięcia nawet gdy zero.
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
  # Eksport bez ggplot/patchwork. Każde urządzenie jest zamykane także przy błędzie.
  w <- max(13, length(n) * .34 + 5); h <- max(6, k * .36 + 3.5)
  for (ext in c("pdf", "svg", "png")) {
    path <- file.path(comparison_dir, paste0(filename, ".", ext))
    if (ext == "pdf") grDevices::pdf(path, width = w, height = h)
    if (ext == "svg") svglite::svglite(path, width = w, height = h)
    if (ext == "png") grDevices::png(path, width = w, height = h, units = "in", res = 600)
    tryCatch(draw_upset(), finally = grDevices::dev.off())
  }
  # RStudio może mieć za mały panel Plots; eksport pozostaje dostępny.
  tryCatch(draw_upset(), error = function(e) message("Open exported UpSet PDF: ", conditionMessage(e)))
  invisible(exact)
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

# - Czy wszystkie różnice wynikają z liczby dostępnych testów?
# - Czy zmiana projektu daje większy efekt niż zmiana cutoff?
# - Dlaczego `FDR_001` musi być podzbiorem referencji, ale `Alpha_001` nie musi?
# - Czy geny wybrane we wszystkich wariantach mają większe efekty?
# - Czy zmiana znaku LFC przy alternatywnym modelu jest widoczna?
# - Czy formalny test efektu i post hoc filtr odpowiadają na to samo pytanie?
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
# Porównaj liczbę terminów i Jaccard przy wspólnym/własnym tle. NA nie jest zerem.
# 19.4. Funkcja tabeli i wykresów do dalszych eksperymentów ----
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
# Bezpośrednie porównanie tła przy tej samej liście genów.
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
# Jaccard wszystkich terminów w odniesieniu do referencji, osobno dla obu rodzajów tła.
section19_j <- section19_summary[section19_summary$source == "ALL" & is.finite(section19_summary$Jaccard), ]
if (nrow(section19_j)) {
  p19 <- ggplot(section19_j, aes(variant, Jaccard, color = background)) +
    geom_point(size = 3, position = position_dodge(width = .5)) + coord_flip() +
    scale_y_continuous(limits = c(0, 1)) + labs(title = "Functional similarity to reference",
      x = NULL, y = "Jaccard", color = "Background") + comparison_theme
  comparison_save(p19, "GP_section19_Jaccard", 9, 7)
}

# - Czy wzrost liczby DEG powoduje wzrost liczby terminów GO, KEGG i Reactome?
# - Które listy mają podobną liczbę terminów, lecz mały Jaccard? Odczytaj terminy w 21.
# - Czy przy wspólnym tle zmiana listy genów wpływa na wyniki bardziej niż zmiana tła dla tej samej listy?
# - Które odpowiedzi są niedostępne i dlaczego nie wolno traktować ich jako zera?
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
# Jedna lista, różne korekty, progi i tło; oddzielnie listy kierunkowe i ordered query.
# 20.3. Tabele i wykresy podsumowujące ----
section20_params <- gp_summary_by_source(gp_parameter_runs, "gSCS")
section20_strict <- gp_summary_by_source(gp_parameter_runs["gSCS"], "gSCS", threshold = 0.01)
section20_strict$variant <- "gSCS_0.01"
# Jaccard względem gSCS przy 0.05, a nie względem samej listy 0.01.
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

# - Ile terminów pozostaje po zmianie g:SCS na FDR lub Bonferroni? Czy różnią się źródła?
# - Czy termin istotny przy g:SCS 0.05 pozostanie istotny przy 0.01? A przy innej korekcie?
# - Czy użycie całego adnotowanego genomu zamiast tła eksperymentalnego jest uzasadnione?
# - Czy wnioski dla Up i Down są takie same? Dlaczego ORA i ordered query nie odpowiadają na to samo pytanie?
# - Które procesy są stabilne mimo zmiany metody? Zidentyfikuj je w 21.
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


# 22.2. Pytania końcowe ----
# - **Q1–Q2:** Która decyzja zmienia listę DEG bardziej – usuwanie nisko eksprymowanych genów czy uproszczenie modelu? Jak odróżnić efekt biologiczny od zmienności między dawcami?
# - **Q3–Q5:** Dlaczego nominalne p-value nie wystarcza do kontroli FDR? Czy zmiana `alpha` działa tak samo jak zmiana końcowego cutoff? Które relacje zbiorów wynikają matematycznie z definicji, a które wynikają z danych?
# - **Q6:** Czy duże oszacowanie LFC oznacza wiarygodny efekt? Czy shrinkage i formalny test efektu powinny dawać taką samą listę?
# - **Q7:** Czy niewielka zmiana listy genów może doprowadzić do dużej zmiany listy terminów? Czy podobieństwo funkcjonalne może być większe niż podobieństwo list DEG?
# - **Q8–Q9:** Jak zmieniają się wyniki po zastosowaniu innej korekcji lub innego tła? Czy większa liczba terminów oznacza lepszą analizę? Jak uzasadnić wybór tła dla własnych danych?
# - **Q10:** Czy geny i procesy wspólne wszystkim wariantom są najlepszymi kandydatami do dalszej walidacji? Co z genami wrażliwymi na parametry? Jakie dane niezależne, np. RT-qPCR, byłyby potrzebne do potwierdzenia wniosków?
