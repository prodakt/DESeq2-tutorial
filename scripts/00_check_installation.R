# Run before the seminar. Does not perform differential expression or call g:Profiler.
required <- c("BiocManager", "airway", "DESeq2", "SummarizedExperiment", "apeglm",
              "AnnotationDbi", "org.Hs.eg.db", "RColorBrewer", "pheatmap", "ggplot2",
              "dplyr", "ggrepel", "gprofiler2", "svglite", "ggVennDiagram", "ComplexUpset", "patchwork")
ok <- vapply(required, function(p) {
  tryCatch({ loadNamespace(p); TRUE }, error = function(e) {
    message(p, ": ", conditionMessage(e)); FALSE
  })
}, logical(1))
print(data.frame(package = required, available = ok,
                 version = vapply(required, function(p) {
                   if (ok[[p]]) as.character(utils::packageVersion(p)) else NA_character_
                 }, character(1))))
if (!all(ok)) stop("Missing or unloadable packages. Run the installation script first.")
suppressPackageStartupMessages(library(airway))
suppressPackageStartupMessages(library(DESeq2))
data(airway)
cts <- SummarizedExperiment::assay(airway)
meta <- as.data.frame(SummarizedExperiment::colData(airway))
stopifnot(ncol(cts) == 8L, identical(colnames(cts), rownames(meta)),
          all(c("cell", "dex") %in% names(meta)), all(cts >= 0), all(cts == round(cts)))
mm <- model.matrix(~ cell + dex, data = meta)
stopifnot(qr(mm)$rank == ncol(mm))
print(with(meta, table(cell, dex)))
print(sessionInfo())
message("PASS: packages, count data, sample metadata and paired design checked.")
