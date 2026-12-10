# Export the original, unfiltered gene counts and metadata from Bioconductor.
# Run from repository root. This is not a FASTQ quantification workflow.
if (!requireNamespace("airway", quietly = TRUE)) stop("Install airway first.")
if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) stop("Install SummarizedExperiment first.")
data("airway", package = "airway")
cts <- SummarizedExperiment::assay(airway)
meta <- as.data.frame(SummarizedExperiment::colData(airway))
stopifnot(ncol(cts) == 8L, identical(colnames(cts), rownames(meta)),
          !anyDuplicated(rownames(cts)), !anyDuplicated(colnames(cts)),
          all(is.finite(cts)), all(cts >= 0), all(cts == floor(cts)),
          all(table(meta$cell, meta$dex) == 1L))
out <- file.path("datasets", "airway")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.table(data.frame(gene_id = rownames(cts), cts, check.names = FALSE),
            file.path(out, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(sample_id = rownames(meta), meta, check.names = FALSE),
            file.path(out, "coldata.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
writeLines(c(paste("airway version:", packageVersion("airway")),
             paste("Dimensions:", nrow(cts), "genes x", ncol(cts), "samples"),
             "Source: Himes et al. (2014), GSE52778; Bioconductor airway"),
           file.path(out, "data_provenance.txt"))
message("Exported original package data to ", out)
