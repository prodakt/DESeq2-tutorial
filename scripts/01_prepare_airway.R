# Export the original packaged count data and metadata. Run from repository root.
# Teaching draft; validate before distribution.
suppressPackageStartupMessages(library(airway))
data(airway)
cts <- SummarizedExperiment::assay(airway)
meta <- as.data.frame(SummarizedExperiment::colData(airway))
stopifnot(identical(colnames(cts), rownames(meta)), !anyDuplicated(rownames(cts)),
          all(cts >= 0), all(cts == round(cts)))
out <- "datasets/airway/generated"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.table(data.frame(gene_id = rownames(cts), cts, check.names = FALSE),
            file.path(out, "counts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(sample_id = rownames(meta), meta, check.names = FALSE),
            file.path(out, "sample_metadata.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("Exported airway count data and metadata to ", out)
