# g:Profiler example; requires internet and output from 02_deseq2_airway.R.
library(gprofiler2)
out <- "results/airway"
bg <- readLines(file.path(out, "background.txt"))
stopifnot(length(bg) > 0)
for (direction in c("upregulated", "downregulated")) {
  genes <- readLines(file.path(out, paste0(direction, ".txt")))
  if (!length(genes)) { message("Empty gene list: ", direction); next }
  stopifnot(all(genes %in% bg))
  g <- gost(query = genes, organism = "hsapiens", ordered_query = FALSE,
            significant = FALSE, correction_method = "g_SCS", user_threshold = 0.05,
            domain_scope = "custom", custom_bg = bg,
            sources = c("GO:BP", "GO:MF", "GO:CC", "REAC", "KEGG"))
  if (is.null(g)) { message("No returned results: ", direction); next }
  saveRDS(g, file.path(out, paste0("gprofiler_", direction, ".rds")))
  if (!is.null(g$result) && nrow(g$result)) {
    tab <- g$result
    # CSV-friendly representation; preserve original nested columns in RDS.
    for (nm in names(tab)[vapply(tab, is.list, logical(1))]) {
      tab[[nm]] <- vapply(tab[[nm]], function(x) paste(x, collapse = ";"), character(1))
    }
    write.csv(tab, file.path(out, paste0("gprofiler_", direction, ".csv")), row.names = FALSE)
  }
  writeLines(capture.output(str(g$meta)), file.path(out, paste0("gprofiler_", direction, "_metadata.txt")))
}
writeLines(capture.output(sessionInfo()), file.path(out, "gprofiler_sessionInfo.txt"))
