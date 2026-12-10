# Optional, pre-specified ordered-query sensitivity experiment.
# Default: prepare the queries only. Set TRUE to make NEW requests.
# These results must not be mixed with the archived 2026 responses.
run_live <- FALSE
root <- file.path("example-results", "airway", "01-workshop")
t <- read.csv(file.path(root, "tables", "DESeq2_all_results.csv"))
bg <- unique(readLines(file.path(root, "gene-lists", "background_ensembl.txt")))
t <- t[is.finite(t$stat) & !is.na(t$padj) & t$gene_id %in% bg, ]
stopifnot(!anyDuplicated(t$gene_id), nrow(t) > 0)
pos <- t[order(-t$stat, t$gene_id), ]; neg <- t[order(t$stat, t$gene_id), ]
queries <- list(Positive_full = pos$gene_id, Negative_full = neg$gene_id,
                Positive_only = pos$gene_id[pos$stat > 0], Negative_only = neg$gene_id[neg$stat < 0])
for (n in c(500, 1000, 2000)) {
  queries[[paste0("Positive_top_", n)]] <- head(pos$gene_id, n)
  queries[[paste0("Negative_top_", n)]] <- head(neg$gene_id, n)
}
out <- file.path("results", "airway", "ordered_sensitivity", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (nm in names(queries)) writeLines(queries[[nm]], file.path(out, paste0(nm, ".txt")))
write.csv(data.frame(variant = names(queries), submitted_genes = lengths(queries)),
          file.path(out, "query_plan.csv"), row.names = FALSE)
writeLines(c("Full lists: all eligible genes, ranked by signed Wald statistic (ties by gene ID).",
             "Directional lists: only positive or negative Wald statistics.",
             "Top-N lists: prefixes of the full rankings, not optimized for significance.",
             paste("Submitted custom background:", length(bg)),
             "New queries, if enabled, use the currently available g:Profiler database."),
           file.path(out, "plan.txt"))
if (run_live) {
  stopifnot(requireNamespace("gprofiler2", quietly = TRUE))
  results <- lapply(queries, function(q) {
    if (!length(q)) return(list(status = "empty_input", result = NULL))
    z <- tryCatch(gprofiler2::gost(query = q, organism = "hsapiens", ordered_query = TRUE,
                  significant = FALSE, user_threshold = 0.05, correction_method = "g_SCS",
                  domain_scope = "custom_annotated", custom_bg = bg,
                  sources = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC")), error = identity)
    if (inherits(z, "error")) return(list(status = "error", detail = conditionMessage(z), result = NULL))
    if (is.null(z) || is.null(z$result)) return(list(status = "no_response", result = z))
    list(status = "ok", result = z)
  })
  saveRDS(results, file.path(out, "new_ordered_query_results.rds"))
  status <- do.call(rbind, lapply(names(results), function(nm) {
    x <- results[[nm]]; ok <- identical(x$status, "ok")
    p <- if (ok) x$result$result$p_value else numeric()
    v <- if (ok) x$result$meta$version else NA_character_
    data.frame(variant = nm, status = x$status, submitted_genes = length(queries[[nm]]),
               returned_terms = if (ok) length(p) else NA_integer_,
               significant = if (ok) sum(p < 0.05, na.rm = TRUE) else NA_integer_,
               min_adjusted_p = if (any(is.finite(p))) min(p[is.finite(p)]) else NA_real_,
               database_version = if (length(v)) paste(v, collapse = ";") else NA_character_)
  }))
  write.csv(status, file.path(out, "new_query_status.csv"), row.names = FALSE)
  capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
} else message("Query plan saved. No online requests performed.")
