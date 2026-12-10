# Offline teaching: inspect the documented 2026 run without remote queries.
# Run from repository root. Do not mix these results with a new analysis.
root <- file.path("example-results", "airway")
a <- readRDS(file.path(root, "03-reproducibility", "GP_DEG_variants.rds"))
b <- readRDS(file.path(root, "03-reproducibility", "GP_parameter_results.rds"))
stopifnot(length(a$queries) == 13L, setequal(names(a$queries), names(a$shared)))
terms <- function(run, threshold = 0.05) {
  if (!identical(run$status, "ok")) stop("Archived response is not available.")
  x <- run$result$result
  unique(paste(x$source, x$term_id, sep = "::")[which(x$p_value < threshold)])
}
versions <- unique(vapply(c(a$shared, a$own, b$parameters, b$direction, b$ranked),
                          function(x) as.character(x$result$meta$version), character(1)))
stopifnot(length(versions) == 1L)
genes <- lapply(a$queries, unique)
functional <- lapply(a$shared, terms)
factorial <- c("Reference", "No_pre_filter", "Alpha_001", "FDR_001",
               "U_a01_FDR05", "U_a05_FDR01", "F_a01_FDR01", "U_a01_FDR01")
stopifnot(all(factorial %in% names(genes)))
summary_sets <- function(x, entity, group) {
  data.frame(group = group, entity = entity, n_variants = length(x),
             intersection = length(Reduce(intersect, x)), union = length(Reduce(union, x)))
}
summary <- rbind(summary_sets(genes[factorial], "Genes", "Factorial"),
                 summary_sets(functional[factorial], "Terms", "Factorial"),
                 summary_sets(genes, "Genes", "All"), summary_sets(functional, "Terms", "All"))
stopifnot(all(summary$intersection == c(833,109,182,5)),
          all(summary$union == c(1038,148,1136,158)))
print(summary)
progress <- factorial
steps <- c("Nominal_p", "No_independent_filter", "Simple_design", "Shrunken_LFC", "LFC_2")
trajectory <- rbind(summary_sets(genes[progress], "Genes", "Factorial"),
                    summary_sets(functional[progress], "Terms", "Factorial"))
for (nm in steps) {
  progress <- c(progress, nm)
  trajectory <- rbind(trajectory, summary_sets(genes[progress], "Genes", nm),
                      summary_sets(functional[progress], "Terms", nm))
}
params <- data.frame(variant = names(b$parameters),
                     significant_005 = lengths(lapply(b$parameters, terms)),
                     significant_001 = lengths(lapply(b$parameters, terms, threshold = 0.01)))
print(params)
out <- file.path("results", "airway", "archived_exploration", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(summary, file.path(out, "core_summary.csv"), row.names = FALSE)
write.csv(trajectory, file.path(out, "core_progression.csv"), row.names = FALSE)
write.csv(params, file.path(out, "parameter_summary.csv"), row.names = FALSE)
writeLines(versions, file.path(out, "database_version.txt"))
writeLines(sort(Reduce(intersect, genes)), file.path(out, "core_genes.txt"))
writeLines(sort(Reduce(intersect, functional)), file.path(out, "core_terms.txt"))
pdf(file.path(out, "core_progression.pdf"), width = 10, height = 7)
par(mfrow = c(2, 1), mar = c(8, 4, 2, 1))
for (entity in c("Genes", "Terms")) {
  t <- trajectory[trajectory$entity == entity, ]
  barplot(t$intersection, names.arg = t$group, las = 2, col = "steelblue", ylab = "Intersection", main = entity)
}
dev.off()
message("Archived results only: ", out)
