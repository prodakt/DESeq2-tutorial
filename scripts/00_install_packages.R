# Install the packages used by the initial airway teaching route.
cran <- c("BiocManager", "ggplot2", "pheatmap", "gprofiler2")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
bioc <- c("DESeq2", "airway")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
required <- c(bioc, cran)
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
message("Required packages are installed. Run 00_check_installation.R next.")
