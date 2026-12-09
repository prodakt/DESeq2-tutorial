# Install packages for both airway sessions (workshop and scientific exploration).
cran <- c("BiocManager", "RColorBrewer", "pheatmap", "ggplot2", "dplyr",
          "ggrepel", "gprofiler2", "svglite", "ggVennDiagram", "ComplexUpset", "patchwork")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
bioc <- c("airway", "DESeq2", "SummarizedExperiment", "apeglm", "AnnotationDbi", "org.Hs.eg.db")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
required <- c(bioc, cran)
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
message("Required packages are installed. Run 00_check_installation.R next.")
