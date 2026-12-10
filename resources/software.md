## Software preparation

### Required for the airway workshop and scientific exploration

Install a current mutually compatible R and Bioconductor release. Install R first, then an IDE such as RStudio Desktop.

- [R (CRAN)](https://cran.r-project.org/)
- [RStudio Desktop](https://posit.co/download/rstudio-desktop/)
- [Bioconductor installation and compatibility](https://bioconductor.org/install/)

Both sessions use `airway`, `DESeq2`, `SummarizedExperiment`, `apeglm`, `AnnotationDbi`, `org.Hs.eg.db`, `RColorBrewer`, `pheatmap`, `ggplot2`, `dplyr`, `ggrepel`, `gprofiler2` and `svglite`. The comparative module additionally uses `ggVennDiagram` and base R graphics for UpSet plots. ComplexUpset and patchwork are no longer required. The installation script installs missing packages and their dependencies. `gprofiler2` requires internet access when querying the service; the web interface is an alternative for manual enrichment analysis.

Download [00_install_packages.R](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/00_install_packages.R) and [00_check_installation.R](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/00_check_installation.R). Run the installation script once, then the readiness check. The check loads packages and verifies the airway data and a full-rank paired design, without running a full analysis.

```r
source("scripts/00_install_packages.R")
source("scripts/00_check_installation.R")
```

Run these commands from the repository root if you downloaded the whole repository. If running a downloaded script in RStudio, open the file and click **Source** instead. Resolve any errors before attending. Save your `sessionInfo()` for troubleshooting.

Quarto is only needed by those editing the course website, not by seminar participants. If you want to execute additional sections of the full official rnaseqGene workflow, consult its own dependencies; the above set is for both sessions of the airway tutorial, not every example in the external vignette.
