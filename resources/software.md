## Software preparation

### Required for the initial airway teaching route

Install a current mutually compatible R and Bioconductor release. Install R first, then an IDE such as RStudio Desktop.

- [R (CRAN)](https://cran.r-project.org/)
- [RStudio Desktop](https://posit.co/download/rstudio-desktop/)
- [Bioconductor installation and compatibility](https://bioconductor.org/install/)

Required packages for the starter analysis: `DESeq2`, `airway`, `ggplot2`, `pheatmap`, `gprofiler2`. Bioconductor dependencies are installed automatically. `gprofiler2` requires internet access when querying the service; the web interface is an alternative.

Download [00_install_packages.R](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/00_install_packages.R) and [00_check_installation.R](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/00_check_installation.R). Run the installation script once, then the readiness check. The check loads packages and verifies the airway data and a full-rank paired design, without running a full analysis.

```r
source("scripts/00_install_packages.R")
source("scripts/00_check_installation.R")
```

Run these commands from the repository root if you downloaded the whole repository. If running a downloaded script in RStudio, open the file and click **Source** instead. Resolve any errors before attending. Save your `sessionInfo()` for troubleshooting.

Quarto is only needed by those editing the course website, not by seminar participants. If you want to execute additional sections of the full official rnaseqGene workflow, consult its own dependencies; the above set is for the initial guided route, not every example in the external vignette.
