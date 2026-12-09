## Before the seminar


::: {.seminar-checklist}

### What to bring

- Your laptop and charger, with R and RStudio (or another suitable R IDE) installed.
- Local copies of the teaching scripts and any required data.
- Basic familiarity with R objects, scripts and data frames.
- Internet access for the online functional enrichment service.

:::

### Before arriving

1. Follow the [software installation guide](https://github.com/prodakt/DESeq2-tutorial/blob/main/resources/software.md). Run the installation and readiness-check scripts and resolve errors before the seminar.
2. Review the [official rnaseqGene workflow](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html): focus on the experiment, count-based analysis, exploratory analysis and differential expression sections.
3. Skim the corresponding [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html), focusing on experimental design, results, log2 fold changes and multiple testing.
4. Familiarize yourself with the [g:Profiler web interface](https://biit.cs.ut.ee/gprofiler/gost).
5. Review the [scientific questions](https://prodakt.github.io/DESeq2-tutorial/pages/sapienza-2026.html#scientific-questions) on the seminar page (Q1–Q10). Think of one analytical decision that might change the final biological interpretation.

Download the [repository ZIP](https://github.com/prodakt/DESeq2-tutorial/archive/refs/heads/main.zip) and extract it, or clone the repository. Open R with the extracted repository as your working directory. Open `tutorials/airway/airway.R` in RStudio. The working version is currently in Polish; plot labels and result tables are in English. Once installed, the airway package provides the count data locally. No FASTQ files or prior analysis are required.

### Optional refresher

For participants who want to revisit RNA-seq laboratory methods, Illumina sequencing or statistical concepts, see the [official reference collection](https://github.com/prodakt/DESeq2-tutorial/blob/main/resources/references.md). The seminar assumes prior knowledge of RNA-seq fundamentals.

