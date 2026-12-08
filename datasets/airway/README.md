## airway dataset

The `airway` Bioconductor package contains gene-level RNA-seq counts from human airway smooth muscle cells exposed to dexamethasone or left untreated. Four cell lines are represented in both conditions (eight samples). The donor/cell-line factor is included in the paired design.

- [Bioconductor package](https://bioconductor.org/packages/airway)
- [Original study: Himes et al. (2014)](https://doi.org/10.1371/journal.pone.0099625)
- [Official rnaseqGene workflow](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html)

### Obtain the data

Install the packages using [software preparation](https://github.com/prodakt/DESeq2-tutorial/blob/main/resources/software.md). Run [01_prepare_airway.R](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/01_prepare_airway.R) from the repository root to generate `datasets/airway/generated/counts.tsv`, `sample_metadata.tsv` and `sessionInfo.txt`. These files are not included in the scaffold; they are generated from the installed package. The main analysis script can also load the same data directly.

Before teaching, verify the installed package version, sample table and final choice of dataset. No raw FASTQ processing is required for the planned seminar.
