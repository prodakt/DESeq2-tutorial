## RNA-seq fundamentals

This module is a refresher, not a prerequisite laboratory course. The practical analysis starts from gene-level count data and sample metadata.

### From samples to a count matrix

Biological samples → RNA extraction and library preparation → sequencing → read quality assessment → alignment or quantification → gene-level counts → statistical analysis.

A count matrix contains genes in rows and samples in columns. A separate metadata table describes biological conditions, donors and relevant technical covariates.

### Key concepts to review

- Biological versus technical replicates; paired and independent designs.
- Sequencing depth, composition and raw counts versus TPM/FPKM.
- Model coefficients, log2 fold changes, p-values and false discovery rate.
- Confounding, batch effects and limitations of inference.

See the [official resources](https://github.com/prodakt/DESeq2-tutorial/blob/main/resources/references.md) for videos and readings, and the [DESeq2 module](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/deseq2/README.md) for hands-on analysis.
