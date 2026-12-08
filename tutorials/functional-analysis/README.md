## Functional enrichment analysis with g:Profiler

Functional enrichment connects a selected gene list with existing biological annotations. It is not proof of pathway activation or causation.

### Web interface

1. Open [g:Profiler g:GOSt](https://biit.cs.ut.ee/gprofiler/gost).
2. Select the appropriate organism (human for airway).
3. Paste an Ensembl gene list from the DESeq2 results, and provide the explicitly defined background of eligible genes.
4. Select annotation sources and multiple-testing correction, run the analysis and export the result table.
5. Consider analyzing up- and down-regulated genes separately. Record the selected options and database version.

### R interface

The [gprofiler2 R package](https://cran.r-project.org/package=gprofiler2) allows the same process to be scripted. The [starter script](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/04_functional_analysis.R) uses a custom universe consisting of genes eligible for the selected adjusted-p-value rule and records the query metadata. Alternative background definitions may be appropriate and should be justified. Network access is required.

### Discussion

How does the background affect enrichment? What changes if the gene selection threshold changes? Why do related GO terms recur? What is the distinction between over-representation and directional pathway activity?

Reference: [g:Profiler documentation](https://biit.cs.ut.ee/gprofiler/page/docs).
