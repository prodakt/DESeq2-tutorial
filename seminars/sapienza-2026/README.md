**Practical Introduction to RNA-Seq Differential Gene Expression and Functional Analysis with DESeq2**

Participants are expected to be familiar with the principles of RNA-seq experiments. The seminar starts from gene-level counts rather than sequencing or read mapping. The human `airway` dataset provides four paired cell lines exposed to dexamethasone or control conditions.

::: {.research-theme}
## Research theme {#research-theme}

**The impact of bioinformatic decisions on analytical results and biological conclusions**

Bioinformatic analysis is not merely a sequence of computational procedures. Every analytical decision — from data filtering and statistical modelling to significance thresholds and functional enrichment — may influence the final results and their biological interpretation.

**How robust are our biological conclusions to changes in bioinformatic analysis parameters?**

In the biological experiment, we investigate the transcriptional response to dexamethasone. In the bioinformatic experiment, we investigate how analytical choices shape the results obtained from the same data. The aim is to evaluate robustness, not to choose parameters that produce a desired result.
:::

Teaching and discussion will be in Italian. The full tutorial, R script, plot labels, result tables and seminar programme are available in English.

## Two complementary sessions

::: {.seminar-session-grid}
::: {.seminar-session .session-workshop}
### Session 1 — Practical Workshop (2 h)

**From raw counts to publication-ready results**

A guided, hands-on workflow based on the official Bioconductor materials and the human airway dataset.

- Inspect counts, metadata and paired experimental design.
- Perform quality assessment, normalization and differential expression analysis with DESeq2.
- Select and annotate DEG; produce PCA, MA, Volcano, heatmaps and expression plots.
- Introduce functional enrichment with g:Profiler and prepare publication-oriented tables and figures.

[Airway tutorial — Part I (English)](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/airway/README_EN.md) · [R script](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/airway/airway_EN.R)
:::

::: {.seminar-session .session-exploration}
### Session 2 — Scientific Exploration & Discussion (2 h)

**From analytical decisions to biological conclusions**

A research-oriented session: formulate predictions, modify analytical choices, compare results and discuss what they do or do not support.

- Test pre-filtering, independent filtering, alpha and FDR thresholds; explore alternative models and effect-size criteria.
- Compare DEG lists with pairwise and collective Venn diagrams, UpSet plots and Jaccard similarity.
- Propagate alternative DEG lists to g:Profiler; compare correction methods, significance thresholds and statistical backgrounds.
- Identify robust and parameter-sensitive genes and functional terms; critically evaluate the biological conclusions.

[Airway tutorial — Part II (scientific exploration)](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/airway/README_EN.md#part-ii-scientific-exploration-and-discussion) · [R script — sections 15–22](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/airway/airway_EN.R)
:::
:::

## Scientific questions and discussion topics {#scientific-questions}

These questions are shared across the seminar programme, the airway tutorial and the R script. During Session 2, small groups can investigate different choices and compare their results.

::: {.scientific-questions}

| ID | Topic | Research question |
|---|---|---|
| Q1 | Pre-filtering | Does removing lowly expressed genes change the final results? |
| Q2 | Experimental design | How does accounting for biological variation affect DEG identification? |
| Q3 | Statistical significance | What are the consequences of selecting genes by nominal rather than adjusted p-values? |
| Q4 | Independent filtering | How do alpha and independent filtering affect the results? |
| Q5 | FDR threshold | How does changing the FDR threshold from 0.05 to 0.01 affect the DEG list? |
| Q6 | Effect size | How do LFC thresholds, shrinkage and formal minimum-effect tests influence selection? |
| Q7 | Functional enrichment | Do different DEG lists lead to similar functional conclusions? |
| Q8 | Enrichment statistics | How do correction methods and significance thresholds in g:Profiler change enrichment results? |
| Q9 | Statistical background | How does the choice of background affect the biological processes identified? |
| Q10 | Robustness | Which genes and functional terms remain stable across analytical choices? |

:::

::: {.discussion-task}
**Final scientific task:** propose one robust conclusion, one conclusion sensitive to analytical choices, and one that cannot be resolved from these data. Justify the workflow you would use in your own research. A small or large intersection is an empirical finding, not a predetermined outcome. Discuss experimental validation (e.g. RT-qPCR), reproducibility and clear presentation of results throughout both sessions.
:::

**Core in-class experiments:** Q1, Q3–Q5, Q7–Q9. The full script contains additional analyses for group work or independent exploration. Not every model or online query needs to be run live in two hours; results from an earlier documented run may support discussion if needed.

## Archived example results

[Explore the example results](https://prodakt.github.io/DESeq2-tutorial/pages/example-results.html) from a documented December 2026 run. Compare the archived tables and figures in class or use the offline R helper without repeating g:Profiler queries. These examples are not expected numerical targets for future software or database versions.

## Core references and teaching materials

- [Official rnaseqGene workflow](https://bioconductor.org/packages/release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html)
- [Official DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [Airway dataset](https://github.com/prodakt/DESeq2-tutorial/blob/main/datasets/airway/README.md)
- [g:Profiler web interface](https://biit.cs.ut.ee/gprofiler/gost) and [documentation](https://biit.cs.ut.ee/gprofiler/page/docs)
- [Scientific visualization](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/visualization/README.md)

The precise distribution of time will remain flexible to allow scientific discussion. The detailed schedule and venue will be communicated separately. The revised scripts and website have been checked for consistency; full execution and rendering checks remain recommended before teaching.
