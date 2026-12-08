## Scientific visualization

*From diagnostic plots to publication-oriented figures*

Start from the output of the [DESeq2 analysis](https://github.com/prodakt/DESeq2-tutorial/blob/main/tutorials/deseq2/README.md). Standard diagnostic plots and figures intended for publication have related but distinct purposes.

| Figure | Purpose | Discussion |
|---|---|---|
| PCA | Sample-level variation | Pairing, axis labels, variance explained |
| MA plot | Effect versus abundance | Effect estimation and low-count uncertainty |
| Volcano plot | Effect and statistical evidence | Cutoffs, zero p-values, labeling |
| Heatmap | Patterns across samples | Selection, transformation, scaling, clustering |
| Enrichment plot | Functional results | Redundancy, significance, term size |

Use consistent labels, accessible colors, readable fonts, and explicit definitions of plotted values. Export vector PDF where appropriate and follow the intended journal's figure dimensions and raster requirements.

Download the [visualization starter script](https://raw.githubusercontent.com/prodakt/DESeq2-tutorial/main/scripts/03_visualization.R). It generates example PCA, volcano and heatmap figures after the DESeq2 script runs. No precomputed figures are claimed in this draft.

### Seminar questions

Which graph best addresses the research question? Can a visually striking pattern be a consequence of selecting features using the same data? Which details are essential in a figure caption?
