# Airway: archived example results

[Polska wersja opisu](README_PL.md) · [English tutorial](../../tutorials/airway/README_EN.md) · [R script](../../tutorials/airway/airway_EN.R)

## Provenance and scope

Selected results from the author's `airway_res.zip` (workshop) and `run_20261210_110450.zip` (scientific exploration), supplied on 10 December 2026, plus the two separately supplied g:Profiler RDS files. The recorded environment includes airway 1.32.0 and DESeq2 1.52.0; see [sessionInfo](03-reproducibility/sessionInfo.txt) and [comparison sessionInfo](03-reproducibility/scientific_exploration_sessionInfo.txt). g:Profiler database version: `e114_eg62_p19_9dc92ac8`.

The [manifest](manifest.csv) identifies original files and derived tables/figures with SHA-256 checksums. Original means copied from supplied archives or RDS attachments; derived means calculated or drawn from those outputs, **not** from a new model fit or new online query. The original four-set Venn figures are retained with `_original` suffix; their newer counterparts labelled “exact regions” are bar charts of exclusive intersections, not geometrical Venn diagrams. Other regenerated pairwise Venn figures are schematic, not area-proportional. The original run predates the revised base-R UpSet implementation; reconstructed UpSet figures use the archived membership matrices. No raw count matrix is included; obtain it from the `airway` package via the [input exporter](../../scripts/01_export_airway_inputs.R). Normalized counts are outputs, not inputs.

## Part I — Practical workshop

- [Tables](01-workshop/tables/): QC, results, DEG, normalized counts, expression and enrichment.
- [Figures](01-workshop/figures/): PCA, dispersion, MA, volcano, heatmaps, gene expression and functional enrichment.
- [Gene lists](01-workshop/gene-lists/): all DEG, up/down lists and reference background.

The reference analysis yielded 951 DEG (490 up, 461 down) with padj < 0.05 and absolute unshrunken log2FC > 1. The formal minimum-effect test identified 241 genes, of which 239 overlap the reference set. The simple model identified 785 DEG; 764 overlap the paired model. These are selection rules, not biological truth labels.

## Part II — Scientific exploration

- [Tables](02-scientific-exploration/tables/), [figures](02-scientific-exploration/figures/), [gene lists](02-scientific-exploration/gene-lists/) and [functional terms](02-scientific-exploration/functional-terms/).
- [Variant specification](02-scientific-exploration/tables/DEG_variant_specification.csv), [summary](02-scientific-exploration/tables/FINAL_DEG_and_functional_summary.csv), [core summary](02-scientific-exploration/tables/core_gene_and_term_summary.csv).

| Comparison | Gene intersection / union | Term intersection / union |
|---|---:|---:|
| Eight factorial combinations | 833 / 1038 | 109 / 148 |
| All 13 variants | 182 / 1136 | 5 / 158 |

Term comparisons use common-background, significant g:Profiler terms keyed by source and term ID. Core sets depend on the chosen variants and are not an independent biological validation. The progression plot adds decisions in one specified order; incremental losses are order-dependent. The stricter effect-size threshold accounts for much of the decrease. No biological interpretation is imposed.

### Functional enrichment comparisons

The reference list produced 118 significant terms with the common comparison background, 124 with its own eligible background, and 415 with the service's default background. With the reference-specific background, g:SCS, FDR and Bonferroni produced 124, 875 and 200 significant terms respectively. This is the archived empirical observation, not a general ordering of correction methods; repeat the comparison in the same service version or confirm via the web interface before generalizing. [Source breakdown](02-scientific-exploration/tables/GP_summary_by_source.csv) and [mapping/effective domain](02-scientific-exploration/tables/GP_mapping_and_effective_domain.csv) document these comparisons. Submitted, recognized and source-annotated gene counts are different quantities.

The two archived full ordered queries returned 22,768 rows each, all adjusted p-values equal to 1. This is a successful response with no significant terms, not an unavailable response. Ordered-query and ORA results are not directly interchangeable. The optional [ordered-query sensitivity experiment](../../scripts/04_ordered_query_sensitivity.R) defines a new, unexecuted experiment with full, directional and truncated rankings; it does not replace the archived results.

## Reproducibility / offline route

[Reproducibility files](03-reproducibility/) include original RDS objects, parameters and session information. Run from repository root:

```r
source("scripts/03_explore_archived_airway.R")
```

This works without g:Profiler requests or DESeq2 refitting; it reconstructs gene and term core counts and selected comparisons, writing to a new local `results/airway/archived_exploration/` directory. Do not mix archived and newly queried results. The revised scripts have been statically checked but were not executed in R for this update. Exact future reproduction may require restoration of package versions and the remote annotation release.
