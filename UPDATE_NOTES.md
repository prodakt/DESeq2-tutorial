# GitHub update — Airway, Polish and English

## Installation in the existing repository

Extract this ZIP into the existing `DESeq2-tutorial/` checkout (the directory containing `.git`, `_quarto.yml`, `pages/`, etc.). Allow replacement of the listed files. This is an update overlay, not a full clone. Do not remove existing files or replace the `.git` directory. The original Pasilla tutorial, root README and existing GitHub Actions workflow are not replaced.

Review changes using GitHub Desktop or `git status`, then commit and push to `main`. The existing GitHub Pages workflow should build the updated Quarto website. Before teaching, test the R scripts locally and check the rendered site.

## Language editions

- Polish: `tutorials/airway/README.md` and `tutorials/airway/airway.R`.
- English: `tutorials/airway/README_EN.md` and `tutorials/airway/airway_EN.R`.
- Both retain 22 numbered chapters and 69 matching sequential R chunks, identical analytical rules and output naming. Comments, prose and selected console messages are localized. English is the written teaching language for Sapienza; Italian remains the spoken teaching language.

## Data and results

- `example-results/airway/`: selected original and reconstructed archived outputs, with file-level provenance and checksums in `manifest.csv`. Source tables and RDS objects are preserved; reconstructed figures were not produced by running the revised R scripts. UpSet figures display the largest intersections (including the all-set intersection); complete intersection tables are included. Original four-set Venn diagrams are retained and exact-region bar charts are provided as alternatives.
- `pages/example-results.qmd`: English website gallery and discussion prompts.
- `scripts/01_export_airway_inputs.R`: exports original raw gene counts and metadata from the installed airway package, rather than trying to infer raw counts from normalized counts. The three generated input files are not included.
- `scripts/03_explore_archived_airway.R`: offline archive exploration.
- `scripts/04_ordered_query_sensitivity.R`: optional prospective experiment, online requests disabled by default. No new ordered queries were run.

## Validation and limitations

The update was checked for matching README/script code chunks, equivalent computational statements in both languages (except translated messages), balanced R delimiters, valid YAML, presence of website figure assets and archived-file SHA-256 integrity. Selected reconstructed figures were rendered and visually inspected. R/Quarto were not available in the update environment; there has been no full execution or website rendering test. Historical results reflect the earlier documented run, not the current revision. The unusually small g:SCS term count relative to Bonferroni and all-1 adjusted p-values for full ordered queries require follow-up, not generalization. No direct GitHub commit was made.
