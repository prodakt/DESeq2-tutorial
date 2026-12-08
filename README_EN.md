# DESeq2 Tutorial

**Educational resources for RNA-seq differential expression analysis, functional enrichment and scientific visualization.**

This repository brings together reusable tutorials, datasets, R scripts and seminar-specific learning paths. English is the main language of the new materials. The original Polish course remains available unchanged.

## Start here

- [Course website (after GitHub Pages deployment)](https://prodakt.github.io/DESeq2-tutorial/)
- [Sapienza University of Rome — PhD seminar, 2026](seminars/sapienza-2026/README.md)
- [Software preparation](resources/software.md)
- [Reference materials](resources/references.md)
- [Tutorials](tutorials/README.md)
- [Datasets](datasets/README.md)
- [Exercises](exercises/README.md)

## Polish teaching materials

- [Original Polish tutorial: Pasilla and functional enrichment](README.md)
- [Original R tutorial](DESeq2%20Tutorial.R)
- [Original practical exercise](DESeq2%20zadanie.R)

## Website structure

`index.qmd` is the website homepage; `pages/` holds the presentation layer and shared CSS. Teaching materials live in the top-level topic folders and are included by Quarto, so they can be edited in one place.

## Development

The website is built with [Quarto](https://quarto.org/). Run `quarto preview` locally from the repository root, or push changes to the main branch after enabling GitHub Pages with GitHub Actions. See [SETUP_PL.md](SETUP_PL.md) for deployment and migration instructions.

The new airway scripts are a teaching draft, not a validated final analysis. External resources retain their original terms. No license for original materials is assumed or assigned by this scaffold.
