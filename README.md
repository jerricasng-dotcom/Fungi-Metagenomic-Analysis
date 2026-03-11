# Fungi Metagenomic Analysis Shiny App

This repository contains the source code for the “Fungi Metagenomic Analysis” Shiny application used in the journal article "xx".

The app implements:
- Batch merging of percentage and sequence tables
- Taxonomy cleaning and annotation (UNITE + RefSeq)
- Taxonomy-level community summaries and composition plots
- Alpha and beta diversity metrics (Observed ASVs, Shannon, Simpson, Bray–Curtis)
- Ordination (NMDS, PCA) and PERMANOVA
- Beta-diversity heatmaps and phylum-level composition plots
- Utilities for exporting “unknown” taxa for BLAST and high-abundance taxa tables

Live app: https://jerricasng.shinyapps.io/shiny_app/

To run locally in R:

library(shiny)
shiny::runGitHub("fungi-metagenomic-analysis", "jerricasng")
