# Fungi Metagenomic Analysis Shiny App

This repository contains the source code for the “Fungi Metagenomic Analysis” Shiny application used in the journal article "xx". Small test files are included so users can test the app and see the required input formats.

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

Brief instructions on how to use the application:
In the Main tab:
1. Upload 'TEST Batch Percentage File.xlsx' into 'Percentage file' under 'Option 2: Add New Batches' and 'TEST Batch ASV Sequence.txt' into 'Sequence FASTA' and put the batch tag as 'B1'.
2. Then press 'Save last batch'. If there are more batches of data, click 'Add next batch'.
3. Click 'Run all'
4. Now you can download the combined tables and generate unknowns of different taxonomic levels.
5. As NCBI BLAST database might not efficiently handle a large batch of ASVs, splitting of seqeunces by batch is recommended. This can be done in the main page.

In the BLAST results tab:
1. After BLAST, download the BLAST hit table as a CSV file from the NCBI website and upload it under 'Upload BLAST hit tables (csv/xlsx multiple batches)'. Multiple files can be selected.
2. Add your NCBI API key if available and key in your required Min % identity, and max e-value. Then, click on 'Best Hit Assignments' and subsequently 'Download Best-Hit assignments'.
3. If taxonomy_for_accessions.xlsx file is present, that can be used together with the BLAST HIT Table to avoid looking up for taxonomies on NCBI again.
4. Under 'Mark ReBLASTed ASVs', click on 'All Combined After BLAST' and then 'Download All Combined After BLAST' to save the fie for future visualisation and analyses work

Missing ASV Checker is utilised as large BLAST submissions may occasionally fail to return all queries. Hence, a “Missing ASV Checker” compares the original list of ASV IDs with those present in the uploaded BLAST hit tables. ASVs absent from the BLAST output are reported and their sequences re-exported as FASTA files for follow-up analysis. Test files were not given for this tab as this tab is not essential.

In the Visualisation & Analysis tab
1. Data source can be chosen to either come from the BLAST tab, or an excel file that was downloaded from 'Download All Combined After BLAST' in the BLAST tab.
2. Upload 'TEST Combined AFTER BLAST.xlsx' under 'Data Source' and press 'Load Data'.
3. Upload 'TEST Sample Meta Data.xlsx' in the Main tab under 'Upload metadata (csv/xlsx). Visualisation and analysis work can now be ran.
