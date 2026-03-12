 # 1. Upload percentage sample file and ASV sequence file

suppressPackageStartupMessages({
  library(shiny)
  library(dplyr)
  library(readr)
  library(readxl)
  library(tibble)
  library(purrr)
  library(stringr)
  library(tidyr)
  library(openxlsx)
  library(rentrez)
  library(tidyverse)
  library(xml2)
  library(vegan)
  library(reshape2)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

get_taxonomy_from_acc <- function(acc, max_attempts = 5) {
  attempt <- 1
  
  while (attempt <= max_attempts) {
    result <- tryCatch({
      Sys.sleep(0.34)
      
      s <- rentrez::entrez_search(db = "nuccore", term = acc, retmax = 1)
      if (length(s$ids) == 0) stop("No nuccore UID for accession")    
      
      sum_nc <- rentrez::entrez_summary(db = "nuccore", id = s$ids[1])
      taxid  <- sum_nc$taxid
      if (is.null(taxid)) stop("No taxid")
      
      tax_xml <- rentrez::entrez_fetch(db = "taxonomy", id = taxid, rettype = "xml")
      doc <- xml2::read_xml(tax_xml)
      
      nodes <- xml2::xml_find_all(doc, ".//Taxon")
      ranks <- xml2::xml_text(xml2::xml_find_all(nodes, "Rank"))
      names <- xml2::xml_text(xml2::xml_find_all(nodes, "ScientificName"))
      tax_df <- tibble::tibble(rank = ranks, name = names)
      pick <- function(r) {
        x <- tax_df$name[tax_df$rank == r]
        if (length(x) == 0) "" else x[1]
      }
      
      tibble(
        accession = acc,
        kingdom = pick("kingdom"),
        phylum  = pick("phylum"),
        class   = pick("class"),
        order   = pick("order"),
        family  = pick("family"),
        genus   = pick("genus"),
        species = pick("species"),
        taxonomy_status = "Success"
      )
      
    }, error = function(e) {
      NULL
    })
    
    if (!is.null(result)) return(result)  
    attempt <- attempt + 1
    Sys.sleep(1)
  }
  
  tibble(
    accession = acc,
    kingdom = "Failed",
    phylum  = "Failed",
    class   = "Failed",
    order   = "Failed",
    family  = "Failed",
    genus   = "Failed",
    species = "Failed",
    taxonomy_status = "NCBI_lookup_failed"
  )
}

# Read percentage table
read_percentage_table <- function(percentage_path){
  if (grepl("\\.xlsx$", percentage_path, ignore.case = TRUE)) {
    readxl::read_excel(percentage_path)
  } else {
    readr::read_csv(percentage_path, show_col_types = FALSE)
  }
}

str_remove_na <- function(x, pattern){
  x <- str_remove(x, pattern)
  ifelse(is.na(x) | x == "", NA_character_, x)
}

clean_taxa_row <- function(kingdom, phylum, class, order, family, genus, species) {
  ranks <- c(
    as.character(ifelse(is.na(kingdom), "", kingdom)),
    as.character(ifelse(is.na(phylum), "", phylum)),
    as.character(ifelse(is.na(class), "", class)),
    as.character(ifelse(is.na(order), "", order)),
    as.character(ifelse(is.na(family), "", family)),
    as.character(ifelse(is.na(genus), "", genus)),
    as.character(ifelse(is.na(species), "", species))
  )
  
  is_inc <- sapply(ranks, function(x) {
    if (is.na(x) || x == "") return(FALSE)
    stringr::str_detect(x, stringr::regex("incertae[ _]sedis", ignore_case = TRUE))
  })
  
  is_sp <- sapply(ranks, function(x) {
    if (is.na(x) || x == "") return(FALSE)
    stringr::str_detect(x, stringr::regex("\\bsp\\.?($|\\s)", ignore_case = TRUE))
  })
  
  is_gen <- sapply(ranks, function(x) {
    if (is.na(x) || x == "") return(FALSE)
    stringr::str_detect(x, stringr::regex("\\bgen\\.?($|\\s)", ignore_case = TRUE))
  })
  
  is_placeholder <- is_inc | is_sp | is_gen
  is_blank <- is.na(ranks) | ranks == ""
  
  n <- length(ranks)
  out <- ranks
  
  for (i in seq_len(n)) {
    lower <- (i + 1):n
    if (i == n) {
      if (is_blank[i] || is_placeholder[i]) out[i] <- "Unknown"
    } else {
      has_real_lower <- any(!(is_blank[lower] | is_placeholder[lower]))
      if (!has_real_lower && (is_blank[i] || is_placeholder[i])) {
        out[i] <- "Unknown"
      }
    }
  }
  
  out
}

tag_percentage_batch <- function(percentage_path, batch_tag){
  df <- read_percentage_table(percentage_path)
  
  df2 <- df %>%
    separate_wider_delim(
      Taxonomy, delim = ";",
      names = c("k", "p", "c", "o", "f", "g", "s", "sh"),
      too_few = "align_start"
    ) %>%
    mutate(
      kingdom = str_replace_all(str_remove_na(k, "^k__"), "_", " "),
      phylum  = str_replace_all(str_remove_na(p, "^p__"), "_", " "),
      class   = str_replace_all(str_remove_na(c, "^c__"), "_", " "),
      order   = str_replace_all(str_remove_na(o, "^o__"), "_", " "),
      family  = str_replace_all(str_remove_na(f, "^f__"), "_", " "),
      genus   = str_replace_all(str_remove_na(g, "^g__"), "_", " "),
      species = str_replace_all(str_remove_na(s, "^s__"), "_", " "),
      species_hypothesis_id =
        str_replace_all(str_remove_na(sh,"^sh__"), "_"," ")
    )
  
  cleaned_matrix <- purrr::pmap(
    list(df2$kingdom, df2$phylum, df2$class, df2$order, df2$family, df2$genus, df2$species),
    clean_taxa_row
  )
  
  df2$kingdom <- sapply(cleaned_matrix, `[[`, 1)
  df2$phylum  <- sapply(cleaned_matrix, `[[`, 2)
  df2$class   <- sapply(cleaned_matrix, `[[`, 3)
  df2$order   <- sapply(cleaned_matrix, `[[`, 4)
  df2$family  <- sapply(cleaned_matrix, `[[`, 5)
  df2$genus   <- sapply(cleaned_matrix, `[[`, 6)
  df2$species <- sapply(cleaned_matrix, `[[`, 7)
  
  df2 <- df2 %>%
    mutate(
      species_hypothesis_id = if_else(
        is.na(species_hypothesis_id) | species_hypothesis_id == "",
        "Not given",
        species_hypothesis_id
      )
    ) %>%
    select(-k, -p, -c, -o, -f, -g, -s,-sh) %>%
    mutate(
      batch_tag  = batch_tag,
      asv_id_tag = paste0(batch_tag, "_", `#OTU_num`)
    ) %>%
    select(
      kingdom, phylum, class, order, family, genus, species,
      species_hypothesis_id,
      batch_tag, asv_id_tag,
      everything(), -`#OTU_num`
    ) 
  
  df2
}

read_sequence_fasta <- function(sequence_path){
  lines <- readLines(sequence_path, warn = FALSE)
  hdr   <- which(startsWith(lines, ">"))
  if (!length(hdr)) return(tibble(raw_asv_id = character(), sequence = character()))
  end <- c(hdr[-1] - 1, length(lines))
  
  purrr::map2_dfr(hdr, end, ~{
    header <- substring(lines[.x], 2)
    raw_id <- strsplit(header, "\\s+")[[1]][1]
    seqvec <- lines[(.x + 1):.y]
    seqstr <- paste(seqvec, collapse = "")
    seqstr <- toupper(seqstr)
    tibble(raw_asv_id = raw_id, sequence = seqstr)
  })
}

tag_sequence_batch <- function(sequence_path, batch_tag){
  read_sequence_fasta(sequence_path) %>%
    mutate(
      batch_tag  = batch_tag,
      asv_id_tag = paste0(batch_tag, "_", raw_asv_id)
    ) %>%
    select(asv_id_tag, batch_tag, sequence)   
}

process_one_batch <- function(percentage_path, sequence_path, batch_tag){
  list(
    percentage = tag_percentage_batch(percentage_path, batch_tag),
    sequences  = tag_sequence_batch(sequence_path, batch_tag)
  )
}

# Shiny User Interface
ui <- fluidPage(
  titlePanel("Fungi Metagenomics Analysis"),
  tabsetPanel(
    tabPanel(
      "Main",
      sidebarLayout(
        sidebarPanel(
          fileInput("metadata", "Upload metadata (csv/xlsx)", accept = c(".csv", ".xlsx")),
          tags$hr(),
          h4("Option 1: Upload Existing Combined Files"),
          fileInput("existing_percentage", "Upload existing combined percentage file (xlsx)", 
                    accept = ".xlsx"),
          fileInput(
            "existing_sequences_fasta",
            "Upload existing combined sequences file (fasta)",
            accept = c(".fa", ".fasta", ".fna", ".txt")
          ),
          actionButton("load_existing", "Load Existing Files", class = "btn-info"),
          
          tags$hr(),
          h4("Option 2: Add New Batches"),
          uiOutput("batch_inputs"),
          tags$hr(),
          actionButton("next_batch",   "Add next batch"),
          actionButton("save_last",    "Save last batch"),
          actionButton("run_all",      "Run all")
        ),
        mainPanel(
          h4("Saved batches"),
          tableOutput("saved_batches"),
          selectInput("batch_to_remove", "Batch to delete:", choices = NULL),
          actionButton("remove_batch", "Delete selected batch"),
          h4("Download combined tables"),
          downloadButton("dl_pct", "Download percentage (xlsx)"),
          downloadButton("dl_seq", "Download sequences (xlsx)"),
          downloadButton("dl_seq_fasta", "Download sequences (fasta)"),
          h4("Generate Excel of unknowns"),
          selectInput(
            "unknown_level", "Unknown at level:",
            choices = c(
              "Kingdom"        = "kingdom",
              "Phylum"         = "phylum",
              "Class"          = "class",
              "Order"          = "order",
              "Family"         = "family",
              "Genus"          = "genus",
              "Species"        = "species",
              "SH ID Code"     = "species_hypothesis_id"
            )
          ),
          actionButton("make_unknown", "Generate"),
          downloadButton("dl_unknown", "Download unknowns (xlsx)"),
          downloadButton("dl_unknown_seq", "Download unknown sequences (fasta)"),
          tags$hr(),
          h5("Split sequences by batch"),
          numericInput("chunk_size", "ASVs per file (0 = no splitting):", 
                       value = 0, min = 0, max = 5000, step = 50),
          helpText("Enter 0 to keep all ASVs per batch in one file. Enter 100-500 to split into smaller chunks for BLAST."),
          downloadButton("dl_unknown_seq_batches", "Download unknown sequences by batch (zip)"),
          textOutput("unknown_status"),
          h4(textOutput("status"))
        )
      )
    ), 
    tabPanel(
      "BLAST results",
      sidebarLayout(
        # In the "BLAST results" tab sidebar Panel:
        sidebarPanel(
          fileInput(
            "blast_hits",
            "Upload BLAST hit tables (csv/xlsx, multiple batches)",
            multiple = TRUE,
            accept = c(".csv", ".xlsx")
          ),
          fileInput(
            "blasthits_with_tax", 
            "Upload BLAST hits WITH taxonomy (xlsx/csv)",
            accept = c(".xlsx", ".csv")
          ),
          actionButton("use_blasthits_with_tax", "Use uploaded hits+taxonomy"),
          
          helpText(
            tags$b("Required format:"), 
            "BLAST hit table downloaded as CSV (no headers).",
            tags$br(),
            tags$b("Column order:"), 
            "Query ID, Subject Accession, % Identity, Alignment Length, Mismatches, Gap Opens, Query Start, Query End, Subject Start, Subject End, E-value, Bit Score.",
            tags$br(),
            tags$em("This is the default format from BLAST 'Download All > Hit Table(csv)'.")
          ),
          tags$hr(),
          textInput("ncbi_api_key", "NCBI API key (optional)", ""),
          helpText("Paste your NCBI API key here for faster, more reliable taxonomy lookups."),
          numericInput("min_pident", "Min % identity", 0, 0, 100, step = 0.01),
          numericInput("max_evalue", "Max E-value", 0, 0, 1),
          helpText("E.g 1e-25, 0.01, or 0 for the E-value."),
          downloadButton("dl_filtered_hits", "Download filtered BLAST hits"),
          downloadButton("dl_taxonomy", "Download taxonomy for accessions"),
          tags$hr(),
          actionButton("run_best_hit", "Best Hit Assignments"),
          downloadButton("dl_best_hit_results", "Download Best-Hit assignments"),
          tags$hr(),
          h4("Mark ReBLASTed ASVs"),
          selectInput(
            inputId = "reblast_level",
            label = "Select rank of unknowns you ReBLASTed:",
            choices = c(
              "Kingdom" = "kingdom",
              "Phylum" = "phylum",
              "Class" = "class",
              "Order" = "order",
              "Family" = "family",
              "Genus" = "genus",
              "Species" = "species",
              "Custom" = "custom"
            ),
            selected = "species"
          ),
          conditionalPanel(
            condition = "input.reblast_level == 'custom'",
            fileInput(
              "reblast_custom_fasta",
              "Upload FASTA of ASV IDs that were ReBLASTed",
              accept = c(".fa", ".fasta", ".txt")
            )
          ),
          actionButton("run_all_combined", "All Combined After BLAST"),
          downloadButton("dl_all_combined", "Download All Combined After BLAST")
        ),
        mainPanel(
          h4("BLAST processing"),
          p("Upload BLAST hit tables to filter and retrieve taxonomy from NCBI.")
        )
      )
    ), 
    tabPanel(
      "Missing ASV Checker",
      sidebarLayout(
        sidebarPanel(
          h4("Find Missing ASVs from BLAST Results"),
          fileInput("fasta_file", "Upload Original FASTA File (all ASVs)",
                    accept = c(".fasta", ".fa", ".fna")),
          
          fileInput("blast_files_missing", "Upload BLAST Hit Table Files (CSV)",
                    accept = ".csv",
                    multiple = TRUE),
          
          actionButton("find_missing", "Find Missing ASVs", 
                       class = "btn-primary"),
          
          tags$hr(),
          downloadButton("download_fasta", "Download Missing ASVs (FASTA)"),
          br(), br(),
          downloadButton("download_list", "Download Missing ASV Names")
        ),
        
        mainPanel(
          h4("Results"),
          verbatimTextOutput("missing_summary"),
          tags$hr(),
          h5("Missing ASV IDs (showing first 50):"),
          verbatimTextOutput("missing_list")
        )
      )
    ), 
    tabPanel(
      "Visualization & Analysis",
      sidebarLayout(
        sidebarPanel(
          width = 3,
          
          h4("Data Source"),
          selectInput(
            "viz_data_source",
            "Choose data source:",
            choices = c(
              "Use combined results from BLAST tab" = "combined",
              "Upload Excel file" = "upload"
            )
          ),
          conditionalPanel(
            condition = "input.viz_data_source == 'upload'",
            fileInput("viz_upload", "Upload combined results (xlsx)", accept = ".xlsx")
          ),
          actionButton("load_viz_data", "Load Data", class = "btn-primary"),
          textOutput("viz_data_status"),
          
          tags$hr(),
          h4("Plot Settings"),
          selectInput(
            "viz_rank",
            "Taxonomic rank:",
            choices = c(
              "Phylum" = "phylum",
              "Class" = "class",
              "Order" = "order",
              "Family" = "family",
              "Genus" = "genus",
              "Species" = "species"
            ),
            selected = "genus"
          ),
          selectInput(
            "viz_plot_type",
            "Select plot:",
            choices = c(
              "Pie Chart" = "pie",
              "Barplot" = "barplot",
              "Beta Diversity Heatmap" = "heatmap",
              "Alpha Diversity" = "alpha diversity",
              "Beta Diversity Boxplot" = "boxplot",
              "Hierarchical Clustering" = "clustering",
              "PCA Plot" = "pca",
              "NMDS Plot" = "nmds",
              "Phylum Analysis" = "phylum", 
              "Export taxa" = "top taxa"
            )
          ),
          checkboxGroupInput(
            "sample_type_filter",
            "Sample type(s):",
            choices = NULL,       
            selected = NULL
          ),
          checkboxInput(
            "exclude_inconclusive",
            "Exclude Inconclusive/Unknown taxa (for beta diversity / ordination)",
            value = TRUE
          ),
          conditionalPanel(
            condition = "input.viz_plot_type == 'phylum'",
            selectInput("phylum_area", "Filter by area:",
                        choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")),
            conditionalPanel(
              condition = "input.phylum_area == 'specific'",
              selectInput("phylum_specific_area", "Choose area:", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.phylum_area == 'multiple'",
              checkboxGroupInput("phylum_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
            ),
            selectInput("phylum_focus", "Choose phylum:", choices = NULL),
            selectInput(
              "phylum_report_level",
              "Show breakdown by:",
              choices = c("Class" = "class", "Order" = "order", "Family" = "family",
                          "Genus" = "genus", "Species" = "species"),
              selected = "genus"
            ),
            numericInput("phylum_threshold", "Threshold (%) for 'Others':",
                         value = 1, min = 0.1, max = 10, step = 0.1)
          ),
          
          conditionalPanel(
            condition = "input.viz_plot_type == 'pie'",
            numericInput("pie_threshold", "Threshold (%) for 'Others':",
                         value = 1, min = 0.1, max = 10, step = 0.1),
            selectInput("pie_area", "Filter by area:",
                        choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")),
            conditionalPanel(
              condition = "input.pie_area == 'specific'",
              selectInput("pie_specific_area", "Choose area:", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.pie_area == 'multiple'",
              checkboxGroupInput("pie_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
            )
          ),
          conditionalPanel(
            condition = "input.viz_plot_type == 'barplot'",
            selectInput("barplot_area", "Show data from:",
                        choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")),
            conditionalPanel(
              condition = "input.barplot_area == 'specific'",
              selectInput("barplot_specific_area", "Choose area:", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.barplot_area == 'multiple'",
              checkboxGroupInput("barplot_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
            ),
            numericInput(
              "barplot_threshold",
              "Threshold (%) for 'Others':",
              value = 1,
              min = 0.1,
              max = 50,
              step = 0.1
            ),
            checkboxInput(
              "barplot_show_sample_type",
              "Show sample type panels (processed vs natural)",
              value = FALSE
            )
          ),
          conditionalPanel(
            condition = "input.viz_plot_type == 'heatmap'",
            
            selectInput("heatmap_level", 
                        "Calculate distances by:", 
                        choices = c("Sample" = "sample", "Area" = "area"),
                        selected = "area"),
            
            radioButtons("heatmap_area",
                         "Filter by area:",
                         choices = c("All areas" = "all",
                                     "Specific area" = "specific",
                                     "Multiple areas" = "multiple"),
                         selected = "specific"),
            
            conditionalPanel(
              condition = "input.heatmap_area == 'specific'",
              selectInput("heatmap_specific_area", "Choose area:", choices = NULL)
            ),
            
            conditionalPanel(
              condition = "input.heatmap_area == 'multiple'",
              checkboxGroupInput("heatmap_multiple_areas", "Choose areas:", choices = NULL)
            ),
            checkboxInput("heatmap_show_values", 
                          "Display dissimilarity values", 
                          value = FALSE)
          ),
          
          conditionalPanel(
            condition = "input.viz_plot_type == 'alpha diversity'",
            selectInput("alpha_metric", "Alpha diversity metric:",
                        choices = c("Observed ASVs", "Shannon", "Simpson")),
            selectInput(
              "alpha_rank",
              "Calculate diversity at:",
              choices = c(
                "ASV (no aggregation)" = "asv",
                "Kingdom"              = "kingdom",
                "Phylum"               = "phylum",
                "Class"                = "class",
                "Order"                = "order",
                "Family"               = "family",
                "Genus"                = "genus",
                "Species"              = "species"
              ),
              selected = "asv"
            ),
            checkboxInput("alpha_split_loc", "Split by area", value = TRUE),
            selectInput("alpha_area", "Filter by area:",
                        choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")),
            conditionalPanel(
              condition = "input.alpha_area == 'specific'",
              selectInput("alpha_specific_area", "Choose area:", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.alpha_area == 'multiple'",
              checkboxGroupInput("alpha_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
            )
          ),
          
          conditionalPanel(
            condition = "input.viz_plot_type == 'boxplot'",
            selectInput("beta_group", "Group by:", choices = c("Area", "Sample Type", "Batch")),
            selectInput("boxplot_area", "Filter by area:",
                        choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")),
            conditionalPanel(
              condition = "input.boxplot_area == 'specific'",
              selectInput("boxplot_specific_area", "Choose area:", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.boxplot_area == 'multiple'",
              checkboxGroupInput("boxplot_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
            )
          ),
          
          conditionalPanel(
            condition = "input.viz_plot_type == 'clustering'",
            selectInput("clustering_area", "Filter by area:",
                        choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")),
            conditionalPanel(
              condition = "input.clustering_area == 'specific'",
              selectInput("clustering_specific_area", "Choose area:", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.clustering_area == 'multiple'",
              checkboxGroupInput("clustering_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
            )
          ),
          
          conditionalPanel(
            condition = "input.viz_plot_type == 'pca' || input.viz_plot_type == 'nmds'",
            selectInput("viz_color_by", "Color points by:",
                        choices = c("Area", "Sample Type", "Batch"), selected = "Area"),
            checkboxInput("show_ellipse", "Show confidence ellipses", value = TRUE),
            conditionalPanel(
              condition = "input.show_ellipse == true",
              numericInput("ellipse_level", "Confidence level:", value = 0.95, min = 0.5, max = 0.99, step = 0.05)
            ),
            numericInput("point_size", "Point size:", value = 4, min = 1, max = 10, step = 0.5),
            numericInput("line_width", "Ellipse line width:", value = 1, min = 0.3, max = 3, step = 0.1),
            selectInput("ordination_area", "Filter by area:",
                        choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")),
            conditionalPanel(
              condition = "input.ordination_area == 'specific'",
              selectInput("ordination_specific_area", "Choose area:", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.ordination_area == 'multiple'",
              checkboxGroupInput("ordination_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
            )
          ),
          
          conditionalPanel(
            condition = "input.viz_plot_type == 'top taxa'",
            numericInput(
              "top_thresh",
              "Min relative abundance (%):",
              value = 10,
              min = 0.1,
              max = 100,
              step = 0.1
            ),
            selectInput(
              "top_rank",
              "Taxonomic rank for export:",
              choices = c(
                "Phylum"  = "phylum",
                "Class"   = "class",
                "Order"   = "order",
                "Family"  = "family",
                "Genus"   = "genus",
                "Species" = "species"
              ),
              selected = "genus"
            ),
            selectInput(
              "top_taxa_area", "Filter by area",
              choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple")
            ),
            conditionalPanel(
              condition = "input.top_taxa_area == 'specific'",
              selectInput("top_taxa_specific_area", "Choose area", choices = NULL)
            ),
            conditionalPanel(
              condition = "input.top_taxa_area == 'multiple'",
              checkboxGroupInput("top_taxa_multiple_areas", "Select areas", choices = NULL, selected = NULL)
            ),
            actionButton("generate_top_taxa", "Generate table", class = "btn-primary"),
            tags$br(), tags$br(),
            downloadButton("dl_top_taxa", "Download taxa ≥ threshold (xlsx)")
          ),
          
          tags$hr(),
          actionButton("generate_plot", "Generate Plot", class = "btn-success"),
          tags$br(), tags$br(),
          downloadButton("dl_current_plot", "Download Current Plot", style = "width:100%;"),
          
          tags$hr(),
          h4("PERMANOVA"),
          radioButtons(
            "permanova_dist",
            "Distance method:",
            choices = c("Bray–Curtis" = "bray",
                        "Euclidean" = "euclidean"),
            selected = "bray",
            inline = TRUE
          ),
          selectInput("permanova_group", "Group by:",
                      choices = c("Area", "Sample Type", "Batch"),
                      selected = "Area"),
          numericInput("permanova_perm", "Permutations:", value = 999, min = 99, step = 100),
          selectInput("permanova_area", "Filter by area:",
                      choices = c("All areas" = "all", "Specific area" = "specific", "Choose areas" = "multiple"),
                      selected = "all"),
          conditionalPanel(
            condition = "input.permanova_area == 'specific'",
            selectInput("permanova_specific_area", "Choose area:", choices = NULL)
          ),
          conditionalPanel(
            condition = "input.permanova_area == 'multiple'",
            checkboxGroupInput("permanova_multiple_areas", "Select areas:", choices = NULL, selected = NULL)
          ),
          actionButton("run_permanova", "Run PERMANOVA", class = "btn-warning"),
          downloadButton("dl_permanova_xlsx", "Download PERMANOVA (xlsx)", style = "width:100%;"),
          verbatimTextOutput("permanova_print")
        ),
        
        mainPanel(
          width = 9,
          h4("Visualization Output"),
          plotOutput("main_plot", height = "800px")
        )
      )
    )
  )
)

rank_order <- c("kingdom","phylum","class","order","family","genus","species")

rank_label <- c(
  kingdom = "Kingdom",
  phylum  = "Phylum",
  class   = "Class",
  order   = "Order",
  family  = "Family",
  genus   = "Genus",
  species = "Species"
)

clean_tax_with_incertae <- function(df) {
  fill_one_row <- function(vals) {
    is_blank <- is.na(vals) | vals == ""
    out <- vals
    
    for (i in seq_along(vals)) {
      if (!is_blank[i]) next
      lower <- if (i < length(vals)) (i + 1):length(vals) else integer(0)
      has_lower <- length(lower) > 0 && any(!is_blank[lower])
      
      if (!has_lower) {
        out[i] <- "Unknown"
        next
      }
      
      higher <- rev(seq_len(i - 1))
      higher_idx <- higher[!is_blank[higher]][1]
      
      if (!is.na(higher_idx)) {
        out[i] <- paste(
          out[higher_idx],
          rank_label[[rank_order[i]]],
          "Incertae Sedis"
        )
      } else {
        out[i] <- "Unknown"
      }
    }
    out
  }
  
  mat <- as.matrix(df[, rank_order])
  mat_filled <- t(apply(mat, 1, fill_one_row))
  colnames(mat_filled) <- rank_order
  
  df[, rank_order] <- mat_filled
  df
}

server <- function(input, output, session){
  
  # File size 1GB
  options(shiny.maxRequestSize = 1000*1024^2)
  
  # Consistent colours for Inconclusive and Others
  INCONCLUSIVE_COLOUR <- "#696969"  
  OTHERS_COLOUR <- "#D3D3D3"
  
  failed_accessions <- reactiveVal(character())
  current_batch_id <- reactiveVal("batch1")
  stored_batches   <- reactiveVal(list())
  last_generated_level <- reactiveVal(NULL)
  taxonomy_cache <- reactiveVal(NULL)
  existing_data <- reactiveVal(NULL)
  
  #For uploaded files or processed batches
  combined_data <- reactive({
    existing <- existing_data()
    if (!is.null(existing)) return(existing)
    
    res <- tryCatch(all_results(), error = function(e) NULL)
    req(res)
    return(res)
  })
  
  observeEvent(input$load_existing, {
    req(input$existing_percentage, input$existing_sequences_fasta)
    
    withProgress(message = "Loading existing files...", value = 0, {
      incProgress(0.5, detail = "Reading files")
      
      pct <- openxlsx::read.xlsx(input$existing_percentage$datapath)
      seq_raw <- read_sequence_fasta(input$existing_sequences_fasta$datapath)
      
      seq <- seq_raw %>%
        dplyr::mutate(
          asv_id_tag = trimws(sapply(strsplit(raw_asv_id, "\\s+"), `[`, 1)),
          batch_tag  = ifelse(grepl("_", asv_id_tag), sub("_.*", "", asv_id_tag), "")
        ) %>%
        dplyr::select(asv_id_tag, batch_tag, sequence)
      
      existing_data(list(percentage = pct, sequences = seq))
      
      incProgress(1, detail = "Done")
      showModal(modalDialog(title = "Success",
                            paste0("Loaded ", nrow(pct), " rows and ", nrow(seq), " sequences."),
                            easyClose = TRUE))
    })
  })
  
  observe({
    batches <- stored_batches()
    updateSelectInput(session, "batch_to_remove", choices = names(batches))
  })
  
  observe({
    key <- input$ncbi_api_key
    if (!is.null(key) && nzchar(key)) rentrez::set_entrez_key(key)
  })
  
  options(timeout = 60)
  
  observeEvent(input$remove_batch, {
    batches <- stored_batches()
    bt <- input$batch_to_remove
    if (!is.null(bt) && bt %in% names(batches)) {
      batches[[bt]] <- NULL
      stored_batches(batches)
    }
  })
  
  output$batch_inputs <- renderUI({
    id <- current_batch_id()
    wellPanel(
      h4("Batch details"),
      fileInput(paste0(id, "_perc"), "Percentage file", accept = c(".csv", ".xlsx")),
      fileInput(paste0(id, "_seq"),  "Sequence FASTA", accept = c(".txt", ".fa", ".fasta")),
      textInput(paste0(id, "_tag"),  "Batch tag")
    )
  })
  
  save_current_batch <- function() {
    id <- current_batch_id()
    perc_in <- isolate(input[[paste0(id, "_perc")]])
    seq_in  <- isolate(input[[paste0(id, "_seq")]])
    tag_in  <- isolate(input[[paste0(id, "_tag")]])
    
    if (is.null(perc_in) || is.null(seq_in) || is.null(tag_in) || tag_in == "") return()
    
    batches <- stored_batches()
    batches[[tag_in]] <- list(
      percentage_path = perc_in$datapath,
      sequence_path   = seq_in$datapath,
      batch_tag       = tag_in
    )
    stored_batches(batches)
  }
  
  observeEvent(input$next_batch, {
    save_current_batch()
    old <- current_batch_id()
    n <- as.integer(sub("batch", "", old))
    current_batch_id(paste0("batch", n + 1))
  })
  
  observeEvent(input$save_last, {
    save_current_batch()
  })
  
  output$saved_batches <- renderTable({
    batches <- stored_batches()
    if (length(batches) == 0) return(NULL)
    data.frame(
      batch_tag = names(batches),
      perc_path = vapply(batches, function(b) b$percentage_path, ""),
      seq_path  = vapply(batches, function(b) b$sequence_path, "")
    )
  })
  
  all_results <- eventReactive(input$run_all, {
    withProgress(message = "Processing all batches...", value = 0, {
      meta_samples <- NULL
      if (!is.null(input$metadata)) {
        mpath <- input$metadata$datapath
        if (grepl("\\.xlsx$", mpath, ignore.case = TRUE)) {
          meta <- readxl::read_excel(mpath)
        } else {
          meta <- readr::read_csv(mpath, show_col_types = FALSE)
        }
        meta_samples <- meta[["Sample ID"]]
      }
      
      batches <- stored_batches()
      existing <- existing_data()
      
      if (!is.null(existing)) {
        all_pct <- existing$percentage
        all_seq <- existing$sequences
        incProgress(0.1, detail = "Loaded existing data")
      } else {
        all_pct <- NULL
        all_seq <- NULL
      }
      
      if (length(batches) > 0) {
        results_list <- list()
        nb <- length(batches)
        k <- 0
        
        for (tag_in in names(batches)) {
          info <- batches[[tag_in]]
          
          one <- process_one_batch(
            percentage_path = info$percentage_path,
            sequence_path   = info$sequence_path,
            batch_tag       = info$batch_tag
          )
          
          if (!is.null(meta_samples)) {
            keep_cols <- c(
              "kingdom", "phylum","class", "order", "family","genus","species", 
              "species_hypothesis_id", "batch_tag","asv_id_tag",
              intersect(names(one$percentage), meta_samples)
            )
            one$percentage <- one$percentage %>% dplyr::select(all_of(keep_cols))
          }
          
          results_list[[tag_in]] <- one
          k <- k + 1
          incProgress(0.9/nb, detail = paste("Batch", k, "of", nb))
        }
        
        new_pct <- dplyr::bind_rows(lapply(results_list, `[[`, "percentage"))
        new_seq <- dplyr::bind_rows(lapply(results_list, `[[`, "sequences"))
        
        if (!is.null(all_pct)) {
          all_pct <- dplyr::bind_rows(all_pct, new_pct)
          all_seq <- dplyr::bind_rows(all_seq, new_seq)
        } else {
          all_pct <- new_pct
          all_seq <- new_seq
        }
      }
      
      list(percentage = all_pct, sequences = all_seq)
    })
  })
  
  output$status <- renderText({
    req(all_results())
    "Processing complete."
  })
  
  observeEvent(all_results(), {
    showModal(modalDialog(title = "Done", "All batches have been processed.", easyClose = TRUE))
  })
  
  output$dl_pct <- downloadHandler(
    filename = function() "combined_percentage.xlsx",
    content = function(file){
      res <- combined_data(); req(res)
      openxlsx::write.xlsx(res$percentage, file)
    }
  )
  
  output$dl_seq <- downloadHandler(
    filename = function() "combined_sequences.xlsx",
    content = function(file){
      res <- combined_data(); req(res)
      openxlsx::write.xlsx(res$sequences, file)
    }
  )
  
  output$dl_seq_fasta <- downloadHandler(
    filename = function() "combined_sequences.fasta",
    content = function(file) {
      res <- combined_data(); req(res)
      seqs <- res$sequences
      con <- file(file, "w")
      apply(seqs, 1, function(r) {
        cat(">", r[["asv_id_tag"]], "\n", r[["sequence"]], "\n", file = con, sep = "")
      })
      close(con)
    }
  )
  
  unknown_df <- eventReactive(input$make_unknown, {
    res <- combined_data()
    req(res)
    
    lvl <- isolate(input$unknown_level)
    req(lvl)
    last_generated_level(lvl)
    
    d <- res$percentage
    
    if (!lvl %in% names(d)) {
      showModal(modalDialog(
        title = "Error",
        paste0("Column '", lvl, "' not found in combined percentage table."),
        easyClose = TRUE
      ))
      return(NULL)
    }
    
    d %>%
      dplyr::filter(
        tolower(.data[[lvl]]) %in% c("unknown", "not given")
      )
  })
  
  
  blast_cols <- c(
    "asv_id_tag","sacc","pident","length",
    "mismatch","gapopen","qstart","qend",
    "sstart","send","evalue","bitscore"
  )
  
  # Raw BLAST hits (new batches)
  blast_hits_all <- reactive({
    files <- input$blast_hits
    
    # Method 1: Upload BLAST CSV/XLSX
    if (!is.null(files)) {
      purrr::map_dfr(seq_len(nrow(files)), function(i) {
        fpath <- files$datapath[i]
        fname <- files$name[i]
        
        df <- if (grepl("\\.xlsx$", fname, ignore.case = TRUE)) {
          readxl::read_excel(fpath, col_names = blast_cols)
        } else {
          readr::read_csv(fpath, col_names = blast_cols, show_col_types = FALSE)
        }
        
        if (ncol(df) != length(blast_cols)) {
          stop(
            paste(
              "File", fname,
              "must have columns:",
              paste(blast_cols, collapse = ", ")
            )
          )
        }
        
        df %>%
          dplyr::mutate(
            pident = as.numeric(pident),
            evalue = as.numeric(evalue)
          ) %>%
          dplyr::mutate(source_file = fname)
      })
      
      # Method 2: No BLAST CSV, Upload a BLAST+taxonomy file
    } else {
      df <- blasthits_with_taxonomy()
      req(df)
      
      required <- c("asv_id_tag","sacc","pident","length",
                    "mismatch","gapopen","qstart","qend",
                    "sstart","send","evalue","bitscore")
      
      missing <- setdiff(required, names(df))
      if (length(missing) > 0) {
        stop(
          paste0(
            "BLAST+taxonomy file is missing columns: ",
            paste(missing, collapse = ", "),
            ". It must contain a full BLAST hit table."
          )
        )
      }
      
      df %>%
        dplyr::mutate(
          pident = as.numeric(pident),
          evalue = as.numeric(evalue)
        ) %>%
        dplyr::mutate(source_file = "blast_hits_with_taxonomy")
    }
  })
  
  # Stores uploaded BLAST+taxonomy
  blasthits_with_taxonomy <- reactiveVal(NULL)
  
  observeEvent(input$use_blasthits_with_tax, {
    req(input$blasthits_with_tax)
    
    tryCatch({
      fpath <- input$blasthits_with_tax$datapath
      fname <- input$blasthits_with_tax$name
      
      df <- if (grepl("\\.xlsx$", fname, ignore.case = TRUE)) {
        readxl::read_excel(fpath)
      } else {
        readr::read_csv(fpath, show_col_types = FALSE)
      }
      
      # Keep original column names for BLAST, but build taxonomy from lowercased
      original_cols <- names(df)
      names(df) <- tolower(names(df))
      
      # Taxonomy columns required
      tax_required <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")
      
      acc_col <- NULL
      possible_acc_cols <- c("sacc", "accession", "subject accession", "subject acc.ver", "subjectaccession")
      for (colname in possible_acc_cols) {
        if (colname %in% names(df)) {
          acc_col <- colname
          break
        }
      }
      
      if (is.null(acc_col)) {
        showModal(modalDialog(
          title = "Error: No Accession Column",
          paste0(
            "Could not find accession column. Columns: ",
            paste(names(df), collapse = ", "),
            ". Need one of: ",
            paste(possible_acc_cols, collapse = ", ")
          ),
          easyClose = TRUE
        ))
        return()
      }
      
      missing_tax <- setdiff(tax_required, names(df))
      if (length(missing_tax) > 0) {
        showModal(modalDialog(
          title = "Error: Missing Taxonomy Columns",
          paste0(
            "Missing: ", paste(missing_tax, collapse = ", "),
            ". Columns present: ", paste(names(df), collapse = ", ")
          ),
          easyClose = TRUE
        ))
        return()
      }
      
      names(df) <- original_cols
      blasthits_with_taxonomy(df)
      
      df_tax <- df
      names(df_tax) <- tolower(names(df_tax))
      
      new_tx <- df_tax %>%
        dplyr::transmute(
          accession = .data[[acc_col]],
          kingdom, phylum, class, order, family, genus, species
        ) %>%
        dplyr::filter(!is.na(accession), accession != "", accession != "NA") %>%
        dplyr::distinct(accession, .keep_all = TRUE)
      
      existing_cache <- taxonomy_cache()
      if (is.null(existing_cache)) {
        taxonomy_cache(new_tx)
        totalcached <- nrow(new_tx)
        newcount <- nrow(new_tx)
      } else {
        mergedcache <- dplyr::bind_rows(new_tx, existing_cache) %>%
          dplyr::distinct(accession, .keep_all = TRUE)
        taxonomy_cache(mergedcache)
        totalcached <- nrow(mergedcache)
        newcount <- nrow(new_tx)
      }
      
      showModal(modalDialog(
        title = "Success",
        HTML(paste0(
          "<b>Loaded ", newcount, " NEW accessions with taxonomy.</b><br>",
          "<b>Total accessions in cache: ", totalcached, "</b><br>",
          "Used accession column: ", acc_col, "<br><br>",
          "You can now filter BLAST hits and run Best Hit Assignments."
        )),
        easyClose = TRUE
      ))
      
    }, error = function(e) {
      showModal(modalDialog(
        title = "Error Loading File",
        paste0("Error: ", e$message, ". Check that your file has the correct format."),
        easyClose = TRUE
      ))
    })
  })
  
  # Filtered hits (works for both raw BLAST and BLAST+taxonomy)
  filtered_hits <- reactive({
    df <- blast_hits_all()
    req(df, nrow(df) > 0)
    
    minp <- input$min_pident
    maxe <- input$max_evalue
    
    if (is.null(maxe) || maxe == 0) {
      maxe <- Inf
    }
    
    df %>%
      dplyr::filter(
        pident >= minp,
        evalue <= maxe
      )
  })
  
  # Taxonomy table (from cache + NCBI if needed)
  taxonomy_table <- reactive({
    df <- filtered_hits()
    req(nrow(df) > 0)
    
    accs <- unique(df$sacc)
    accs <- accs[!is.na(accs)]
    accs <- accs[accs != ""]
    accs <- accs[accs != "NA"]
    req(length(accs) > 0)
    
    cache <- taxonomy_cache()
    if (is.null(cache)) {
      cache <- tibble::tibble(
        accession = character(),
        kingdom = character(), phylum = character(), class = character(),
        order = character(), family = character(), genus = character(), species = character()
      )
    }
    
    missing <- setdiff(accs, cache$accession)
    
    if (length(missing) > 0) {
      new_tx <- withProgress(message = paste("Fetching", length(missing), "taxonomies from NCBI..."), value = 0, {
        n <- length(missing)
        res <- vector("list", n)
        failed <- character()
        for (i in seq_along(missing)) {
          acc <- missing[[i]]
          result <- get_taxonomy_from_acc(acc)
          if (result$taxonomy_status[1] == "NCBI_lookup_failed") {
            failed <- c(failed, acc)
          }
          res[[i]] <- result
          if (i %% 10 == 0 || i == n) {
            incProgress(10/n, detail = sprintf("%d / %d (failed: %d)", i, n, length(failed)))
          }
        }
        dplyr::bind_rows(res)
      }) %>%
        clean_tax_with_incertae() %>%
        dplyr::select(accession, all_of(rank_order))
      
      cache <- dplyr::bind_rows(cache, new_tx) %>%
        dplyr::distinct(accession, .keep_all = TRUE)
      taxonomy_cache(cache)
    }
    
    dplyr::filter(taxonomy_cache(), accession %in% accs)
  })
  
  hitswithtaxonomy <- reactive({
    df <- filtered_hits()
    req(nrow(df) > 0)
    
    tx <- taxonomy_table()
    req(nrow(tx) > 0)
    
    df %>%
      dplyr::left_join(tx, by = c("sacc" = "accession"))
  })
  
  best_hit_per_asv <- eventReactive(input$run_best_hit, {
    withProgress(message = "Running Best Hit Assignments...", value = 0, {
      df_hits <- filtered_hits()
      req(nrow(df_hits) > 0)
      
      incProgress(0.2, detail = "Retrieving taxonomy...")
      tx <- taxonomy_table()
      req(nrow(tx) > 0)
      
      incProgress(0.6, detail = "Selecting best hit per ASV...")
      
      taxonomy_cols_to_drop <- c("kingdom", "phylum", "class", "order", 
                                 "family", "genus", "species")
      df_hits <- df_hits %>%
        dplyr::select(-any_of(taxonomy_cols_to_drop))
      
      htx <- df_hits %>%
        dplyr::left_join(tx, by = c("sacc" = "accession"))
      
      
      bh <- htx %>%
        dplyr::group_by(asv_id_tag) %>%
        dplyr::arrange(evalue, dplyr::desc(bitscore), .by_group = TRUE) %>%
        dplyr::slice(1) %>%
        dplyr::ungroup()
      
      incProgress(1, detail = "Done")
      bh
    })
  })
  
  output$dl_filtered_hits <- downloadHandler(
    filename = function() "filtered_blast_hits.xlsx",
    content = function(file) {
      df <- filtered_hits()
      req(df)
      openxlsx::write.xlsx(df, file)
    }
  )
  
  output$dl_taxonomy <- downloadHandler(
    filename = function() "taxonomy_for_accessions.xlsx",
    content = function(file) {
      tx <- taxonomy_table()
      req(nrow(tx) > 0)
      openxlsx::write.xlsx(tx, file)
    }
  )
  
  output$dl_best_hit_results <- downloadHandler(
    filename = function() "best_hit_assignments.xlsx",
    content = function(file) {
      bh <- best_hit_per_asv()
      req(nrow(bh) > 0)
      openxlsx::write.xlsx(bh, file)
    }
  )
  
  output$dl_top_taxa <- downloadHandler(
    filename = function() {
      paste0("top_taxa_", input$top_rank, "_", input$top_thresh, "pct.xlsx")
    },
    content = function(file) {
      tt <- top_taxa_table()
      req(tt)
      out <- tt$table
      types <- tt$types
      
      wb <- openxlsx::createWorkbook()
      openxlsx::addWorksheet(wb, "Top taxa")
      
      openxlsx::writeData(wb, "Top taxa", t(types), startRow = 1, colNames = FALSE)
      openxlsx::writeData(wb, "Top taxa", out, startRow = 2, colNames = TRUE)
      
      openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
    }
  )
  
  
  deepest_index <- function(df, prefix = "") {
    cols <- paste0(prefix, rank_order)
    present <- !is.na(df[cols]) & df[cols] != ""
    idx <- apply(present, 1, function(x) {
      if (!any(x)) return(0L)
      max(which(x))
    })
    idx
  }
  
  all_combined_after_blast <- eventReactive(input$run_all_combined, {
    bh <- best_hit_per_asv()
    req(nrow(bh) > 0)
    
    pct <- tryCatch({
      res <- combined_data()
      req(res)
      res$percentage
    }, error = function(e) {
      tibble::tibble(
        asv_id_tag = unique(bh$asv_id_tag),
        kingdom = NA_character_, phylum = NA_character_, class = NA_character_,
        order = NA_character_, family = NA_character_, genus = NA_character_,
        species = NA_character_, species_hypothesis_id = NA_character_,
        batchtag = NA_character_
      )
    })
    
    withProgress(message = "Combining BLAST with original table...", value = 0, {
      
      lvl <- input$reblast_level
      
      if (lvl == "custom") {
        f <- input$reblast_custom_fasta
        req(f)
        lines <- readLines(f$datapath, warn = FALSE)
        reblasted_asvs <- gsub("^>\\s*", "", lines[startsWith(lines, ">")])
        reblasted_asvs <- trimws(sapply(strsplit(reblasted_asvs, "\\s+"), `[`, 1))
      } else {
        reblasted_asvs <- pct %>%
          dplyr::filter(
            stringr::str_to_lower(.data[[lvl]]) %in% c("unknown", "not given") |
              is.na(.data[[lvl]]) | .data[[lvl]] == ""
          ) %>%
          dplyr::pull(asv_id_tag)
      }
      
      blast_tax <- bh %>%
        dplyr::select(asv_id_tag, all_of(rank_order)) %>%
        dplyr::rename_with(~ paste0("blast_", .x), all_of(rank_order))
      
      pct$asv_id_tag <- trimws(pct$asv_id_tag)
      bh$asv_id_tag  <- trimws(bh$asv_id_tag)
      joined <- pct %>% dplyr::left_join(blast_tax, by = "asv_id_tag")
      
      for (r in rank_order) {
        joined[[paste0("orig_", r)]] <- joined[[r]]
      }
      is_unknown <- function(x) {
        is.na(x) | x == "" | stringr::str_detect(stringr::str_to_lower(x), "unknown|not given")
      }
      
      find_deepest_rank <- function(row_values) {
        last_classified <- 0
        for (i in seq_along(row_values)) {
          if (!is_unknown(row_values[i])) {
            last_classified <- i
          }
        }
        return(last_classified)
      }
      
      unite_depths <- apply(joined[, rank_order], 1, find_deepest_rank)
      blast_rank_cols <- paste0("blast_", rank_order)
      blast_depths <- apply(joined[, blast_rank_cols], 1, find_deepest_rank)
      
      joined$unite_depth <- unite_depths
      joined$blast_depth <- blast_depths
      
      joined <- joined %>%
        dplyr::mutate(
          was_reblasted     = asv_id_tag %in% reblasted_asvs,
          has_blast_results = !is.na(joined$blast_kingdom) & joined$blast_kingdom != "" & !is_unknown(joined$blast_kingdom),
          blast_improved    = was_reblasted & has_blast_results & (joined$blast_depth > joined$unite_depth)
        )
      
      for (r in rank_order) {
        blast_col <- paste0("blast_", r)
        joined[[r]] <- dplyr::if_else(
          joined$blast_improved & 
            !is.na(joined[[blast_col]]) & 
            joined[[blast_col]] != "",
          joined[[blast_col]],
          joined[[r]]
        )
      }
      
      orig_cols <- paste0("orig_", rank_order)
      deepest_orig <- apply(joined[, orig_cols], 1, find_deepest_rank)
      
      joined$Database <- dplyr::case_when(
        joined$blast_improved ~ "BLAST ITS RefSeq",
        joined$was_reblasted  ~ "UNITE, was ReBLASTed",
        TRUE                  ~ "UNITE"
      )
    
      orig_matrix <- as.matrix(joined[, orig_cols])
      orig_rows   <- asplit(orig_matrix, 1) 
      
      joined$`UNITE best classification` <- ifelse(
        joined$blast_improved,
        mapply(function(row_vals, idx) {
          if (idx > 0) row_vals[[idx]] else NA_character_
        },
        orig_rows,
        deepest_orig),
        NA_character_
      )
      
      joined$Rank <- ifelse(
        joined$blast_improved,
        sapply(deepest_orig, function(idx) {
          if (idx > 0) rank_label[[rank_order[idx]]] else NA_character_
        }),
        NA_character_
      )
      
      taxonomy_cols <- c("kingdom", "phylum", "class", "order", "family", "genus", "species", "species_hypothesis_id")
      id_cols       <- c("batch_tag", "asv_id_tag")
      new_cols      <- c("Database", "UNITE best classification", "Rank")
      
      all_col_names <- names(joined)
      exclude_cols  <- c(id_cols, taxonomy_cols, new_cols,
                         paste0("blast_", rank_order), paste0("orig_", rank_order),
                         "unite_depth", "blast_depth", "was_reblasted", "blast_improved", "has_blast_results")
      sample_cols   <- setdiff(all_col_names, exclude_cols)
      
      joined %>%
        dplyr::select(
          all_of(id_cols),
          all_of(taxonomy_cols),
          all_of(new_cols),
          all_of(sample_cols)
        )
    })
  })
  
  
  output$dl_all_combined <- downloadHandler(
    filename = function() "all_combined_after_blast.xlsx",
    content = function(file) {
      df <- tryCatch({
        all_combined_after_blast()
      }, error = function(e) {
        cat("ERROR:", e$message, "\n")
        showModal(modalDialog(
          title = "Error",
          paste0("all_combined_after_blast failed: ", e$message),
          easyClose = TRUE
        ))
        return(NULL)
      })
      
      if (is.null(df)) {
        cat("df is NULL\n")
        stop("all_combined_after_blast returned NULL")
      }
      
      if (nrow(df) == 0) {
        cat("df has 0 rows\n")
        stop("all_combined_after_blast returned 0 rows")
      }
      
      cat("df has", nrow(df), "rows\n")
      openxlsx::write.xlsx(df, file)
    }
  )
  
  output$unknown_status <- renderText({
    req(unknown_df())
    lvl <- last_generated_level()
    paste("Unknown subset ready for", lvl)
  })
  
  output$dl_unknown <- downloadHandler(
    filename = function(){
      lvl <- last_generated_level()
      paste0("Unknowns_", lvl, ".xlsx")
    },
    content = function(file){
      df <- unknown_df(); req(df)
      openxlsx::write.xlsx(df, file)
    }
  )
  
  output$dl_unknown_seq <- downloadHandler(
    filename = function(){
      lvl <- last_generated_level()
      paste0("Unknowns_", lvl, "_sequences.fasta")
    },
    content = function(file){
      res <- combined_data(); req(res)
      unk <- unknown_df();    req(unk)
      seqs <- res$sequences %>%
        dplyr::semi_join(dplyr::select(unk, asv_id_tag), by = "asv_id_tag")
      if (nrow(seqs) == 0) { file.create(file); return() }
      con <- file(file, "w")
      apply(seqs, 1, function(r){
        r <- as.list(r)
        cat(">", r[["asv_id_tag"]], " ", r[["batch_tag"]], "\n",
            r[["sequence"]], "\n", file = con, sep = "")
      })
      close(con)
    }
  )
  
  
  output$dl_unknown_seq_batches <- downloadHandler(
    filename = function(){
      chunk <- input$chunk_size
      if (is.null(chunk) || chunk == 0) "unknowns_by_batch.zip"
      else paste0("unknowns_by_batch_", chunk, "per_file.zip")
    },
    content = function(file){
      res <- combined_data(); req(res)
      unk <- unknown_df();    req(unk)
      chunk_size <- input$chunk_size
      if (is.null(chunk_size)) chunk_size <- 0
      tmpdir    <- tempdir()
      batch_ids <- unique(unk$batch_tag)
      all_paths <- character(0)
      for (bt in batch_ids){
        this_unk <- unk[unk$batch_tag == bt, , drop = FALSE]
        seqs <- res$sequences %>%
          dplyr::semi_join(dplyr::select(this_unk, asv_id_tag), by = "asv_id_tag")
        n_seqs <- nrow(seqs)
        if (n_seqs == 0) next
        if (chunk_size == 0 || chunk_size >= n_seqs){
          fpath <- file.path(tmpdir, paste0("Unknowns_", bt, "_sequences.fasta"))
          con <- file(fpath, "w")
          apply(seqs, 1, function(r){
            r <- as.list(r)
            cat(">", r[["asv_id_tag"]], " ", r[["batch_tag"]], "\n",
                r[["sequence"]], "\n", file = con, sep = "")
          })
          close(con)
          all_paths <- c(all_paths, fpath)
        } else {
          n_chunks <- ceiling(n_seqs / chunk_size)
          for (chunk_num in seq_len(n_chunks)){
            start_idx  <- (chunk_num - 1) * chunk_size + 1
            end_idx    <- min(chunk_num * chunk_size, n_seqs)
            seqs_chunk <- seqs[start_idx:end_idx, , drop = FALSE]
            fpath <- file.path(tmpdir,
                               paste0("Unknowns_", bt, "_part", chunk_num,
                                      "_of_", n_chunks, "_sequences.fasta"))
            con <- file(fpath, "w")
            apply(seqs_chunk, 1, function(r){
              r <- as.list(r)
              cat(">", r[["asv_id_tag"]], " ", r[["batch_tag"]], "\n",
                  r[["sequence"]], "\n", file = con, sep = "")
            })
            close(con)
            all_paths <- c(all_paths, fpath)
          }
        }
      }
      if (length(all_paths) == 0){ file.create(file); return() }
      oldwd <- setwd(tmpdir)
      on.exit(setwd(oldwd), add = TRUE)
      zip(zipfile = file, files = basename(all_paths))
    }
  )
  
  
  output$dl_filtered_hits <- downloadHandler(
    filename = function() "filtered_blast_hits.xlsx",
    content = function(file) {
      df <- filtered_hits(); req(df)
      openxlsx::write.xlsx(df, file)
    }
  )
  
  output$dl_taxonomy <- downloadHandler(
    filename = function() "taxonomy_for_accessions.xlsx",
    content = function(file) {
      tx <- taxonomy_table()
      req(nrow(tx) > 0)
      openxlsx::write.xlsx(tx, file)
    }
  )
  
  # Load visualization data
  viz_data_loaded <- eventReactive(input$load_viz_data, {
    withProgress(message = "Loading data...", value = 0, {
      
      incProgress(0.3, detail = "Reading abundance data")
      
      if (input$viz_data_source == "combined") {
        
        df <- tryCatch(all_combined_after_blast(), error = function(e) {
          showModal(modalDialog(
            title = "Error",
            "Please generate combined BLAST results first in the BLAST tab!",
            easyClose = TRUE
          ))
          return(NULL)
        })
        req(df)
        
      } else {
        req(input$viz_upload)
        df <- readxl::read_excel(
          input$viz_upload$datapath,
          sheet = 1,
          guess_max = Inf,
          .name_repair = "minimal"
        )
        df <- as.data.frame(df, stringsAsFactors = FALSE)
        names(df) <- trimws(names(df))
        
        has_blast_cols <- all(c("Database", "UNITE best classification", "Rank") %in% names(df))
        exclude_cols <- if (has_blast_cols) {
          c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class", 
            "order", "family", "genus", "species", "species_hypothesis_id",
            "Database", "UNITE best classification", "Rank")
        } else {
          c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class", 
            "order", "family", "genus", "species", "species_hypothesis_id")
        }
        
        sample_cols_fix <- setdiff(names(df), exclude_cols)
        
        for (col in sample_cols_fix) {
          df[[col]][is.na(df[[col]]) | df[[col]] == "" | df[[col]] == "NA"] <- 0
          df[[col]] <- suppressWarnings(as.numeric(df[[col]]))
        }
        
        cat("Fixed", length(sample_cols_fix), "sample columns by replacing blanks with 0\n")
      }
      
      incProgress(0.6, detail = "Reading metadata")
      
      req(input$metadata)
      mpath <- input$metadata$datapath
      
      meta <- if (grepl("\\.xlsx$", mpath, ignore.case = TRUE)) {
        readxl::read_excel(mpath, sheet = 1, .name_repair = "minimal")
      } else {
        readr::read_csv(mpath, show_col_types = FALSE)
      }
      
      meta <- as.data.frame(meta, stringsAsFactors = FALSE)
      names(meta) <- trimws(names(meta))
      
      if (!("Sample ID" %in% names(meta))) {
        alt <- names(meta)[tolower(names(meta)) %in% c("sample id", "sample_id", "sampleid")]
        if (length(alt) == 1) names(meta)[names(meta) == alt] <- "Sample ID"
      }
      
      req("Sample ID" %in% names(meta))
      meta$`Sample ID` <- trimws(as.character(meta$`Sample ID`))
      
      incProgress(1, detail = "Done")
      list(abundance = df, metadata = meta)
      
    })
  })
  
  output$viz_data_status <- renderText({
    data <- viz_data_loaded()
    req(data)
    
    df <- data$abundance
    meta <- data$metadata
    
    has_blast_cols <- all(c("Database", "UNITE best classification", "Rank") %in% names(df))
    
    filetype <- if(has_blast_cols) "all_combined_after_blast" else "combined_percentage"
    
    exclude_cols <- if (has_blast_cols) {
      c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class", "order", "family", "genus", "species", "species_hypothesis_id",
        "Database", "UNITE best classification", "Rank")
    } else {
      c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class", "order", "family", "genus", "species", "species_hypothesis_id")
    }
    
    sample_cols <- setdiff(names(df), exclude_cols)
    sample_cols <- sample_cols[sapply(df[sample_cols], is.numeric)]
    
    meta_samples <- meta$`Sample ID`
    sample_cols <- intersect(sample_cols, meta_samples)
    
    if (!isTRUE(input$sample_type_all) &&
        !is.null(input$sample_type_filter) &&
        length(input$sample_type_filter) > 0) {
      
      if (!"Sample Type" %in% names(meta)) {
        warning("Metadata has no 'Sample Type' column; sample-type filter ignored.")
      } else {
        type_vec <- meta$`Sample Type`
        names(type_vec) <- meta$`Sample ID`
        
        keep_samples <- names(type_vec)[type_vec %in% input$sample_type_filter]
        sample_cols <- intersect(sample_cols, keep_samples)
      }
    }
    
    missing_samples <- setdiff(meta_samples, names(df))
    
    paste0(
      "File type: ", filetype, "\n",
      "ASVs: ", nrow(df), "\n",
      "Samples in data: ", length(sample_cols), "\n",
      "Samples in metadata: ", length(meta_samples), "\n",
      "Matched samples: ", length(sample_cols), "\n",
      if(length(missing_samples) > 0) paste0("\nMissing: ", paste(missing_samples, collapse = ", ")) else ""
    )
  })
  
  observe({
    data <- viz_data_loaded()
    req(data)
    areas <- unique(data$metadata$Area)
    areas <- areas[!is.na(areas)]
    
    updateSelectInput(session, "pie_specific_area", choices = areas)
    updateSelectInput(session, "barplot_specific_area", choices = areas)
    updateSelectInput(session, "heatmap_specific_area", choices = areas)
    updateSelectInput(session, "alpha_specific_area", choices = areas)
    updateSelectInput(session, "boxplot_specific_area", choices = areas)
    updateSelectInput(session, "ordination_specific_area", choices = areas)
    updateSelectInput(session, "clustering_specific_area", choices = areas)
    updateSelectInput(session, "permanova_specific_area", choices = areas)
    updateSelectInput(session, "phylum_specific_area", choices = areas)
    updateSelectInput(session, "top_taxa_specific_area", choices = areas)
    
    updateCheckboxGroupInput(session, "pie_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "barplot_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "heatmap_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "alpha_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "boxplot_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "ordination_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "clustering_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "permanova_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "phylum_multiple_areas", 
                             choices = areas, selected = areas)
    updateCheckboxGroupInput(session, "top_taxa_multiple_areas",
                             choices = areas, selected = areas)
  })
  
  observe({
    data <- viz_data_loaded()
    req(data)
    df <- data$abundance
    
    phyla <- sort(unique(df$phylum))
    phyla <- phyla[!is.na(phyla) & phyla != ""]
    updateSelectInput(session, "phylum_focus", choices = phyla)
  })
  
  observe({
    data <- viz_data_loaded()
    req(data)
    meta <- data$metadata
    
    if (!"Sample Type" %in% names(meta)) return()
    
    stypes <- sort(unique(meta$`Sample Type`))
    stypes <- stypes[!is.na(stypes) & stypes != ""]
    
    updateCheckboxGroupInput(
      session,
      "sample_type_filter",
      choices  = stypes,
      selected = stypes   
    )
  })
  
  # Prepare abundance matrix by rank
  prep_abundance_data <- reactive({
    data <- viz_data_loaded()
    req(data)
    
    df <- data$abundance
    meta <- data$metadata
    rank <- input$viz_rank
    
    # Identify if this is combined_percentage or all_combined_after_blast
    has_blast_cols <- all(c("Database", "UNITE best classification", "Rank") %in% names(df))
    
    if (has_blast_cols) {
      exclude_cols <- c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class", 
                        "order", "family", "genus", "species", "species_hypothesis_id",
                        "Database", "UNITE best classification", "Rank")
    } else {
      exclude_cols <- c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class", 
                        "order", "family", "genus", "species", "species_hypothesis_id")
    }
    
    sample_cols <- setdiff(names(df), exclude_cols)
    sample_cols <- sample_cols[sapply(df[sample_cols], is.numeric)]
    
    meta_samples <- meta$`Sample ID`
    sample_cols <- intersect(sample_cols, meta_samples)
    
    # Filter by selected sample types
    if (!is.null(input$sample_type_filter) &&
        length(input$sample_type_filter) > 0 &&
        "Sample Type" %in% names(meta)) {
      
      type_vec <- meta$`Sample Type`
      names(type_vec) <- meta$`Sample ID`
      
      keep_samples <- names(type_vec)[type_vec %in% input$sample_type_filter]
      sample_cols <- intersect(sample_cols, keep_samples)
    }
    
    for (col in sample_cols) {
      if (!is.numeric(df[[col]])) {
        warning(paste("Converting non-numeric column to numeric:", col))
        df[[col]] <- suppressWarnings(as.numeric(as.character(df[[col]])))
        df[[col]][is.na(df[[col]])] <- 0
      }
    }
    
    cat("Total samples in metadata:", length(meta_samples), "\n")
    cat("Numeric columns in abundance:", length(setdiff(names(df), exclude_cols)), "\n")
    cat("Samples in both files:", length(sample_cols), "\n")
    cat("Missing samples:", setdiff(meta_samples, names(df)), "\n")
    
    rank_order <- c("kingdom","phylum","class","order","family","genus","species")
    
    df_filtered <- df %>%
      dplyr::mutate(
        dplyr::across(dplyr::all_of(rank_order), ~ stringr::str_squish(as.character(.x)))
      ) %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::all_of(rank_order),
          ~ stringr::str_replace_all(
            .x,
            stringr::regex("\\bfam\\b\\s+incertae\\s+sedis\\b", ignore_case = TRUE),
            "Family Incertae Sedis"
          )
        )
      ) %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::all_of(rank_order),
          ~ stringr::str_replace_all(
            .x,
            stringr::regex("\\bincertae\\s+sedis\\b", ignore_case = TRUE),
            "Incertae Sedis"
          )
        )
      ) %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::all_of(rank_order),
          ~ dplyr::case_when(
            is.na(.) | . == "" ~ "Inconclusive Taxonomic Rank",
            stringr::str_detect(stringr::str_to_lower(.), "^unknown") ~ "Inconclusive Taxonomic Rank",
            stringr::str_detect(stringr::str_to_lower(.), "not given") ~ "Inconclusive Taxonomic Rank",
            TRUE ~ .
          )
        )
      )
    
    if (isTRUE(input$exclude_inconclusive)) {
      df_filtered <- df_filtered %>%
        dplyr::filter(.data[[rank]] != "Inconclusive Taxonomic Rank")
    }
    
    agg <- df_filtered %>%
      dplyr::group_by(.data[[rank]]) %>%
      dplyr::summarise(dplyr::across(all_of(sample_cols), ~sum(., na.rm = TRUE))) %>%
      dplyr::ungroup()
    
    list(
      abundance = agg,
      sample_cols = sample_cols,
      metadata = meta,
      rank = rank,
      df_filtered = df_filtered,
      df_original = df
    )
  })
  
  top_taxa_table <- eventReactive(input$generate_top_taxa, {
    data <- viz_data_loaded()
    req(data)
    
    df <- data$abundance
    meta <- data$metadata
    rank <- input$top_rank
    thresh_prop <- input$top_thresh / 100
    
    has_blast_cols <- all(c("Database", "UNITE best classification", "Rank") %in% names(df))
    if (has_blast_cols) {
      exclude_cols <- c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class",
                        "order", "family", "genus", "species", "species_hypothesis_id",
                        "Database", "UNITE best classification", "Rank")
    } else {
      exclude_cols <- c("batch_tag", "asv_id_tag", "kingdom", "phylum", "class",
                        "order", "family", "genus", "species", "species_hypothesis_id")
    }
    
    sample_cols <- setdiff(names(df), exclude_cols)
    sample_cols <- sample_cols[sapply(df[sample_cols], is.numeric)]
    
    meta_samples <- meta$`Sample ID`
    sample_cols <- intersect(sample_cols, meta_samples)
    
    if (input$top_taxa_area == "specific" && !is.null(input$top_taxa_specific_area)) {
      sample_subset <- meta$`Sample ID`[meta$Area == input$top_taxa_specific_area]
      sample_cols <- intersect(sample_cols, sample_subset)
      if (length(sample_cols) == 0) {
        stop(paste("No samples found for area:", input$top_taxa_specific_area))
      }
    } else if (input$top_taxa_area == "multiple" && !is.null(input$top_taxa_multiple_areas)) {
      sample_subset <- meta$`Sample ID`[meta$Area %in% input$top_taxa_multiple_areas]
      sample_cols <- intersect(sample_cols, sample_subset)
      if (length(sample_cols) == 0) {
        stop(paste("No samples found for areas:", paste(input$top_taxa_multiple_areas, collapse = ", ")))
      }
    }
    
    if (!is.null(input$sample_type_filter) &&
        length(input$sample_type_filter) > 0 &&
        "Sample Type" %in% names(meta)) {
      
      type_vec <- meta$`Sample Type`
      names(type_vec) <- meta$`Sample ID`
      keep_samples <- names(type_vec)[type_vec %in% input$sample_type_filter]
      sample_cols <- intersect(sample_cols, keep_samples)
    }
    
    rank_order <- c("kingdom","phylum","class","order","family","genus","species")
    
    df_filtered <- df %>%
      dplyr::mutate(
        dplyr::across(dplyr::all_of(rank_order), ~ stringr::str_squish(as.character(.x)))
      ) %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::all_of(rank_order),
          ~ dplyr::case_when(
            is.na(.) | . == "" ~ "Inconclusive Taxonomic Rank",
            stringr::str_detect(stringr::str_to_lower(.), "^unknown") ~ "Inconclusive Taxonomic Rank",
            stringr::str_detect(stringr::str_to_lower(.), "not given") ~ "Inconclusive Taxonomic Rank",
            TRUE ~ .
          )
        )
      ) %>%
      dplyr::filter(.data[[rank]] != "Inconclusive Taxonomic Rank")
    
    agg <- df_filtered %>%
      dplyr::group_by(.data[[rank]]) %>%
      dplyr::summarise(dplyr::across(all_of(sample_cols), ~sum(., na.rm = TRUE))) %>%
      dplyr::ungroup()
    
    mat <- as.matrix(agg[, sample_cols, drop = FALSE])
    mat[is.na(mat)] <- 0
    col_sums <- colSums(mat)
    nonzero <- col_sums > 0
    mat[, nonzero] <- sweep(mat[, nonzero, drop = FALSE],
                            2, col_sums[nonzero], "/")
    
    keep <- apply(mat, 1, function(x) any(x >= thresh_prop))
    if (!any(keep)) return(NULL)
    mat_filt <- mat[keep, , drop = FALSE]
    mat_filt[mat_filt < thresh_prop] <- NA
    
    out <- as.data.frame(mat_filt)
    out <- cbind(Taxon = agg[[rank]][keep], out)
    
    sample_types <- meta$`Sample Type`[match(sample_cols, meta$`Sample ID`)]
    type_row <- c("Sample_Type", sample_types)
    
    list(table = out, types = type_row)
    
  })
  
  get_colors <- function(n, labels = NULL) {
    base_cols <- c(
      RColorBrewer::brewer.pal(8, "Dark2"),
      RColorBrewer::brewer.pal(8, "Set1"),
      RColorBrewer::brewer.pal(8, "Accent")
    )
    base_cols <- unique(base_cols)
    
    if (!is.null(labels)) {
      cols <- character(length(labels))
      incon_idx <- grepl("Inconclusive", labels, ignore.case = TRUE)
      others_idx <- grepl("Others", labels, ignore.case = TRUE)
      cols[incon_idx] <- INCONCLUSIVE_COLOUR
      cols[others_idx] <- OTHERS_COLOUR
      remaining_idx <- !incon_idx & !others_idx
      n_remaining <- sum(remaining_idx)
      if (n_remaining > 0) {
        pal <- colorRampPalette(base_cols)(n_remaining)
        cols[remaining_idx] <- pal
      }
      names(cols) <- labels
      return(cols)
    }
    colorRampPalette(base_cols)(n)
  }
  
  get_phylum_colors <- function(phyla) {
    fixed_palette <- c(
      "Ascomycota"        = "#E41A1C",
      "Basidiomycota"     = "#377EB8",
      "Chytridiomycota"   = "#4DAF4A",
      "Mucoromycota"      = "#FF7F00",
      "Mortierellomycota" = "#984EA3",
      "Rozellomycota"     = "#A65628",
      "Blastocladiomycota"= "#F781BF",
      "Zoopagomycota"     = "#999999",
      "Glomeromycota"     = "#FFFF33"
    )
    cols <- character(length(phyla))
    names(cols) <- phyla
    for (p in phyla) {
      if (p %in% names(fixed_palette)) {
        cols[p] <- fixed_palette[p]
      } else if (grepl("Inconclusive", p, ignore.case = TRUE)) {
        cols[p] <- "#696969"
      } else if (grepl("Others", p, ignore.case = TRUE)) {
        cols[p] <- "#D3D3D3"
      } else {
        cols[p] <- colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(length(phyla))[which(phyla == p)]
      }
    }
    cols
  }
  
  generate_phylum_pie <- function(data) {
    tryCatch({
      df_orig <- data$df_original
      sample_cols <- data$sample_cols
      meta <- data$metadata
      req(input$phylum_focus)
      
      level <- input$phylum_report_level
      threshold <- input$phylum_threshold / 100
      
      rank_order <- c("kingdom","phylum","class","order","family","genus","species")
      
      df_orig <- df_orig %>%
        dplyr::mutate(
          dplyr::across(dplyr::all_of(rank_order), ~ stringr::str_squish(as.character(.x)))
        ) %>%
        dplyr::mutate(
          dplyr::across(
            dplyr::all_of(rank_order),
            ~ stringr::str_replace_all(
              .x,
              stringr::regex("\\bfam\\b\\s+incertae\\s+sedis\\b", ignore_case = TRUE),
              "Family Incertae Sedis"
            )
          )
        ) %>%
        dplyr::mutate(
          dplyr::across(
            dplyr::all_of(rank_order),
            ~ stringr::str_replace_all(
              .x,
              stringr::regex("\\bincertae\\s+sedis\\b", ignore_case = TRUE),
              "Incertae Sedis"
            )
          )
        ) %>%
        dplyr::mutate(
          dplyr::across(
            dplyr::all_of(rank_order),
            ~ dplyr::case_when(
              is.na(.) | . == "" ~ "Inconclusive Taxonomic Rank",
              stringr::str_detect(stringr::str_to_lower(.), "^unknown") ~ "Inconclusive Taxonomic Rank",
              stringr::str_detect(stringr::str_to_lower(.), "not given") ~ "Inconclusive Taxonomic Rank",
              TRUE ~ .
            )
          )
        )
      
      # Filter by area
      if (input$phylum_area == "specific" && !is.null(input$phylum_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$phylum_specific_area]
        sample_cols_filtered <- intersect(sample_cols, sample_subset)
        if(length(sample_cols_filtered) == 0) {
          stop(paste("No samples found for area:", input$phylum_specific_area))
        }
        title_suffix <- paste("(", input$phylum_specific_area, ")")
      } else if (input$phylum_area == "multiple" && !is.null(input$phylum_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$phylum_multiple_areas]
        sample_cols_filtered <- intersect(sample_cols, sample_subset)
        if(length(sample_cols_filtered) == 0) {
          stop(paste("No samples found for areas:", paste(input$phylum_multiple_areas, collapse = ", ")))
        }
        title_suffix <- paste("(", paste(input$phylum_multiple_areas, collapse = ", "), ")")
      } else {
        sample_cols_filtered <- sample_cols
        title_suffix <- "(All areas)"
      }
      
      # Filter the phylum data first
      df_phylum <- df_orig %>%
        dplyr::filter(phylum == input$phylum_focus)
      
      if(nrow(df_phylum) == 0) {
        stop(paste("No ASVs found for phylum:", input$phylum_focus))
      }
      
      if (isTRUE(input$exclude_inconclusive)) {
        df_phylum <- df_phylum %>%
          dplyr::filter(.data[[level]] != "Inconclusive Taxonomic Rank")
      }
      
      if(nrow(df_phylum) == 0) {
        stop("No data remaining after filtering inconclusive taxa")
      }
      
      # Aggregate by the selected level
      agg <- df_phylum %>%
        dplyr::group_by(.data[[level]]) %>%
        dplyr::summarise(dplyr::across(dplyr::all_of(sample_cols_filtered), sum, na.rm = TRUE)) %>%
        dplyr::ungroup()
      
      mat <- as.matrix(agg[, sample_cols_filtered, drop = FALSE])
      rownames(mat) <- agg[[level]]
      mat[is.na(mat)] <- 0
    
      totals <- rowSums(mat)
      totals <- totals[totals > 0]
      
      if(length(totals) == 0) {
        stop("No abundance data for selected phylum in these samples")
      }
  
      totals_rel <- totals / sum(totals)
      below_threshold <- totals_rel < threshold
      
      if (any(below_threshold)) {
        others_total <- sum(totals[below_threshold])
        others_count <- sum(below_threshold)
        totals_keep <- totals[!below_threshold]
        
        others_label <- paste0("Others (< ", input$phylum_threshold, "%, n=", others_count, ")")
        totals_final <- c(totals_keep, setNames(others_total, others_label))
      } else {
        totals_final <- totals
      }
      
      totals_final <- sort(totals_final, decreasing = TRUE)
      pct <- round(totals_final / sum(totals_final) * 100, 1)
      labels <- rep("", length(totals_final))
      pie_cols <- get_colors(length(totals_final), names(totals_final))
      
      n_items <- length(totals_final)
      legend_ncol <- if (n_items <= 15) 1 else if (n_items <= 35) 2 else 3
      legend_cex <- if (n_items <= 20) 0.7 else if (n_items <= 40) 0.55 else 0.45
      
      layout(matrix(c(1, 2), 1, 2), widths = c(0.6, 0.4))
      
      par(mar = c(1, 1, 3, 1))
      pie(totals_final, labels = labels, col = pie_cols, border = "white",
          main = paste(input$phylum_focus, "-", tools::toTitleCase(level), "Breakdown", title_suffix),
          cex.main = 1.3)
      
      par(mar = c(1, 0, 3, 1))
      plot.new()
      legend_labels <- paste0(names(totals_final), " (", pct, "%)")
      legend("left", legend = legend_labels, fill = pie_cols, 
             cex = legend_cex, bty = "n", ncol = legend_ncol,
             title = paste("n =", length(sample_cols_filtered), "samples"))
      
      par(mfrow = c(1, 1))
      layout(1)
      
    }, error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error generating phylum plot:\n", e$message), 
           col = "red", cex = 1.2)
    })
  }
 
  current_plot <- eventReactive(input$generate_plot, {
    data <- prep_abundance_data()
    req(data)
    plot_type <- input$viz_plot_type
    
    if (plot_type == "pie") {
      generate_pie_chart(data)
    } else if (plot_type == "barplot") {
      generate_barplot(data)
    } else if (plot_type == "heatmap") {
      return(list(type = "heatmap", data = data))
    } else if (plot_type == "clustering") {
      generate_clustering(data)
    } else if (plot_type == "pca") {
      generate_pca(data)
    } else if (plot_type == "nmds") {
      generate_nmds(data)
    } else if (plot_type == "alpha diversity") {
      generate_alpha_diversity(data)
    } else if (plot_type == "boxplot") {
      generate_beta_boxplot(data)
    } else if (plot_type == "phylum") {
      generate_phylum_pie(data)  
    }
  })
  
  output$main_plot <- renderPlot({
    plot_obj <- current_plot()
    if (is.list(plot_obj) && !is.null(plot_obj$type) && plot_obj$type == "heatmap") {
      hm <- generate_heatmap(plot_obj$data)
      grid::grid.newpage()          
      grid::grid.draw(hm$gtable)   
    }else {
      plot_obj
    }
  }, height = function() {
    if (!is.null(input$viz_plot_type) && input$viz_plot_type == "heatmap") {
      if (!is.null(input$heatmap_level) && input$heatmap_level == "sample") {
        data <- tryCatch({
          prep_abundance_data()
        }, error = function(e) NULL)
        
        if (!is.null(data)) {
          sample_cols <- data$sample_cols
          
          if (!is.null(input$heatmap_area)) {
            meta <- data$metadata
            if (input$heatmap_area == "specific" && !is.null(input$heatmap_specific_area)) {
              sample_subset <- meta$`Sample ID`[meta$Area == input$heatmap_specific_area]
              sample_cols <- intersect(sample_cols, sample_subset)
            } else if (input$heatmap_area == "multiple" && !is.null(input$heatmap_multiple_areas)) {
              sample_subset <- meta$`Sample ID`[meta$Area %in% input$heatmap_multiple_areas]
              sample_cols <- intersect(sample_cols, sample_subset)
            }
          }
          
          n_samples <- length(sample_cols)
          return(max(800, min(3000, n_samples * 15)))
        }
      }
      return(700)
    }
    600
  })
  
  # PIE CHART PLOT
  generate_pie_chart <- function(data) {
    tryCatch({
      agg <- data$abundance
      sample_cols <- data$sample_cols
      rank <- data$rank
      meta <- data$metadata
      threshold <- input$pie_threshold / 100
      
      if(length(sample_cols) == 0) {
        stop("No matching samples found between abundance data and metadata")
      }
      
      if (input$pie_area == "specific" && !is.null(input$pie_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$pie_specific_area]
        sample_cols_filtered <- intersect(sample_cols, sample_subset)
        if(length(sample_cols_filtered) == 0) {
          stop(paste("No samples found for area:", input$pie_specific_area))
        }
        title_suffix <- input$pie_specific_area
      } else if (input$pie_area == "multiple" && !is.null(input$pie_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$pie_multiple_areas]
        sample_cols_filtered <- intersect(sample_cols, sample_subset)
        if(length(sample_cols_filtered) == 0) {
          stop(paste("No samples found for areas:", paste(input$pie_multiple_areas, collapse = ", ")))
        }
        title_suffix <- paste(input$pie_multiple_areas, collapse = ", ")
      } else {
        sample_cols_filtered <- sample_cols
        title_suffix <- "All areas"
      }
      
      mat <- as.matrix(agg[, sample_cols_filtered, drop = FALSE])
      rownames(mat) <- agg[[rank]]
      mat[is.na(mat)] <- 0
      
      totals <- rowSums(mat)
      totals <- totals[totals > 0]
      
      if(length(totals) == 0) {
        stop("No abundance data for selected samples")
      }
      
      totals_rel <- totals / sum(totals)
      below_threshold <- totals_rel < threshold
      
      if (any(below_threshold)) {
        others_total <- sum(totals[below_threshold])
        others_count <- sum(below_threshold)
        totals_keep <- totals[!below_threshold]
        others_label <- paste0("Others (< ", input$pie_threshold, "%, n=", others_count, ")")
        totals_final <- c(totals_keep, setNames(others_total, others_label))
      } else {
        totals_final <- totals
      }
      
      totals_final <- sort(totals_final, decreasing = TRUE)
      pct <- round(totals_final / sum(totals_final) * 100, 3)
      labels <- rep("", length(totals_final))
      
      pie_cols <- if (rank == "phylum") {
        get_phylum_colors(names(totals_final))
      } else {
        get_colors(length(totals_final), names(totals_final))
      }
      
      n_items <- length(totals_final)
      legend_ncol <- if (n_items <= 15) 1 else if (n_items <= 35) 2 else 3
      legend_cex <- if (n_items <= 20) 0.7 else if (n_items <= 40) 0.55 else 0.45
      
      title_line1 <- paste0(tools::toTitleCase(rank), " Composition")
      title_line2 <- paste0("(", title_suffix, ")")
      title_text <- paste0(title_line1, "\n", title_line2)
      title_cex <- if (nchar(title_line2) > 60) 0.85 else 1.1
      
      layout(matrix(c(1, 2), 1, 2), widths = c(0.6, 0.4))
      
      par(mar = c(2, 1, 3, 1)) 
      pie(totals_final, labels = labels, col = pie_cols, border = "white",
          main = title_text,
          cex.main = title_cex)
      
      par(mar = c(1, 0, 3, 1))
      plot.new()
      legend_labels <- paste0(names(totals_final), " (", pct, "%)")
      legend("left", legend = legend_labels, fill = pie_cols, 
             cex = legend_cex, bty = "n", ncol = legend_ncol,
             title = paste("n =", length(sample_cols_filtered), "samples"))
      
      par(mfrow = c(1, 1))
      layout(1)
      
    }, error = function(e) {
      plot.new()
      text(0.5, 0.5, paste("Error generating plot:\n", e$message), 
           col = "red", cex = 1.2)
    })
  }
  
  
  # BARPLOT 
  generate_barplot <- function(data) {
    tryCatch({
      agg  <- data$abundance
      sample_cols <- data$sample_cols
      rank <- data$rank
      meta <- data$metadata
      
      if (length(sample_cols) == 0) {
        stop("No matching samples found between abundance data and metadata")
      }
      
      # Filter by area
      if (input$barplot_area == "specific" && !is.null(input$barplot_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$barplot_specific_area]
        sample_cols_filtered <- intersect(sample_cols, sample_subset)
        if (length(sample_cols_filtered) == 0) {
          stop(paste("No samples found for area:", input$barplot_specific_area))
        }
        title_suffix <- paste0("\n(", input$barplot_specific_area, ")")
        
      } else if (input$barplot_area == "multiple" && !is.null(input$barplot_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$barplot_multiple_areas]
        sample_cols_filtered <- intersect(sample_cols, sample_subset)
        if (length(sample_cols_filtered) == 0) {
          stop(paste("No samples found for areas:", paste(input$barplot_multiple_areas, collapse = ", ")))
        }
        title_suffix <- paste0("\n(", paste(input$barplot_multiple_areas, collapse = ", "), ")")
        
      } else {
        sample_cols_filtered <- sample_cols
        title_suffix <- "(All areas)"
      }
      
      # Matrix and basic filtering
      mat <- as.matrix(agg[, sample_cols_filtered, drop = FALSE])
      mat[is.na(mat)] <- 0
      rownames(mat) <- agg[[rank]]
      
      taxa_sums <- rowSums(mat)
      mat <- mat[taxa_sums > 0, , drop = FALSE]
      
      if (nrow(mat) == 0) {
        stop("No abundance data for selected samples")
      }
      
      mat_rel <- mat * 100
      
      # Remove inconclusive if requested
      if (isTRUE(input$exclude_inconclusive)) {
        inconc_idx <- rownames(mat_rel) == "Inconclusive Taxonomic Rank"
        if (any(inconc_idx, na.rm = TRUE)) {
          mat_rel <- mat_rel[!inconc_idx, , drop = FALSE]
        }
      }
      
      df_plot <- as.data.frame(mat_rel) %>%
        tibble::rownames_to_column("Taxon") %>%
        tidyr::pivot_longer(-Taxon, names_to = "Sample", values_to = "Abundance")
      
      # Apply threshold per sample for "Others"
      thr <- input$barplot_threshold
      if (!is.null(thr) && is.finite(thr) && thr > 0) {
        df_plot <- df_plot %>%
          dplyr::mutate(
            Taxon = ifelse(Abundance < thr, "Others", Taxon)
          )
      }
      
      # Add sample type from metadata
      df_plot <- df_plot %>%
        dplyr::left_join(
          meta %>% dplyr::select(`Sample ID`, `Sample Type`),
          by = c("Sample" = "Sample ID")
        )
      
      df_plot$Sample <- factor(
        df_plot$Sample,
        levels = gtools::mixedsort(unique(df_plot$Sample))
      )
      
      taxa_list   <- unique(df_plot$Taxon)
      n_taxa      <- length(taxa_list)
      taxa_colors <- get_colors(n_taxa, taxa_list)
      
      legend_ncol <- if (n_taxa <= 20) 1 else if (n_taxa <= 50) 2 else if (n_taxa <= 100) 3 else 4
      
      # Sample-type levels for outlines
      sample_type_levels <- unique(df_plot$`Sample Type`)
      sample_type_levels <- sample_type_levels[!is.na(sample_type_levels)]
  
      outline_cols <- get_colors(length(sample_type_levels), sample_type_levels)
      
      if (isTRUE(input$barplot_show_sample_type)) {
       
        total_by_sample <- df_plot %>%
          dplyr::group_by(Sample, `Sample Type`) %>%
          dplyr::summarise(Total = sum(Abundance), .groups = "drop")
        
        p <- ggplot2::ggplot() +
          ggplot2::geom_col(
            data = df_plot,
            ggplot2::aes(x = Sample, y = Abundance, fill = Taxon),
            position = "stack",
            width    = 0.9,
            colour   = NA
          ) +
          ggplot2::geom_col(
            data = total_by_sample,
            ggplot2::aes(x = Sample, y = Total, colour = `Sample Type`),
            fill  = NA,
            width = 0.9,
            size  = 0.7
          ) +
          ggplot2::scale_fill_manual(values = taxa_colors) +
          ggplot2::scale_colour_manual(
            values       = outline_cols,
            name         = "Sample type",
            na.translate = FALSE
          ) +
          ggplot2::labs(
            title = paste("Taxonomic Composition -", tools::toTitleCase(rank), title_suffix),
            x = "Sample", y = "Relative Abundance (%)", fill = tools::toTitleCase(rank)
          ) +
          ggplot2::theme_minimal(base_size = 16) +
          ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 10),
            axis.text.y = ggplot2::element_text(size = 14),
            axis.title  = ggplot2::element_text(size = 16, face = "bold"),
            legend.position = "right",
            legend.text     = ggplot2::element_text(size = 7),
            legend.title    = ggplot2::element_text(size = 10, face = "bold"),
            legend.key.size = ggplot2::unit(0.4, "cm"),
            plot.title      = ggplot2::element_text(hjust = 0.5, face = "bold", size = 20),
            plot.margin     = ggplot2::unit(c(0.5, 0.5, 0.5, 0.5), "cm")
          ) +
          ggplot2::guides(
            fill   = ggplot2::guide_legend(ncol = legend_ncol),
            colour = ggplot2::guide_legend(override.aes = list(fill = NA))
          )
        
      } else {
        
        # No outline (no sample type information)
        p <- ggplot2::ggplot(
          df_plot,
          ggplot2::aes(x = Sample, y = Abundance, fill = Taxon)
        ) +
          ggplot2::geom_col(position = "stack", width = 0.9) +
          ggplot2::scale_fill_manual(values = taxa_colors) +
          ggplot2::labs(
            title = paste("Taxonomic Composition -", tools::toTitleCase(rank), title_suffix),
            x = "Sample", y = "Relative Abundance (%)", fill = tools::toTitleCase(rank)
          ) +
          ggplot2::theme_minimal(base_size = 16) +
          ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 10),
            axis.text.y = ggplot2::element_text(size = 14),
            axis.title  = ggplot2::element_text(size = 16, face = "bold"),
            legend.position = "right",
            legend.text     = ggplot2::element_text(size = 7),
            legend.title    = ggplot2::element_text(size = 10, face = "bold"),
            legend.key.size = ggplot2::unit(0.4, "cm"),
            plot.title      = ggplot2::element_text(hjust = 0.5, face = "bold", size = 20),
            plot.margin     = ggplot2::unit(c(0.5, 0.5, 0.5, 0.5), "cm")
          ) +
          ggplot2::guides(
            fill = ggplot2::guide_legend(ncol = legend_ncol)
          )
      }
      
      return(p)
    }, error = function(e) {
      ggplot2::ggplot() + 
        ggplot2::annotate(
          "text", x = 0.5, y = 0.5, 
          label = paste("Error generating plot:\n", e$message),
          color = "red", size = 6
        ) +
        ggplot2::theme_void()
    })
  }
  
  #Beta heatmap
  generate_heatmap <- function(data) {
    agg <- data$abundance
    sample_cols <- data$sample_cols
    meta <- data$metadata
    rank_col <- data$rank
    level <- input$heatmap_level
    show_values <- input$heatmap_show_values  
    
    if (length(sample_cols) == 0) {
      stop("No matching samples found")
    }
    
    # Area filtering
    if (input$heatmap_area == "specific" && !is.null(input$heatmap_specific_area)) {
      sample_subset <- meta$`Sample ID`[meta$Area == input$heatmap_specific_area]
      sample_cols <- intersect(sample_cols, sample_subset)
      if (length(sample_cols) == 0) {
        stop(paste("No samples found for area:", input$heatmap_specific_area))
      }
      title_suffix <- paste(" (", input$heatmap_specific_area, ")")
    } else if (input$heatmap_area == "multiple" && !is.null(input$heatmap_multiple_areas)) {
      sample_subset <- meta$`Sample ID`[meta$Area %in% input$heatmap_multiple_areas]
      sample_cols <- intersect(sample_cols, sample_subset)
      if (length(sample_cols) == 0) {
        stop(paste("No samples found for areas:", paste(input$heatmap_multiple_areas, collapse = ", ")))
      }
      title_suffix <- paste(" (", paste(input$heatmap_multiple_areas, collapse = ", "), ")")
    } else {
      title_suffix <- ""
    }
    
    mat <- as.matrix(agg[, sample_cols, drop = FALSE])
    mat[is.na(mat)] <- 0
    rownames(mat) <- agg[[rank_col]]
    
    if (level == "area") {
      
      # AREA LEVEL
      areas <- meta$Area[match(colnames(mat), meta$`Sample ID`)]
      areas[is.na(areas)] <- "Unknown"
      unique_areas <- unique(areas)
      
      mat_by_area <- matrix(0, nrow = nrow(mat), ncol = length(unique_areas))
      rownames(mat_by_area) <- rownames(mat)
      colnames(mat_by_area) <- unique_areas
      
      for (area in unique_areas) {
        area_samples <- colnames(mat)[areas == area]
        if (length(area_samples) == 1) {
          mat_by_area[, area] <- mat[, area_samples]
        } else {
          mat_by_area[, area] <- rowSums(mat[, area_samples, drop = FALSE])
        }
      }
      
      dist_mat <- vegan::vegdist(t(mat_by_area), method = "bray")
      dist_df <- as.matrix(dist_mat)
      n_areas <- ncol(mat_by_area)
      fontsize_number <- if (n_areas <= 8) 15 else if (n_areas <= 12) 12 else if (n_areas <= 15) 10 else 8
      
      p <- pheatmap::pheatmap(
        dist_df,
        color = colorRampPalette(c("blue", "white", "red"))(100),
        breaks = seq(0, 1, length.out = 101),
        display_numbers = show_values,
        number_format = "%.2f",
        number_color    = "black",
        fontsize = 10,
        fontsize_row = 10,
        fontsize_col = 10,
        fontsize_number = fontsize_number,
        main = paste("Beta Diversity Heatmap by Area (Bray-Curtis)", title_suffix),
        silent = TRUE
      )
      
      return(p)
      
    } else {
      
      # SAMPLE LEVEL
      dist_mat <- vegan::vegdist(t(mat), method = "bray")
      dist_df <- as.matrix(dist_mat)
      sample_names <- colnames(mat)
      
      areas <- meta$Area[match(sample_names, meta$`Sample ID`)]
      areas[is.na(areas)] <- "Unknown"
      
      sample_types <- meta$`Sample Type`[match(sample_names, meta$`Sample ID`)]
      sample_types[is.na(sample_types)] <- "Unknown"
      
      annotation_df <- data.frame(
        Area = areas,
        SampleType = sample_types,
        row.names = sample_names
      )
      
      area_colors <- get_colors(length(unique(areas)))
      names(area_colors) <- unique(areas)
      
      unique_types <- unique(sample_types)
      type_colors <- get_colors(length(unique_types))
      names(type_colors) <- unique_types
      
      n_samples <- length(sample_names)
      
      if (n_samples > 30) {
        fontsize        <- 12; fontsize_row <- 5;  fontsize_col <- 5;  fontsize_number <- 5
      } else if (n_samples > 25) {
        fontsize        <- 12; fontsize_row <- 6; fontsize_col <- 6; fontsize_number <- 6
      } else if (n_samples > 15) {
        fontsize        <- 12; fontsize_row <- 8; fontsize_col <- 8; fontsize_number <- 8
      } else if (n_samples > 10) {
        fontsize        <- 12; fontsize_row <- 10; fontsize_col <- 10; fontsize_number <- 10
      } else {
        fontsize        <- 12; fontsize_row <- 12; fontsize_col <- 12; fontsize_number <- 12
      }
      
      
      show_vals <- if (n_samples > 50) FALSE else show_values
      
      p <- pheatmap::pheatmap(
        dist_df,
        color = colorRampPalette(c("blue", "white", "red"))(100),
        breaks = seq(0, 1, length.out = 101),
        annotation_row = annotation_df,
        annotation_col = annotation_df,
        annotation_colors = list(Area = area_colors, SampleType = type_colors),
        display_numbers = show_vals,
        number_format = "%.2f",
        number_color    = "black",
        fontsize = fontsize,
        fontsize_row = fontsize_row,
        fontsize_col = fontsize_col,
        fontsize_number = fontsize_number,
        main = paste("Beta Diversity Heatmap by Sample (Bray-Curtis)", title_suffix),
        cellwidth = NA,
        cellheight = NA,
        silent = TRUE
      )
      return(p)
    }
  }
  
  # ALPHA DIVERSITY PLOTS
  generate_alpha_diversity <- function(data){
    tryCatch({
      df_orig <- data$df_original
      sample_cols <- data$sample_cols
      meta <- data$metadata
      metric <- input$alpha_metric
      
      if(length(sample_cols) == 0) {
        stop("No matching samples found")
      }
      
      if (input$alpha_area == "specific" && !is.null(input$alpha_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$alpha_specific_area]
        sample_cols <- intersect(sample_cols, sample_subset)
        if(length(sample_cols) == 0) {
          stop(paste("No samples found for area:", input$alpha_specific_area))
        }
        title_suffix <- paste0("\n(", input$alpha_specific_area, ")")
      } else if (input$alpha_area == "multiple" && !is.null(input$alpha_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$alpha_multiple_areas]
        sample_cols <- intersect(sample_cols, sample_subset)
        if(length(sample_cols) == 0) {
          stop(paste("No samples found for areas:", paste(input$alpha_multiple_areas, collapse = ", ")))
        }
        title_suffix <- paste0("\n(", paste(input$alpha_multiple_areas, collapse = ", "), ")")
      } else {
        title_suffix <- ""
      }
      
      rank_choice <- input$alpha_rank
      rank_order <- c("kingdom","phylum","class","order","family","genus","species")
      
      if (rank_choice == "asv") {
       
        df_alpha <- df_orig
      } else {
        
        df_alpha <- df_orig %>%
          dplyr::mutate(
            dplyr::across(
              dplyr::all_of(rank_order),
              ~ stringr::str_squish(as.character(.x))
            )
          ) %>%
          dplyr::mutate(
            dplyr::across(
              dplyr::all_of(rank_order),
              ~ dplyr::case_when(
                is.na(.) | . == "" ~ "Inconclusive Taxonomic Rank",
                stringr::str_detect(stringr::str_to_lower(.), "^unknown") ~ "Inconclusive Taxonomic Rank",
                stringr::str_detect(stringr::str_to_lower(.), "not given") ~ "Inconclusive Taxonomic Rank",
                TRUE ~ .
              )
            )
          )
        
        # Drop inconclusive taxa for alpha if needed
        if (isTRUE(input$exclude_inconclusive)) {
          df_alpha <- df_alpha %>%
            dplyr::filter(.data[[rank_choice]] != "Inconclusive Taxonomic Rank")
        }
        
        # Aggregate ASVs to the chosen classification
        df_alpha <- df_alpha %>%
          dplyr::group_by(.data[[rank_choice]]) %>%
          dplyr::summarise(dplyr::across(all_of(sample_cols), ~ sum(., na.rm = TRUE))) %>%
          dplyr::ungroup()
      }
      
      mat <- as.matrix(df_alpha[, sample_cols, drop = FALSE])
      mat[is.na(mat)] <- 0
      cs <- colSums(mat)
      mat[, cs > 0] <- sweep(mat[, cs > 0, drop = FALSE], 2, cs[cs > 0], "/")
      rank_choice <- input$alpha_rank
      rank_order <- c("kingdom","phylum","class","order","family","genus","species")
      
      if (rank_choice == "asv") {
        df_alpha <- df_orig
      } else {
        df_alpha <- df_orig %>%
          dplyr::mutate(
            dplyr::across(
              dplyr::all_of(rank_order),
              ~ stringr::str_squish(as.character(.x))
            )
          ) %>%
          dplyr::mutate(
            dplyr::across(
              dplyr::all_of(rank_order),
              ~ dplyr::case_when(
                is.na(.) | . == "" ~ "Inconclusive Taxonomic Rank",
                stringr::str_detect(stringr::str_to_lower(.), "^unknown") ~ "Inconclusive Taxonomic Rank",
                stringr::str_detect(stringr::str_to_lower(.), "not given") ~ "Inconclusive Taxonomic Rank",
                TRUE ~ .
              )
            )
          )
        
        if (isTRUE(input$exclude_inconclusive)) {
          df_alpha <- df_alpha %>%
            dplyr::filter(.data[[rank_choice]] != "Inconclusive Taxonomic Rank")
        }
        
        df_alpha <- df_alpha %>%
          dplyr::group_by(.data[[rank_choice]]) %>%
          dplyr::summarise(dplyr::across(all_of(sample_cols), ~ sum(., na.rm = TRUE))) %>%
          dplyr::ungroup()
      }
      
      mat <- as.matrix(df_alpha[, sample_cols, drop = FALSE])
      mat[is.na(mat)] <- 0
      cs <- colSums(mat)
      mat[, cs > 0] <- sweep(mat[, cs > 0, drop = FALSE], 2, cs[cs > 0], "/")
      
      if (metric == "Observed ASVs") {
        alpha_vals <- colSums(mat > 0)
      } else if (metric == "Shannon") {
        alpha_vals <- vegan::diversity(t(mat), index = "shannon")
      } else if (metric == "Simpson") {
        alpha_vals <- vegan::diversity(t(mat), index = "simpson")
      }
      
      alpha_df <- data.frame(Sample = names(alpha_vals), Alpha = as.numeric(alpha_vals)) %>%
        dplyr::left_join(meta %>% dplyr::select(`Sample ID`, Area), by = c("Sample" = "Sample ID"))
      
      p <- ggplot2::ggplot(alpha_df, ggplot2::aes(x = Area, y = Alpha, fill = Area)) +
        ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.2, alpha = 0.6, size = 2.5) +
        ggplot2::labs(title = paste0(metric, " by Area", title_suffix), x = "Area", y = metric) +
        ggplot2::theme_minimal(base_size = 14) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 9),
          axis.text.y = ggplot2::element_text(size = 12),
          axis.title = ggplot2::element_text(size = 14, face = "bold"),
          legend.position = "none",
          plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 18),
          plot.margin  = ggplot2::margin(t = 10, r = 10, b = 80, l = 10)
        ) +
        ggplot2::scale_fill_manual(values = get_colors(length(unique(alpha_df$Area))))
      
      if (!input$alpha_split_loc) {
        alpha_df$Area <- "All"
        p <- ggplot2::ggplot(alpha_df, ggplot2::aes(x = Area, y = Alpha)) +
          ggplot2::geom_boxplot(alpha = 0.7, fill = "lightblue") +
          ggplot2::geom_jitter(width = 0.1, alpha = 0.6, size = 2.5) +
          ggplot2::labs(title = paste0(metric, " (All Areas)", title_suffix), x = "", y = metric) +
          ggplot2::theme_minimal(base_size = 14) +
          ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 18))
      }
      
      print(p)
    }, error = function(e) {
      p <- ggplot2::ggplot() + 
        ggplot2::annotate("text", x = 0.5, y = 0.5, 
                          label = paste("Error generating plot:\n", e$message),
                          color = "red", size = 6) +
        ggplot2::theme_void()
      print(p)
    })
  }
  
  # BETA BOXPLOT
  generate_beta_boxplot <- function(data){
    tryCatch({
      agg <- data$abundance
      sample_cols <- data$sample_cols
      meta <- data$metadata
      group_var <- input$beta_group
      
      if(length(sample_cols) == 0) {
        stop("No matching samples found")
      }
      
      if (input$boxplot_area == "specific" && !is.null(input$boxplot_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$boxplot_specific_area]
        sample_cols <- intersect(sample_cols, sample_subset)
        if(length(sample_cols) == 0) {
          stop(paste("No samples found for area:", input$boxplot_specific_area))
        }
        title_suffix <- paste0("\n(", input$boxplot_specific_area, ")")
      } else if (input$boxplot_area == "multiple" && !is.null(input$boxplot_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$boxplot_multiple_areas]
        sample_cols <- intersect(sample_cols, sample_subset)
        if(length(sample_cols) == 0) {
          stop(paste("No samples found for areas:", paste(input$boxplot_multiple_areas, collapse = ", ")))
        }
        title_suffix <- paste0("\n(", paste(input$boxplot_multiple_areas, collapse = ", "), ")")
      } else {
        title_suffix <- ""
      }
      
      mat <- as.matrix(agg[, sample_cols, drop = FALSE])
      mat[is.na(mat)] <- 0
      rownames(mat) <- agg[[data$rank]]
      
      dist_mat <- vegan::vegdist(t(mat), method = "bray")
      dist_df <- as.matrix(dist_mat)
      
      if (group_var == "Area") {
        groups <- meta$Area[match(colnames(mat), meta$`Sample ID`)]
      } else if (group_var == "Batch") {
        groups <- meta$Batch[match(colnames(mat), meta$`Sample ID`)]
      } else {
        groups <- meta$`Sample Type`[match(colnames(mat), meta$`Sample ID`)]
      }
      
      groups[is.na(groups)] <- "Unknown"
      
      dist_list <- list()
      for (g in unique(groups)) {
        idx <- which(groups == g)
        if (length(idx) > 1) {
          group_dists <- dist_df[idx, idx][lower.tri(dist_df[idx, idx])]
          dist_list[[g]] <- data.frame(Group = g, Distance = group_dists)
        }
      }
      
      dist_long <- dplyr::bind_rows(dist_list)
      
      if(nrow(dist_long) == 0) {
        stop("Not enough samples per group to calculate within-group distances")
      }
      
      p <- ggplot2::ggplot(dist_long, ggplot2::aes(x = Group, y = Distance, fill = Group)) +
        ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
        ggplot2::geom_jitter(width = 0.2, alpha = 0.3, size = 0.8) +
        ggplot2::labs(
          title = paste0("Within-Group Beta Diversity (Bray-Curtis)", title_suffix),
          x = group_var, y = "Bray-Curtis Distance"
        ) +
        ggplot2::theme_minimal(base_size = 14) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = ggplot2::element_text(size = 12),
          axis.title = ggplot2::element_text(size = 14, face = "bold"),
          legend.position = "none",
          plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 18)
        ) +
        ggplot2::scale_fill_manual(values = get_colors(length(unique(dist_long$Group))))
      
      print(p)
    }, error = function(e) {
      p <- ggplot2::ggplot() + 
        ggplot2::annotate("text", x = 0.5, y = 0.5, 
                          label = paste("Error generating plot:\n", e$message),
                          color = "red", size = 6) +
        ggplot2::theme_void()
      print(p)
    })
  }
  
  # HIERARCHICAL CLUSTERING PLOT
  generate_clustering <- function(data){
    tryCatch({
      agg <- data$abundance
      sample_cols <- data$sample_cols
      meta <- data$metadata
      
      if(length(sample_cols) == 0) stop("No matching samples found")
      
      # Filter by area
      if (input$clustering_area == "specific" && !is.null(input$clustering_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$clustering_specific_area]
        sample_cols <- intersect(sample_cols, sample_subset)
        cat("After area filter, sample_cols length:", length(sample_cols), "\n")  # DEBUG
        if(length(sample_cols) == 0) stop(paste("No samples found for area:", input$clustering_specific_area))
        title_suffix <- paste0(" (", input$clustering_specific_area, ")")
      } else if (input$clustering_area == "multiple" && !is.null(input$clustering_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$clustering_multiple_areas]
        sample_cols <- intersect(sample_cols, sample_subset)
        cat("After area filter, sample_cols length:", length(sample_cols), "\n")  # DEBUG
        if(length(sample_cols) == 0) stop(paste("No samples found for areas:", paste(input$clustering_multiple_areas, collapse = ", ")))
        title_suffix <- paste0(" (", paste(input$clustering_multiple_areas, collapse = ", "), ")")
      } else {
        title_suffix <- ""
      }
      
      mat <- as.matrix(agg[, sample_cols, drop = FALSE])
      mat[is.na(mat)] <- 0
      rownames(mat) <- agg[[data$rank]]
      
      if (ncol(mat) < 2) stop("Need at least 2 samples for clustering.")
      if (all(colSums(mat) == 0)) stop("All selected samples have zero abundance after filtering.")
      
      dist_mat <- vegan::vegdist(t(mat), method = "bray")
      hc <- hclust(dist_mat, method = "average")
      
      areas <- meta$Area[match(colnames(mat), meta$`Sample ID`)]
      areas[is.na(areas)] <- "Unknown"
      
      area_levels <- unique(areas)
      n_area <- length(area_levels)
      
      cols <- if (n_area <= 9) {
        RColorBrewer::brewer.pal(max(3, n_area), "Set1")
      } else {
        grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(n_area)
      }
      
      area_colors <- setNames(cols, area_levels)
      label_cols <- area_colors[areas[hc$order]]
      
      opar <- par(no.readonly = TRUE)
      on.exit({ par(opar); layout(1) }, add = TRUE)
      
      layout(matrix(c(1, 2), nrow = 2), heights = c(0.85, 0.15))
      
      par(mar = c(12, 4, 4, 2), cex.main = 1.5)
      plot(hc,
           main = paste0("Hierarchical Clustering (Bray-Curtis)", title_suffix),
           xlab = "", sub = "", cex = 0.7, hang = -1, labels = FALSE)
      
      text(x = 1:length(hc$labels),
           y = par("usr")[3] - 0.02,
           labels = hc$labels[hc$order],
           srt = 90, adj = c(1, 0.5), xpd = TRUE,
           cex = 0.6, col = label_cols)
    
      par(mar = c(0, 0, 0, 0))
      plot.new()
      
      labs <- names(area_colors)
      n_items <- length(labs)
      ncol_leg <- if (n_items <= 10) 2 else if (n_items <= 20) 3 else if (n_items <= 30) 4 else 5
      
      legend("center",
             legend = labs,
             fill   = area_colors,
             ncol   = ncol_leg,
             horiz  = FALSE,
             bty    = "n",
             cex    = 0.9,
             title  = "Area")
      
    }, error = function(e) {
      message("CLUSTER ERROR: ", conditionMessage(e))
      message(paste(capture.output(print(sys.calls())), collapse = "\n"))
      plot.new()
      text(0.5, 0.5, paste("Error generating clustering:\n", e$message),
           col = "red", cex = 1.2)
    })
  }
  
  # PCA PLOT
  generate_pca <- function(data){
    tryCatch({
      agg <- data$abundance
      sample_cols <- data$sample_cols
      meta <- data$metadata
      
      if (length(sample_cols) == 0) {
        stop("No matching samples found")
      }
      
      if (input$ordination_area == "specific" && !is.null(input$ordination_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$ordination_specific_area]
        sample_cols <- intersect(sample_cols, sample_subset)
        if (length(sample_cols) == 0) {
          stop(paste("No samples found for area:", input$ordination_specific_area))
        }
        title_suffix <- paste0("\n(", input$ordination_specific_area, ")")
      } else if (input$ordination_area == "multiple" && !is.null(input$ordination_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$ordination_multiple_areas]
        sample_cols <- intersect(sample_cols, sample_subset)
        if (length(sample_cols) == 0) {
          stop(paste("No samples found for areas:", paste(input$ordination_multiple_areas, collapse = ", ")))
        }
        title_suffix <- paste0("\n(", paste(input$ordination_multiple_areas, collapse = ", "), ")")
      } else {
        title_suffix <- ""
      }
      
      mat <- as.matrix(agg[, sample_cols, drop = FALSE])
      mat[is.na(mat)] <- 0
      mat_t <- t(mat) 
      

      row_sums <- rowSums(mat_t)
      mat_t <- mat_t[row_sums > 0, , drop = FALSE]
      if (nrow(mat_t) < 3) {
        stop("Need at least 3 samples for PCA")
      }
      
      # Hellinger transform 
      mat_hel <- vegan::decostand(mat_t, method = "hellinger")
      
      vars <- apply(mat_hel, 2, var, na.rm = TRUE)
      mat_hel <- mat_hel[, vars > 0, drop = FALSE]
      if (ncol(mat_hel) == 0) {
        stop("No variance in data after transform - cannot perform PCA")
      }
      
      pca <- prcomp(mat_hel, center = TRUE, scale. = FALSE)
      pca_df <- as.data.frame(pca$x[, 1:2])
      pca_df$Sample <- rownames(pca_df)
      
      pca_df <- pca_df %>%
        dplyr::left_join(
          meta %>% dplyr::select(`Sample ID`, Area, `Sample Type`, Batch),
          by = c("Sample" = "Sample ID")
        )
      
      color_var <- if (!is.null(input$viz_color_by)) input$viz_color_by else "Area"
      var_exp <- summary(pca)$importance[2, 1:2] * 100
      
      p <- ggplot2::ggplot(pca_df,
                           ggplot2::aes(x = PC1, y = PC2, color = .data[[color_var]])) +
        ggplot2::geom_point(size = input$point_size, alpha = 0.7) +
        ggplot2::labs(
          title = paste0("PCA Plot", title_suffix),
          x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
          y = paste0("PC2 (", round(var_exp[2], 1), "%)"),
          color = color_var
        ) +
        ggplot2::theme_minimal(base_size = 14) +
        ggplot2::theme(
          axis.text  = ggplot2::element_text(size = 12),
          axis.title = ggplot2::element_text(size = 14, face = "bold"),
          legend.title = ggplot2::element_text(size = 12, face = "bold"),
          legend.text  = ggplot2::element_text(size = 10),
          plot.title   = ggplot2::element_text(hjust = 0.5, face = "bold", size = 18)
        )
      
      p <- p + ggplot2::scale_colour_manual(
        values = colorRampPalette(c(
          RColorBrewer::brewer.pal(8, "Dark2"),
          RColorBrewer::brewer.pal(8, "Set1"),
          RColorBrewer::brewer.pal(8, "Accent")
        ))(length(unique(pca_df[[color_var]])))
      )
      
      if (isTRUE(input$show_ellipse)) {
        ellipse_conf <- if (!is.null(input$ellipse_level)) input$ellipse_level else 0.95
        p <- p + ggplot2::stat_ellipse(level = ellipse_conf,
                                       linetype = 2,
                                       size = input$line_width)
      }
      
      print(p)
    }, error = function(e) {
      p <- ggplot2::ggplot() + 
        ggplot2::annotate("text", x = 0.5, y = 0.5, 
                          label = paste("Error generating PCA:\n", e$message),
                          color = "red", size = 6) +
        ggplot2::theme_void()
      print(p)
    })
  }
  
  # NMDS PLOT
  generate_nmds <- function(data){
    tryCatch({
      agg <- data$abundance
      sample_cols <- data$sample_cols
      meta <- data$metadata
      
      if(length(sample_cols) == 0) {
        stop("No matching samples found")
      }
      
      if (input$ordination_area == "specific" && !is.null(input$ordination_specific_area)) {
        sample_subset <- meta$`Sample ID`[meta$Area == input$ordination_specific_area]
        sample_cols <- intersect(sample_cols, sample_subset)
        if(length(sample_cols) == 0) {
          stop(paste("No samples found for area:", input$ordination_specific_area))
        }
        title_suffix <- paste0("\n(", input$ordination_specific_area, ")")
      } else if (input$ordination_area == "multiple" && !is.null(input$ordination_multiple_areas)) {
        sample_subset <- meta$`Sample ID`[meta$Area %in% input$ordination_multiple_areas]
        sample_cols <- intersect(sample_cols, sample_subset)
        if(length(sample_cols) == 0) {
          stop(paste("No samples found for areas:", paste(input$ordination_multiple_areas, collapse = ", ")))
        }
        title_suffix <- paste0("\n(", paste(input$ordination_multiple_areas, collapse = ", "), ")")
      } else {
        title_suffix <- ""
      }
      
      mat <- as.matrix(agg[, sample_cols, drop = FALSE])
      mat[is.na(mat)] <- 0
   
      mat_t <- t(mat)
      
      row_sums <- rowSums(mat_t)
      mat_t <- mat_t[row_sums > 0, , drop = FALSE]
      
      if(nrow(mat_t) < 3) {
        stop("Need at least 3 samples for NMDS")
      }
      
      dist_mat <- vegan::vegdist(mat_t, method = "bray")
      
      nmds <- vegan::metaMDS(dist_mat, k = 2, trymax = 100,
                             autotransform = FALSE, wascores = FALSE)
      
      nmds_df <- as.data.frame(nmds$points)
      nmds_df$Sample <- rownames(nmds_df)
      
      nmds_df <- nmds_df %>%
        dplyr::left_join(
          meta %>% dplyr::select(`Sample ID`, Area, `Sample Type`, Batch),
          by = c("Sample" = "Sample ID")
        )
      
      color_var <- if (!is.null(input$viz_color_by)) input$viz_color_by else "Area"
      
      color_var <- if (!is.null(input$viz_color_by)) input$viz_color_by else "Area"
      
      p <- ggplot2::ggplot(nmds_df,
                           ggplot2::aes(x = MDS1, y = MDS2, color = .data[[color_var]])) +
        ggplot2::geom_point(size = input$point_size, alpha = 0.7) +
        ggplot2::labs(
          title = paste0("NMDS Plot (stress = ", round(nmds$stress, 3), ")", title_suffix),
          x = "NMDS1",
          y = "NMDS2",
          color = color_var
        ) +
        ggplot2::theme_minimal(base_size = 14) +
        ggplot2::theme(
          axis.text  = ggplot2::element_text(size = 12),
          axis.title = ggplot2::element_text(size = 14, face = "bold"),
          legend.title = ggplot2::element_text(size = 12, face = "bold"),
          legend.text  = ggplot2::element_text(size = 10),
          plot.title   = ggplot2::element_text(hjust = 0.5, face = "bold", size = 18)
        )
   
      p <- p + ggplot2::scale_colour_manual(
        values = colorRampPalette(c(
          RColorBrewer::brewer.pal(8, "Dark2"),
          RColorBrewer::brewer.pal(8, "Set1"),
          RColorBrewer::brewer.pal(8, "Accent")
        ))(length(unique(nmds_df[[color_var]])))
      )
     
      if (isTRUE(input$show_ellipse)) {
        ellipse_conf <- if (!is.null(input$ellipse_level)) input$ellipse_level else 0.95
        p <- p + ggplot2::stat_ellipse(level = ellipse_conf,
                                       linetype = 2,
                                       size = input$line_width)
      }
      
      print(p)
    }, error = function(e) {
      p <- ggplot2::ggplot() + 
        ggplot2::annotate("text", x = 0.5, y = 0.5, 
                          label = paste("Error generating NMDS:\n", e$message),
                          color = "red", size = 6) +
        ggplot2::theme_void()
      print(p)
    })
  }
  
  # PERMANOVA
  permanova_res <- eventReactive(input$run_permanova, {
    data <- prep_abundance_data()
    agg <- data$abundance
    sample_cols <- data$sample_cols
    meta <- data$metadata
    
    # area filtering
    if (input$permanova_area == "specific" && !is.null(input$permanova_specific_area)) {
      sample_subset <- meta$`Sample ID`[meta$Area == input$permanova_specific_area]
      sample_cols <- intersect(sample_cols, sample_subset)
    } else if (input$permanova_area == "multiple" && !is.null(input$permanova_multiple_areas)) {
      sample_subset <- meta$`Sample ID`[meta$Area %in% input$permanova_multiple_areas]
      sample_cols <- intersect(sample_cols, sample_subset)
    }
    
    if (length(sample_cols) < 2) stop("Need at least 2 samples after filtering for PERMANOVA.")
    
    mat <- as.matrix(agg[, sample_cols, drop = FALSE])
    mat[is.na(mat)] <- 0
    matt <- t(mat)  
    
    row_sums <- rowSums(matt)
    matt <- matt[row_sums > 0, , drop = FALSE]
    if (nrow(matt) < 2) stop("Need at least 2 non-empty samples for PERMANOVA.")
  
    if (input$permanova_dist == "bray") {
     
      dist_mat <- vegan::vegdist(matt, method = "bray")
    } else if (input$permanova_dist == "euclidean") {
      
      mat_hel <- vegan::decostand(matt, method = "hellinger")
      dist_mat <- dist(mat_hel, method = "euclidean")
    } else {
      stop("Unsupported distance selected.")
    }
    
    group_var <- input$permanova_group
    m <- match(rownames(matt), meta$`Sample ID`)
    groups <- if (group_var == "Area") meta$Area[m]
    else if (group_var == "Batch") meta$Batch[m]
    else meta$`Sample Type`[m]
    
    groups[is.na(groups) | groups == ""] <- "Unknown"
    df <- data.frame(group = as.factor(groups))
    
    if (nlevels(df$group) < 2) {
      stop("PERMANOVA needs at least 2 groups after filtering.")
    }
    
    vegan::adonis2(dist_mat ~ group, data = df, permutations = input$permanova_perm)
  })
  
  output$permanova_print <- renderPrint({
    req(permanova_res())
    permanova_res()
  })
  
  output$dl_permanova_xlsx <- downloadHandler(
    filename = function() paste0("PERMANOVA_", Sys.Date(), ".xlsx"),
    content = function(file) {
      res <- permanova_res()
      req(res)
      
      out <- as.data.frame(res)
      out <- tibble::rownames_to_column(out, "Term")
      
      openxlsx::write.xlsx(out, file)
    }
  )
  observe({
    if (!is.null(input$viz_plot_type)) {
      if (input$viz_plot_type == "nmds") {
        updateRadioButtons(session, "permanova_dist", selected = "bray")
      } else if (input$viz_plot_type == "pca") {
        updateRadioButtons(session, "permanova_dist", selected = "euclidean")
      }
    }
  })
  
  # DOWNLOAD PLOTS
  output$dl_current_plot <- downloadHandler(
    filename = function() {
      paste0(input$viz_plot_type, "_", input$viz_rank, "_", Sys.Date(), ".png")
    },
    content = function(file) {
      plot_type <- input$viz_plot_type
      data <- prep_abundance_data()
      
      if (plot_type == "pie") {
        png(file, width = 4000, height = 2400, res = 300)
        generate_pie_chart(data)
        dev.off()
      } else if (plot_type == "clustering") {
        png(file, width = 3000, height = 2400, res = 300)
        generate_clustering(data)
        dev.off()
      } else if (plot_type == "barplot") {
        p <- generate_barplot(data)
        ggplot2::ggsave(filename = file, plot = p, width = 20, height = 12, 
                        dpi = 300, units = "in", limitsize = FALSE)
      } else if (plot_type == "heatmap") {
        png(file, width = 3000, height = 2400, res = 300)
        hm <- generate_heatmap(prep_abundance_data())
        print(hm)
        dev.off()
      } else if (plot_type == "alpha diversity") {
        p <- generate_alpha_diversity(data)
        ggplot2::ggsave(filename = file, plot = p, width = 12, height = 10, 
                        dpi = 300, units = "in")
      } else if (plot_type == "boxplot") {
        p <- generate_beta_boxplot(data)
        ggplot2::ggsave(filename = file, plot = p, width = 12, height = 10, 
                        dpi = 300, units = "in")
      } else if (plot_type == "pca") {
        p <- generate_pca(data)
        ggplot2::ggsave(filename = file, plot = p, width = 12, height = 10, 
                        dpi = 300, units = "in")
      } else if (plot_type == "nmds") {
        p <- generate_nmds(data)
        ggplot2::ggsave(filename = file, plot = p, width = 12, height = 10, 
                        dpi = 300, units = "in")
      }
      else if (plot_type == "phylum") {
        png(file, width = 4000, height = 2400, res = 300)
        generate_phylum_pie(data)
        dev.off()
      }
    }
  )
  
  # Missing ASV Checker
  missing_results <- reactiveValues(
    missing_asvs = NULL,
    missing_sequences = NULL,
    all_count = 0,
    found_count = 0
  )
  
  observeEvent(input$find_missing, {
    req(input$fasta_file, input$blast_files_missing)
    
    withProgress(message = "Finding missing ASVs...", value = 0, {
      incProgress(0.2, detail = "Reading FASTA file")
      
      # Read original FASTA using existing function
      all_asvs <- read_sequence_fasta(input$fasta_file$datapath)
      all_asv_names <- all_asvs$raw_asv_id
      
      incProgress(0.4, detail = "Reading BLAST files")
      
    
      blasted_asvs <- c()
      
      for (i in 1:nrow(input$blast_files_missing)) {
        blast_data <- tryCatch({
          read.csv(input$blast_files_missing$datapath[i], header = TRUE)
        }, error = function(e) {
          
          read.csv(input$blast_files_missing$datapath[i], header = FALSE, col.names = blast_cols)
        })
        
        blasted_asvs <- c(blasted_asvs, unique(as.character(blast_data[, 1])))
      }
      
      blasted_asvs <- unique(blasted_asvs)
      
      incProgress(0.8, detail = "Finding missing ASVs")
      
      # Find missing
      missing <- setdiff(all_asv_names, blasted_asvs)
      
      # Store results
      missing_results$missing_asvs <- missing
      missing_results$missing_sequences <- all_asvs[all_asvs$raw_asv_id %in% missing, ]
      missing_results$all_count <- length(all_asv_names)
      missing_results$found_count <- length(blasted_asvs)
      
      incProgress(1, detail = "Done")
    })
  })
  
  output$missing_summary <- renderText({
    req(missing_results$missing_asvs)
    paste0(
      "Total ASVs: ", missing_results$all_count, "\n",
      "ASVs found in BLAST results: ", missing_results$found_count, "\n",
      "Missing ASVs: ", length(missing_results$missing_asvs), "\n"
    )
  })
  
  output$missing_list <- renderText({
    req(missing_results$missing_asvs)
    if (length(missing_results$missing_asvs) > 0) {
      paste(head(missing_results$missing_asvs, 50), collapse = "\n")
    } else {
      "No missing ASVs found!"
    }
  })
  
  output$download_fasta <- downloadHandler(
    filename = function() {
      paste0("missing_asvs_", Sys.Date(), ".fasta")
    },
    content = function(file) {
      req(missing_results$missing_sequences)
      seqs <- missing_results$missing_sequences
      con <- file(file, "w")
      apply(seqs, 1, function(r) {
        cat(">", r[["raw_asv_id"]], "\n", r[["sequence"]], "\n", file = con, sep = "")
      })
      close(con)
    }
  )
  
  output$download_list <- downloadHandler(
    filename = function() {
      paste0("missing_asv_names_", Sys.Date(), ".txt")
    },
    content = function(file) {
      req(missing_results$missing_asvs)
      write.table(
        missing_results$missing_asvs,
        file      = file,
        sep       = ",",
        row.names = FALSE,
        col.names = TRUE,
        quote     = FALSE
      )
    }
  )
  output$phylum_report_print <- renderPrint({
    req(phylum_report())
    head(phylum_report(), 50)
  })
  
  output$dl_phylum_report <- downloadHandler(
    filename = function() paste0("phylum_report_", input$phylum_focus, "_", Sys.Date(), ".xlsx"),
    content = function(file) {
      out <- phylum_report()
      openxlsx::write.xlsx(out, file)
    }
  )
}

shinyApp(ui, server)
