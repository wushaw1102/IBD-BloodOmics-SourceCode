# Generate metadata_index.json from actual datasets
library(jsonlite); library(readxl)
BASE <- "C:/7.22_GEO_IBD"
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本|GPL|new|搭建", dirs)]

metadata <- list()
for(d in dirs) {
  gse_id <- basename(d)
  cat(sprintf("Processing %s...\n", gse_id))

  # Determine dataset type
  dataset_type <- "Transcriptome"
  is_methylation <- FALSE
  is_scrna <- FALSE
  is_mirna <- FALSE

  # Check for methylation indicators
  if(file.exists(file.path(d, "GSE87648_methylation_beta.xlsx")) ||
     file.exists(file.path(d, "GSE87648_methylation_beta.csv")) ||
     file.exists(file.path(d, "GSE87640_methylation_beta.csv"))) {
    is_methylation <- TRUE
    dataset_type <- "Methylation"
  }
  if(file.exists(file.path(d, "GSE112611_beta_values.csv"))) {
    is_methylation <- TRUE
    dataset_type <- "Methylation"
  }

  # Check for miRNA
  if(grepl("miRNA|mirna", gse_id, ignore.case=TRUE) ||
     any(grepl("miRNA", list.files(d), ignore.case=TRUE))) {
    is_mirna <- TRUE
    dataset_type <- "miRNA"
  }

  # Check for scRNA
  if(grepl("scRNA|scrna|single.cell", gse_id, ignore.case=TRUE) ||
     any(grepl("barcodes|features.tsv|matrix.mtx", list.files(d)))) {
    is_scrna <- TRUE
    dataset_type <- "scRNA"
  }

  # Files
  has_sample_info <- length(list.files(d, pattern="sample_info", ignore.case=TRUE)) > 0
  has_expression <- length(list.files(d, pattern="expression", ignore.case=TRUE)) > 0
  has_deg <- dir.exists(file.path(d, "DEG_results")) && length(list.files(file.path(d, "DEG_results"))) > 0
  has_genesymbol_expr <- length(list.files(d, pattern="genesymbol", ignore.case=TRUE)) > 0
  has_plots <- dir.exists(file.path(d, "DEG_plots")) && length(list.files(file.path(d, "DEG_plots"))) > 0

  # Sample info
  sample_file <- ""
  sample_rows <- 0
  si_files <- list.files(d, pattern="sample_info", ignore.case=TRUE)
  if(length(si_files) > 0) {
    sample_file <- si_files[1]
    tryCatch({
      if(grepl("\\.csv$", sample_file)) {
        data <- read.csv(file.path(d, sample_file), nrows=5)
      } else {
        data <- read_excel(file.path(d, sample_file), n_max=5)
      }
      sample_rows <- nrow(data)
    }, error=function(e) {})
  }

  # Expression info
  expr_file <- ""
  expr_rows <- 0
  expr_cols <- 0
  expr_size <- 0
  expr_files <- list.files(d, pattern="expression", ignore.case=TRUE)
  # Prefer genesymbol files
  gs_expr <- grep("genesymbol", expr_files, value=TRUE, ignore.case=TRUE)
  if(length(gs_expr) > 0) expr_files <- gs_expr
  if(length(expr_files) > 0) {
    expr_file <- expr_files[1]
    expr_size <- file.info(file.path(d, expr_file))$size
    tryCatch({
      if(grepl("\\.csv$", expr_file)) {
        data <- read.csv(file.path(d, expr_file), nrows=5)
      } else {
        data <- read_excel(file.path(d, expr_file), n_max=5)
      }
      expr_cols <- ncol(data) - 1
      expr_rows <- sample_rows  # Can't easily get full row count without reading whole file
      # Estimate rows from file size
      if(expr_size > 0 && expr_cols > 0) {
        est_row_size <- expr_size / (expr_cols + 1)
        expr_rows <- min(round(est_row_size / 50), 100000)  # rough estimate
      }
    }, error=function(e) {})
  }

  # DEG count
  deg_count <- 0
  if(has_deg) {
    deg_count <- length(list.files(file.path(d, "DEG_results"), pattern="\\.xlsx$"))
  }

  # Plot count
  plot_count <- 0
  if(has_plots) {
    plot_count <- length(list.files(file.path(d, "DEG_plots"), pattern="\\.png$"))
  }

  entry <- list(
    gse = gse_id,
    dataset_type = dataset_type,
    is_methylation = is_methylation,
    is_scrna = is_scrna,
    is_mirna = is_mirna,
    has_sample_info = has_sample_info,
    has_expression = has_expression,
    has_deg = has_deg,
    has_genesymbol_expr = has_genesymbol_expr,
    has_plots = has_plots,
    sample_file = sample_file,
    expr_file = expr_file,
    sample_rows = sample_rows,
    expr_rows = expr_rows,
    expr_cols = expr_cols,
    deg_count = deg_count,
    plot_count = plot_count,
    sample_size_bytes = ifelse(sample_file != "", file.info(file.path(d, sample_file))$size, 0),
    expr_size_bytes = expr_size,
    geo_url = paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", gse_id)
  )
  metadata[[length(metadata)+1]] <- entry
}

# Write metadata
write_json(metadata, file.path(BASE, "搭建在线平台", "metadata_index.json"), pretty=TRUE, auto_unbox=TRUE)
cat(sprintf("\nWritten metadata for %d datasets\n", length(metadata)))
cat(sprintf("Total DEG: %d\n", sum(sapply(metadata, function(x) x$deg_count))))
cat(sprintf("Total plots: %d\n", sum(sapply(metadata, function(x) x$plot_count))))