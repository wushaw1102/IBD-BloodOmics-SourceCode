# Convert Ensembl IDs to gene symbols using org.Hs.eg.db
library(org.Hs.eg.db); library(readxl); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

convert_ensembl <- function(gse_id, expr_file, id_col="Geneid", is_counts=FALSE, clean_fun=NULL) {
  dir <- file.path(BASE, gse_id)
  f <- file.path(dir, expr_file)
  if(!file.exists(f)) {
    # Try to find any expression file
    expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
    expr_files <- expr_files[!grepl("and_sample|genesymbol", expr_files)]
    if(length(expr_files)==0) return()
    f <- expr_files[1]
  }

  out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
  out_path <- file.path(dir, out_name)
  if(file.exists(out_path)) { cat(sprintf("  %s: already done\n", gse_id)); return() }

  cat(sprintf("  %s: %s\n", gse_id, basename(f)))
  data <- read_excel(f)
  ids <- as.character(data[[1]])
  cat(sprintf("    Total IDs: %d\n", length(ids)))

  # Clean IDs
  if(!is.null(clean_fun)) {
    ids <- clean_fun(ids)
  } else {
    ids <- gsub("\\..*$", "", ids)  # Remove version numbers
  }

  # Map to gene symbols
  symbols <- mapIds(org.Hs.eg.db, keys=ids, column="SYMBOL", keytype="ENSEMBL", multiVals="first")
  mapped <- sum(!is.na(symbols))
  cat(sprintf("    Mapped: %d/%d\n", mapped, length(ids)))

  if(mapped >= 100) {
    data[[1]] <- as.character(symbols)
    colnames(data)[1] <- "Gene"
    data <- data[!is.na(data$Gene) & data$Gene != "" & data$Gene != "NA", ]
    if(any(duplicated(data$Gene))) {
      data <- data %>%
        group_by(Gene) %>%
        summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
        as.data.frame()
    }
    write_xlsx(data, out_path)
    cat(sprintf("    Saved: %d genes\n", nrow(data)))
  } else {
    cat("    Could not map\n")
  }
}

cat("=== Converting Ensembl IDs to gene symbols ===\n\n")

# GSE186507 - large counts matrix
convert_ensembl("GSE186507", "GSE186507_expression_matrix.xlsx")

# GSE191328 - featureCounts
convert_ensembl("GSE191328", "GSE191328_raw_counts.xlsx")

# GSE83381 - raw counts
convert_ensembl("GSE83381", "GSE83381_raw_counts.xlsx")
convert_ensembl("GSE83381", "GSE83381_FPKM_expression.xlsx")

# GSE171770 - special format (ENSEMBL;sample1;sample2;...)
cat("\n  GSE171770: special format\n")
dir <- file.path(BASE, "GSE171770")
f <- file.path(dir, "GSE171770_blood_counts_expression.xlsx")
if(file.exists(f)) {
  data <- read_excel(f)
  # First column has format "ENSG00000;0;0;0;..." - need to split
  first_col <- as.character(data[[1]])
  ensembl_ids <- gsub(";.*$", "", first_col)
  cat(sprintf("    Total: %d\n", length(ensembl_ids)))

  symbols <- mapIds(org.Hs.eg.db, keys=ensembl_ids, column="SYMBOL", keytype="ENSEMBL", multiVals="first")
  mapped <- sum(!is.na(symbols))
  cat(sprintf("    Mapped: %d/%d\n", mapped, length(ensembl_ids)))

  if(mapped >= 100) {
    data[[1]] <- as.character(symbols)
    colnames(data)[1] <- "Gene"
    data <- data[!is.na(data$Gene) & data$Gene != "" & data$Gene != "NA", ]
    # Also need to fix the data format - the values are semicolon-separated
    # Actually this is a matrix with one column per sample, just need to fix the first column
    if(any(duplicated(data$Gene))) {
      data <- data %>%
        group_by(Gene) %>%
        summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
        as.data.frame()
    }
    write_xlsx(data, file.path(dir, "GSE171770_blood_counts_genesymbol.xlsx"))
    cat(sprintf("    Saved: %d genes\n", nrow(data)))
  }
}

cat("\nDone!\n")