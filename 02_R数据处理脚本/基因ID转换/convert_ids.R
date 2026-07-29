# Convert IDs to gene symbols in all expression matrices
# Also re-save with proper gene names
library(readxl); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

# Package for ID mapping
if(!require("org.Hs.eg.db", quietly=TRUE)) {
  BiocManager::install("org.Hs.eg.db", ask=FALSE, update=FALSE, quiet=TRUE)
}
library(org.Hs.eg.db)

# For mouse data
if(!require("org.Mm.eg.db", quietly=TRUE)) {
  BiocManager::install("org.Mm.eg.db", ask=FALSE, update=FALSE, quiet=TRUE)
}
library(org.Mm.eg.db)

convert_ensembl_to_symbol <- function(ensembl_ids, species="human") {
  db <- if(species=="human") org.Hs.eg.db else org.Mm.eg.db
  # Remove version numbers (e.g., ENSG00000.10 -> ENSG00000)
  clean_ids <- gsub("\\..*$", "", ensembl_ids)
  symbols <- mapIds(db, keys=clean_ids, column="SYMBOL", keytype="ENSEMBL", multiVals="first")
  return(as.character(symbols))
}

convert_probe_to_symbol <- function(probe_ids, gse_id) {
  # Try to get platform annotation from GEO
  cat(sprintf("  Trying to map probes for %s...\n", gse_id))
  tryCatch({
    g <- getGEO(gse_id, getGPL=TRUE)
    if(is.list(g)) g <- g[[1]]
    gpl <- annotation(g)
    cat(sprintf("  Platform: %s\n", gpl))
    # Get platform annotation
    gpl_table <- getGEO(gpl)
    if("Gene.Symbol" %in% colnames(Table(gpl_table))) {
      mapping <- Table(gpl_table)[, c("ID", "Gene.Symbol")]
      symbols <- mapping$Gene.Symbol[match(probe_ids, mapping$ID)]
      # Clean (take first gene if multiple)
      symbols <- sapply(strsplit(as.character(symbols), " /// "), "[", 1)
      return(symbols)
    }
  }, error=function(e) cat(sprintf("  Platform mapping failed: %s\n", e$message)))
  return(NULL)
}

# Process each dataset
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本", dirs)]

for(d in dirs) {
  gse_id <- basename(d)
  expr_files <- list.files(d, pattern="expression.*\\.xlsx$", full.names=TRUE)
  expr_files <- expr_files[!grepl("and_sample", expr_files)]
  if(length(expr_files) == 0) next

  cat(sprintf("\n=== %s ===\n", gse_id))

  for(f in expr_files) {
    cat(sprintf("  Reading: %s\n", basename(f)))
    data <- read_excel(f)
    first_col <- colnames(data)[1]
    first_vals <- as.character(head(data[[1]], 10))

    # Detect ID type
    needs_conversion <- FALSE
    id_type <- "unknown"
    species <- "human"

    if(grepl("^ENSG", first_vals[1])) {
      id_type <- "Ensembl_Gene"
      needs_conversion <- TRUE
    } else if(grepl("^ENSMUSG", first_vals[1])) {
      id_type <- "Mouse_Ensembl"
      needs_conversion <- TRUE
      species <- "mouse"
    } else if(grepl("^ILMN|^A_|^CUST|^[0-9]+_at$|^[0-9]+_at", first_vals[1]) || grepl("^PH_", first_vals[1])) {
      id_type <- "Probe_ID"
      needs_conversion <- TRUE
    } else if(grepl("^seq_", first_vals[1])) {
      id_type <- "Seq_ID"
      needs_conversion <- TRUE
    } else if(grepl("^[A-Z][a-z]", first_vals[1]) || grepl("^hsa-", first_vals[1])) {
      id_type <- "Gene_Symbol"
      cat(sprintf("  Already gene symbols: %s\n", first_vals[1]))
    } else {
      cat(sprintf("  Unknown type: %s\n", first_vals[1]))
    }

    if(needs_conversion) {
      cat(sprintf("  Converting %s to gene symbols...\n", id_type))

      if(id_type %in% c("Ensembl_Gene", "Mouse_Ensembl")) {
        symbols <- convert_ensembl_to_symbol(data[[1]], species)
      } else {
        symbols <- convert_probe_to_symbol(data[[1]], gse_id)
        if(is.null(symbols)) {
          cat("  Cannot map probes, skipping\n")
          next
        }
      }

      # Replace first column with gene symbols
      data[[1]] <- symbols
      colnames(data)[1] <- "Gene"

      # Remove rows with NA or empty symbols
      data <- data[!is.na(data$Gene) & data$Gene != "", ]
      cat(sprintf("  After conversion: %d genes\n", nrow(data)))

      # Aggregate duplicates
      if(any(duplicated(data$Gene))) {
        num_cols <- sapply(data, is.numeric)
        data <- data %>%
          group_by(Gene) %>%
          summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
          as.data.frame()
        cat(sprintf("  After dedup: %d genes\n", nrow(data)))
      }

      # Save back
      out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
      write_xlsx(data, file.path(d, out_name))
      cat(sprintf("  Saved: %s\n", out_name))
    }
  }
}

cat("\nAll ID conversion complete!\n")