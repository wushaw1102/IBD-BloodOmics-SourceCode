# Convert IDs to gene symbols - using local GPL files and series_matrix
library(readxl); library(writexl); library(dplyr); library(tibble); library(GEOquery)
BASE <- "C:/7.22_GEO_IBD"

# Try to get GPL annotation from GEO (cached or download)
get_gpl_mapping <- function(gpl_id) {
  cat(sprintf("    Getting GPL: %s\n", gpl_id))
  tryCatch({
    gpl <- getGEO(gpl_id)
    gpl_table <- Table(gpl)
    # Find ID column and gene symbol column
    id_col <- grep("^ID$|ID_REF|Probe", colnames(gpl_table), value=TRUE, ignore.case=TRUE)
    if(length(id_col)==0) id_col <- colnames(gpl_table)[1]
    id_col <- id_col[1]
    sym_col <- grep("Gene.Symbol|Symbol|GENE|gene|Gene", colnames(gpl_table), value=TRUE, ignore.case=TRUE)
    if(length(sym_col)>0) {
      sym_col <- sym_col[1]
      mapping <- data.frame(probe=as.character(gpl_table[[id_col]]),
                           symbol=as.character(gpl_table[[sym_col]]), stringsAsFactors=FALSE)
      mapping$symbol <- sapply(strsplit(mapping$symbol, " /// "), "[", 1)
      mapping$symbol[mapping$symbol==""] <- NA
      return(mapping)
    }
  }, error=function(e) cat(sprintf("    GPL error: %s\n", e$message)))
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

  for(f in expr_files) {
    out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
    out_path <- file.path(d, out_name)
    if(file.exists(out_path)) { cat(sprintf("%s: already converted\n", gse_id)); next }

    cat(sprintf("\n%s: %s\n", gse_id, basename(f)))
    data <- read_excel(f, n_max=3)
    first_val <- as.character(data[[1]][2])
    cat(sprintf("  First ID: %s\n", first_val))

    # Check if already gene symbols
    if(grepl("^[A-Z][a-z]", first_val) && !grepl("^ENSG", first_val) && !grepl("^[0-9]", first_val)) {
      if(first_val %in% c("Gene_name", "Gene", "Symbol")) {
        cat("  Already gene symbols\n")
        next
      }
    }

    # Only process if it looks like an ID
    needs_conversion <- grepl("^ENSG|^ENSMUSG|^ILMN|^A_|^[0-9]", first_val)
    if(!needs_conversion) {
      cat("  Skipping (not a standard ID type)\n")
      next
    }

    # Load full data
    data <- read_excel(f)
    ids <- as.character(data[[1]])
    cat(sprintf("  Total IDs: %d\n", length(ids)))

    symbols <- NULL

    # For Ensembl IDs
    if(grepl("^ENSG", first_val) || grepl("^ENSMUSG", first_val)) {
      cat("  Ensembl IDs - trying to get GPL mapping...\n")
      # Get GPL from series_matrix
      sm_files <- list.files(d, pattern="series_matrix.txt.gz", full.names=TRUE)
      if(length(sm_files)>0) {
        lines <- readLines(gzfile(sm_files[1]), n=100)
        gpl_line <- lines[grep("!Series_platform_id", lines)]
        if(length(gpl_line)>0) {
          gpl_id <- gsub('^.*"([^"]+)".*$', '\\1', gpl_line)
          cat(sprintf("  Platform: %s\n", gpl_id))
          gpl <- getGEO(gpl_id)
          gpl_table <- Table(gpl)
          # For Ensembl, try to match by ID column
          id_col <- grep("ID|Probe", colnames(gpl_table), value=TRUE, ignore.case=TRUE)
          id_col <- id_col[1]
          sym_col <- grep("Symbol|Gene", colnames(gpl_table), value=TRUE, ignore.case=TRUE)
          if(length(sym_col)>0) {
            sym_col <- sym_col[1]
            # Clean Ensembl IDs (remove version)
            clean_ids <- gsub("\\..*$", "", ids)
            mapping <- data.frame(probe=as.character(gpl_table[[id_col]]),
                                 symbol=as.character(gpl_table[[sym_col]]), stringsAsFactors=FALSE)
            mapping$symbol <- sapply(strsplit(mapping$symbol, " /// "), "[", 1)
            symbols <- mapping$symbol[match(clean_ids, mapping$probe)]
            cat(sprintf("  Mapped: %d/%d\n", sum(!is.na(symbols)), length(symbols)))
          }
        }
      }
    } else {
      # For probe IDs
      cat("  Probe IDs - trying to get GPL mapping...\n")
      sm_files <- list.files(d, pattern="series_matrix.txt.gz", full.names=TRUE)
      if(length(sm_files)>0) {
        lines <- readLines(gzfile(sm_files[1]), n=100)
        gpl_line <- lines[grep("!Series_platform_id", lines)]
        if(length(gpl_line)>0) {
          gpl_id <- gsub('^.*"|"$', "", gpl_line)
          map <- get_gpl_mapping(gpl_id)
          if(!is.null(map)) {
            symbols <- map$symbol[match(ids, map$probe)]
            cat(sprintf("  Mapped: %d/%d\n", sum(!is.na(symbols)), length(symbols)))
          }
        }
      }
    }

    # Save if mapping successful
    if(!is.null(symbols) && sum(!is.na(symbols)) > 100) {
      data[[1]] <- symbols
      colnames(data)[1] <- "Gene"
      data <- data[!is.na(data$Gene) & data$Gene != "", ]

      if(any(duplicated(data$Gene))) {
        data <- data %>%
          group_by(Gene) %>%
          summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
          as.data.frame()
      }
      write_xlsx(data, out_path)
      cat(sprintf("  Saved: %s (%d genes)\n", out_name, nrow(data)))
    } else {
      cat("  Could not map IDs\n")
    }
  }
}

cat("\nDone!\n")