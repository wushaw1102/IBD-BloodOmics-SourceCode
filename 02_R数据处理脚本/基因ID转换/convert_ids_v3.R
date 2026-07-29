# Convert IDs to gene symbols using GPL annotation
library(readxl); library(writexl); library(dplyr); library(tibble); library(GEOquery)
BASE <- "C:/7.22_GEO_IBD"

get_gpl_mapping <- function(gpl_id) {
  tryCatch({
    gpl <- getGEO(gpl_id, getGPL=TRUE)
    gpl_table <- Table(gpl)
    id_col <- grep("^ID$|ID_REF|Probe|ID", colnames(gpl_table), value=TRUE, ignore.case=TRUE)[1]
    sym_col <- grep("Gene.Symbol|Symbol|GENE|Gene", colnames(gpl_table), value=TRUE, ignore.case=TRUE)[1]
    if(length(id_col) && length(sym_col)) {
      mapping <- data.frame(probe=as.character(gpl_table[[id_col]]),
                           symbol=as.character(gpl_table[[sym_col]]), stringsAsFactors=FALSE)
      mapping$symbol <- sapply(strsplit(mapping$symbol, " /// "), "[", 1)
      mapping$symbol[mapping$symbol==""] <- NA
      return(mapping)
    }
  }, error=function(e) NULL)
  return(NULL)
}

extract_gpl <- function(sm_file) {
  con <- gzfile(sm_file, "rt")
  lines <- readLines(con, n=200)
  close(con)
  for(line in lines) {
    if(grepl("^!Series_platform_id", line)) {
      # Extract between quotes
      parts <- strsplit(line, '"')[[1]]
      if(length(parts) >= 2) return(parts[2])
    }
  }
  return(NULL)
}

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
    if(file.exists(out_path)) { next }

    # Quick check first value
    data_sample <- read_excel(f, n_max=2)
    first_val <- as.character(data_sample[[1]][2])
    # Skip if already gene symbols or miRNA
    if(grepl("^hsa-|^mmu-|^SL[0-9]|^cg[0-9]", first_val)) next
    if(grepl("^[A-Z][a-z]", first_val) && !grepl("^ENSG|^ENSMUSG|^ILMN", first_val) && !grepl("^[0-9]", first_val)) {
      if(first_val %in% c("TSPAN6", "DDX11L1", "DPM1", "SCYL3")) next  # already gene symbols
    }
    if(first_val == "NA" || is.na(first_val)) next

    cat(sprintf("%s: %s\n", gse_id, substr(first_val, 1, 40)))

    # Load full data
    data <- read_excel(f)
    ids <- as.character(data[[1]])
    cat(sprintf("  Total: %d\n", length(ids)))

    # Get GPL from series_matrix
    sm_files <- list.files(d, pattern="series_matrix.txt.gz", full.names=TRUE)
    gpl_id <- NULL
    if(length(sm_files) > 0) {
      gpl_id <- extract_gpl(sm_files[1])
    }
    if(is.null(gpl_id)) {
      cat("  No GPL found\n")
      next
    }
    cat(sprintf("  GPL: %s\n", gpl_id))

    # Get mapping
    map <- get_gpl_mapping(gpl_id)
    if(is.null(map)) {
      cat("  No mapping available\n")
      next
    }

    # Map IDs
    if(grepl("^ENSG", first_val)) {
      clean_ids <- gsub("\\..*$", "", ids)
      symbols <- map$symbol[match(clean_ids, map$probe)]
    } else {
      symbols <- map$symbol[match(ids, map$probe)]
    }

    mapped_count <- sum(!is.na(symbols) & symbols != "")
    cat(sprintf("  Mapped: %d/%d\n", mapped_count, length(ids)))

    if(mapped_count < 100) {
      cat("  Too few mapped, trying alternative matching...\n")
      # Try case-insensitive matching
      if(grepl("^ENSG", first_val)) {
        symbols <- map$symbol[match(toupper(clean_ids), toupper(map$probe))]
      } else {
        symbols <- map$symbol[match(toupper(ids), toupper(map$probe))]
      }
      mapped_count <- sum(!is.na(symbols) & symbols != "")
      cat(sprintf("  After retry: %d/%d\n", mapped_count, length(ids)))
    }

    if(mapped_count >= 100) {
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
      cat(sprintf("  Saved: %d genes\n", nrow(data)))
    } else {
      cat("  Could not map\n")
    }
  }
}
cat("\nDone!\n")