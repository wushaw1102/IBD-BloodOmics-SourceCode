# Convert IDs to gene symbols using GEO platform annotation
library(readxl); library(writexl); library(dplyr); library(tibble); library(GEOquery)
BASE <- "C:/7.22_GEO_IBD"

# 1. First check which files need conversion by examining first column
cat("=== Step 1: Identify files needing conversion ===\n")
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本", dirs)]

detect_type <- function(val) {
  if(grepl("^ENSG", val)) return("Ensembl_human")
  if(grepl("^ENSMUSG", val)) return("Ensembl_mouse")
  if(grepl("^ILMN", val)) return("Illumina")
  if(grepl("^A_", val)) return("Agilent")
  if(grepl("^PH_", val)) return("Probe")
  if(grepl("^[0-9]", val)) return("Numeric_probe")
  return("unknown")
}

to_convert <- list()

for(d in dirs) {
  gse_id <- basename(d)
  expr_files <- list.files(d, pattern="expression.*\\.xlsx$", full.names=TRUE)
  expr_files <- expr_files[!grepl("and_sample", expr_files)]
  if(length(expr_files) == 0) next

  for(f in expr_files) {
    tryCatch({
      data <- read_excel(f, n_max=3)
      first_val <- as.character(data[[1]][2])
      out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))

      if(file.exists(file.path(d, out_name))) {
        cat(sprintf("  %s: already converted\n", gse_id))
        next
      }

      if(grepl("^ENSG", first_val) || grepl("^ENSMUSG", first_val) || grepl("^ILMN", first_val) ||
         grepl("^A_", first_val) || grepl("^PH_", first_val) || grepl("^[0-9]", first_val) ||
         grepl("^[0-9]+_", first_val) || grepl("_at$", first_val) || grepl("^CG", first_val, ignore.case=TRUE)) {
        tp <- detect_type(first_val)
        cat(sprintf("  %s: NEEDS CONVERSION (%s) type=%s\n", gse_id, first_val, tp))
        to_convert[[length(to_convert)+1]] <- list(gse=gse_id, file=f, type=tp)
      } else {
        cat(sprintf("  %s: OK (%s)\n", gse_id, first_val))
      }
    }, error=function(e) {})
  }
}

cat(sprintf("\nDatasets needing conversion: %d\n", length(to_convert)))

# 2. For each dataset, try to get probe-to-gene mapping from GPL
cat("\n=== Step 2: Convert IDs ===\n")
for(item in to_convert) {
  gse_id <- item$gse
  f <- item$file
  cat(sprintf("\n--- %s ---\n", gse_id))

  # Load full expression data
  data <- read_excel(f)
  probe_ids <- as.character(data[[1]])
  cat(sprintf("  Total probes: %d\n", length(probe_ids)))

  # Try to get platform annotation
  symbols <- NULL

  # Method 1: Try to get GPL from series_matrix
  sm_files <- list.files(file.path(BASE, gse_id), pattern="series_matrix.txt.gz", full.names=TRUE)
  gpl_id <- NULL
  if(length(sm_files) > 0) {
    lines <- readLines(gzfile(sm_files[1]), n=100)
    gpl_line <- lines[grep("!Series_platform_id", lines)]
    if(length(gpl_line) > 0) {
      gpl_id <- gsub('^.*"|"$', "", gpl_line)
      cat(sprintf("  Platform: %s\n", gpl_id))
    }
  }

  # Method 2: Download GPL annotation
  if(!is.null(gpl_id)) {
    cat(sprintf("  Downloading %s annotation...\n", gpl_id))
    tryCatch({
      gpl <- getGEO(gpl_id)
      gpl_table <- Table(gpl)
      cat(sprintf("  GPL columns: %s\n", paste(colnames(gpl_table), collapse=", ")))

      # Find gene symbol column
      sym_col <- grep("Gene.Symbol|Symbol|GENE|gene|Gene", colnames(gpl_table), value=TRUE, ignore.case=TRUE)
      if(length(sym_col) > 0) {
        sym_col <- sym_col[1]
        # Match probes
        id_col <- grep("^ID$|^ID_REF$|Probe", colnames(gpl_table), value=TRUE, ignore.case=TRUE)[1]
        if(is.na(id_col)) id_col <- colnames(gpl_table)[1]

        mapping <- data.frame(
          probe = as.character(gpl_table[[id_col]]),
          symbol = as.character(gpl_table[[sym_col]]),
          stringsAsFactors=FALSE
        )
        # Clean symbols (take first gene if multiple)
        mapping$symbol <- sapply(strsplit(mapping$symbol, " /// "), "[", 1)
        mapping$symbol[mapping$symbol == ""] <- NA

        symbols <- mapping$symbol[match(probe_ids, mapping$probe)]
        cat(sprintf("  Mapped: %d/%d\n", sum(!is.na(symbols)), length(symbols)))
      } else {
        cat("  No gene symbol column found\n")
      }
    }, error=function(e) cat(sprintf("  GPL download failed: %s\n", e$message)))
  }

  # Method 3: For Ensembl IDs, use simple approach
  if(is.null(symbols) || sum(!is.na(symbols)) < 100) {
    if(grepl("^ENSG", probe_ids[1])) {
      cat("  Ensembl IDs detected, using direct mapping...\n")
      # Clean version numbers
      clean_ids <- gsub("\\..*$", "", probe_ids)
      # Try to get from GEO
      tryCatch({
        g <- getGEO(gse_id, getGPL=TRUE)
        if(is.list(g)) g <- g[[1]]
        gpl <- annotation(g)
        cat(sprintf("  Getting GPL: %s\n", gpl))
        gpl_table <- getGEO(gpl)
        if("Gene.Symbol" %in% colnames(Table(gpl_table))) {
          mapping <- Table(gpl_table)[, c("ID", "Gene.Symbol")]
          mapping$Gene.Symbol <- sapply(strsplit(as.character(mapping$Gene.Symbol), " /// "), "[", 1)
          symbols <- mapping$Gene.Symbol[match(clean_ids, mapping$ID)]
          cat(sprintf("  Mapped: %d/%d\n", sum(!is.na(symbols)), length(symbols)))
        }
      }, error=function(e) cat(sprintf("  GEO mapping failed: %s\n", e$message)))
    }
  }

  # Save with gene symbols
  if(!is.null(symbols) && sum(!is.na(symbols)) > 100) {
    data[[1]] <- symbols
    colnames(data)[1] <- "Gene"
    data <- data[!is.na(data$Gene) & data$Gene != "", ]

    # Aggregate duplicates
    if(any(duplicated(data$Gene))) {
      data <- data %>%
        group_by(Gene) %>%
        summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
        as.data.frame()
      cat(sprintf("  After dedup: %d genes\n", nrow(data)))
    }

    out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
    write_xlsx(data, file.path(BASE, gse_id, out_name))
    cat(sprintf("  Saved: %s\n", out_name))
  } else {
    cat("  Could not map probes to genes\n")
  }
}

cat("\nAll ID conversion complete!\n")