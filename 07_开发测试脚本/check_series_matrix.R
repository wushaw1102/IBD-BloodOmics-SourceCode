# Check series matrix files for tissue source
check_series <- function(gse) {
  gse_dir <- file.path("C:/7.22_GEO_IBD", gse)
  files <- list.files(gse_dir, pattern="series_matrix", full.names=TRUE, ignore.case=TRUE)
  if (length(files) == 0) {
    # Check subdirectories
    files <- list.files(gse_dir, pattern="series_matrix|matrix\\.txt", full.names=TRUE, ignore.case=TRUE, recursive=TRUE)
  }
  if (length(files) == 0) {
    cat("\n=== ", gse, ": No series matrix found ===\n")
    files <- list.files(gse_dir)
    cat("Files:", paste(files[1:15], collapse=", "), "\n")
    return(NULL)
  }
  cat("\n=== ", gse, " ===\n")
  cat("File:", files[1], "\n")
  tryCatch({
    if (grepl("\\.gz$", files[1])) {
      lines <- readLines(gzfile(files[1]), n=80)
    } else {
      lines <- readLines(files[1], n=80)
    }
    for (l in lines) {
      if (grepl("!Series_title|!Series_summary|!Series_overall_design|!Sample_source_name|!Sample_title|!Sample_characteristics", l, ignore.case=TRUE)) {
        # Truncate long lines
        if (nchar(l) > 300) l <- paste0(substr(l, 1, 300), "...")
        cat(l, "\n")
      }
    }
  }, error = function(e) cat("Error:", e$message, "\n"))
}

# Check methylation datasets without clear tissue info
check_series("GSE112611")
check_series("GSE191297")

# Check scRNA datasets
check_series("GSE261334")
check_series("GSE298194")
check_series("GSE330122")

# Check VDJ
check_series("GSE319270")

# Also check GSE169570 and GSE237994 miRNA
check_series("GSE169570")
check_series("GSE237994")

# Check GSE125527 for completeness
check_series("GSE125527")
