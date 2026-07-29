library(jsonlite)
library(readxl)

m <- fromJSON("C:/ibd_deploy/metadata_index.json", simplifyVector = TRUE)
data_dir <- "C:/7.22_GEO_IBD"

check_sample_file <- function(gse, sample_file) {
  # Try subdirectory path
  if (!is.na(sample_file) && sample_file != "") {
    path1 <- file.path(data_dir, gse, sample_file)
    path2 <- file.path(data_dir, sample_file)
    for (p in c(path1, path2)) {
      if (file.exists(p)) return(p)
    }
  }
  # Try finding any sample info file in the GSE directory
  gse_dir <- file.path(data_dir, gse)
  if (dir.exists(gse_dir)) {
    files <- list.files(gse_dir, pattern="sample_info|sample\\.info|metadata|cell_metadata", ignore.case=TRUE)
    if (length(files) > 0) return(file.path(gse_dir, files[1]))
  }
  return(NULL)
}

for (tp in c("scRNA", "Methylation", "miRNA", "VDJ", "SNP")) {
  cat("\n\n========== Type:", tp, "==========\n")
  sub <- m[m$dataset_type == tp, ]
  for (i in 1:nrow(sub)) {
    gse <- sub$gse[i]
    sample_file <- sub$sample_file[i]
    cat("\n---", gse, "---\n")

    path <- check_sample_file(gse, sample_file)
    if (!is.null(path)) {
      cat("  File:", path, "\n")
      tryCatch({
        if (grepl("\\.xlsx?$", path)) {
          df <- read_excel(path, n_max = 3)
        } else if (grepl("\\.csv$", path)) {
          df <- read.csv(path, nrows=3, check.names=FALSE)
        } else if (grepl("\\.tsv$|\\.txt$", path)) {
          df <- read.delim(path, nrows=3, check.names=FALSE)
        } else {
          cat("  Unknown format\n")
          next
        }
        cat("  Columns:", paste(colnames(df), collapse=", "), "\n")
        # Look for tissue/source columns
        tissue_cols <- grep("tissue|source|organ|sample_type|characteristic|title|source_name", colnames(df), ignore.case=TRUE, value=TRUE)
        if (length(tissue_cols) > 0) {
          for (tc in tissue_cols) {
            vals <- as.character(df[[tc]])
            cat("  ", tc, ":", paste(unique(vals), collapse=" | ", sep=""), "\n")
          }
        }
        # Also print first row for context
        cat("  First row values:\n")
        for (cn in colnames(df)[1:min(8, ncol(df))]) {
          cat("    ", cn, "=", as.character(df[1, cn]), "\n")
        }
      }, error = function(e) {
        cat("  Error:", e$message, "\n")
      })
    } else {
      cat("  No sample file found\n")
      # List files in directory
      gse_dir <- file.path(data_dir, gse)
      if (dir.exists(gse_dir)) {
        files <- list.files(gse_dir)
        cat("  Files in dir:", paste(files[1:10], collapse=", "), "\n")
      } else {
        cat("  Directory not found:", gse_dir, "\n")
      }
    }
  }
}
