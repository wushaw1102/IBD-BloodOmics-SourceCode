library(jsonlite)

m <- fromJSON("C:/ibd_deploy/metadata_index.json", simplifyVector = TRUE)

# Check the app.R meta construction - how Type is derived
# Also check actual sample info files for tissue/source info

cat("=== Checking sample info files for tissue/source ===\n\n")

# For each non-Transcriptome dataset, check the sample file
data_dir <- "C:/7.22_GEO_IBD"

for (tp in c("scRNA", "Methylation", "miRNA", "VDJ", "SNP")) {
  cat("\n========== Type:", tp, "==========\n")
  sub <- m[m$dataset_type == tp, ]
  for (i in 1:nrow(sub)) {
    gse <- sub$gse[i]
    sample_file <- sub$sample_file[i]
    cat("\n---", gse, "---\n")
    cat("  sample_file:", sample_file, "\n")
    cat("  geo_url:", sub$geo_url[i], "\n")
    cat("  gene_desc:", sub$gene_desc[i], "\n")

    # Try to read the sample file to check tissue info
    if (!is.na(sample_file) && sample_file != "" && nchar(sample_file) > 0) {
      full_path <- file.path(data_dir, sample_file)
      if (file.exists(full_path)) {
        tryCatch({
          if (grepl("\\.xlsx?$", full_path)) {
            library(readxl)
            df <- read_excel(full_path, n_max = 3)
            cat("  Sample file columns:", paste(colnames(df), collapse=", "), "\n")
            # Check for tissue/source columns
            tissue_cols <- grep("tissue|source|organ|sample_type|characteristic", colnames(df), ignore.case=TRUE, value=TRUE)
            if (length(tissue_cols) > 0) {
              for (tc in tissue_cols) {
                cat("  ", tc, ":", paste(unique(df[[tc]]), collapse=", "), "\n")
              }
            }
          } else if (grepl("\\.csv$", full_path)) {
            df <- read.csv(full_path, nrows=5, check.names=FALSE)
            cat("  Sample file columns:", paste(colnames(df), collapse=", "), "\n")
            tissue_cols <- grep("tissue|source|organ|sample_type|characteristic", colnames(df), ignore.case=TRUE, value=TRUE)
            if (length(tissue_cols) > 0) {
              for (tc in tissue_cols) {
                cat("  ", tc, ":", paste(unique(df[[tc]]), collapse=", "), "\n")
              }
            }
          } else if (grepl("\\.tsv$|\\.txt$", full_path)) {
            df <- read.delim(full_path, nrows=5, check.names=FALSE)
            cat("  Sample file columns:", paste(colnames(df), collapse=", "), "\n")
          }
        }, error = function(e) {
          cat("  Error reading:", e$message, "\n")
        })
      } else {
        cat("  File not found:", full_path, "\n")
      }
    }
  }
}

# Also check a few Transcriptome datasets
cat("\n\n========== Spot-check Transcriptome datasets ==========\n")
trans <- m[m$dataset_type == "Transcriptome", ]
for (gse in c("GSE94648", "GSE3365", "GSE112057", "GSE207465", "GSE186507", "GSE100833")) {
  sub <- trans[trans$gse == gse, ]
  cat("\n---", gse, "---\n")
  cat("  geo_url:", sub$geo_url[1], "\n")
  sample_file <- sub$sample_file[1]
  if (!is.na(sample_file) && sample_file != "") {
    full_path <- file.path(data_dir, sample_file)
    if (file.exists(full_path)) {
      tryCatch({
        if (grepl("\\.xlsx?$", full_path)) {
          library(readxl)
          df <- read_excel(full_path, n_max = 3)
          tissue_cols <- grep("tissue|source|organ|sample_type|characteristic|title", colnames(df), ignore.case=TRUE, value=TRUE)
          if (length(tissue_cols) > 0) {
            for (tc in tissue_cols) {
              cat("  ", tc, ":", paste(unique(df[[tc]])[1:3], collapse=" | "), "\n")
            }
          }
        } else if (grepl("\\.csv$", full_path)) {
          df <- read.csv(full_path, nrows=3, check.names=FALSE)
          tissue_cols <- grep("tissue|source|organ|sample_type|characteristic|title", colnames(df), ignore.case=TRUE, value=TRUE)
          if (length(tissue_cols) > 0) {
            for (tc in tissue_cols) {
              cat("  ", tc, ":", paste(unique(df[[tc]])[1:3], collapse=" | "), "\n")
            }
          }
        }
      }, error = function(e) cat("  Error:", e$message, "\n"))
    }
  }
}
