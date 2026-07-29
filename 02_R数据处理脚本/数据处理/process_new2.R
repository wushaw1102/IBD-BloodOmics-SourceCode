# Process GSE138009 and GSE87650 methylation
library(GEOquery); library(writexl); library(readxl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"
NEW <- file.path(BASE, "new")
GPL_DIR <- file.path(BASE, "GPL")

# GSE138009: Use GPL17586 (already done in original location)
# The GSE138009 in the original BASE directory already has data from earlier processing
# Just need to update with the new GPL17585 series_matrix data
cat("=== GSE138009: Already processed (see earlier results) ===\n")
cat("Original expression: 43267 x 443\n")
cat("New GPL17585 expression: 923090 x 443 (too large for xlsx, saved as CSV)\n")

# GSE87650: methylation data
cat("\n=== GSE87650: methylation ===\n")
dir <- file.path(NEW, "GSE87650")
out_dir <- file.path(BASE, "GSE87650")

# Process methylation series matrix (GPL13534)
sm <- file.path(dir, "GSE87650-GPL13534_series_matrix.txt.gz")
if(file.exists(sm)) {
  tryCatch({
    eset <- getGEO(filename=sm, getGPL=FALSE)
    exp <- exprs(eset)
    cat(sprintf("Methylation: %d x %d\n", nrow(exp), ncol(exp)))
    if(nrow(exp) > 0) {
      write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"),
                file.path(out_dir, "GSE87650_methylation_beta.xlsx"))
      pd <- pData(eset)
      si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
      for(col in grep("characteristics", colnames(pd), value=TRUE)) {
        vals <- as.character(pd[[col]])
        parts <- strsplit(vals[1], ": ")[[1]]
        if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
      }
      write_xlsx(si, file.path(out_dir, "GSE87650_methylation_sample_info.xlsx"))
      cat("Saved!\n")
    }
  }, error=function(e) cat(sprintf("Error: %s\n", e$message)))
}

# GSE190564: series_matrix
cat("\n=== GSE190564: series_matrix ===\n")
dir <- file.path(NEW, "GSE190564")
out_dir <- file.path(BASE, "GSE190564")
dir.create(out_dir, showWarnings=FALSE)

sm <- file.path(dir, "GSE190564_series_matrix.txt.gz")
if(file.exists(sm)) {
  tryCatch({
    eset <- getGEO(filename=sm, getGPL=FALSE)
    exp <- exprs(eset)
    cat(sprintf("Expression: %d x %d\n", nrow(exp), ncol(exp)))
    if(nrow(exp) > 0) {
      write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(out_dir, "GSE190564_expression_matrix.xlsx"))
      pd <- pData(eset)
      si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
      for(col in grep("characteristics", colnames(pd), value=TRUE)) {
        vals <- as.character(pd[[col]])
        parts <- strsplit(vals[1], ": ")[[1]]
        if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
      }
      write_xlsx(si, file.path(out_dir, "GSE190564_sample_info.xlsx"))
      cat("Saved!\n")
    }
  }, error=function(e) cat(sprintf("Error: %s\n", e$message)))
}

# GSE244831: series_matrix
cat("\n=== GSE244831: series_matrix ===\n")
dir <- file.path(NEW, "GSE244831")
out_dir <- file.path(BASE, "GSE244831")
dir.create(out_dir, showWarnings=FALSE)

for(sm_file in list.files(dir, pattern="series_matrix.txt.gz$", full.names=TRUE)) {
  tryCatch({
    eset <- getGEO(filename=sm_file, getGPL=FALSE)
    exp <- exprs(eset)
    cat(sprintf("  %s: %d x %d\n", basename(sm_file), nrow(exp), ncol(exp)))
    if(nrow(exp) > 0) {
      base_name <- gsub("\\.txt\\.gz$", "", basename(sm_file))
      write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"),
                file.path(out_dir, paste0(base_name, "_expression.xlsx")))
      pd <- pData(eset)
      si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
      for(col in grep("characteristics", colnames(pd), value=TRUE)) {
        vals <- as.character(pd[[col]])
        parts <- strsplit(vals[1], ": ")[[1]]
        if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
      }
      write_xlsx(si, file.path(out_dir, paste0(base_name, "_sample_info.xlsx")))
      cat("  Saved!\n")
    }
  }, error=function(e) cat(sprintf("  Error: %s\n", e$message)))
}

cat("\nDone!\n")