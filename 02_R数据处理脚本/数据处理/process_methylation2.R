# Process methylation datasets (GSE87640, GSE112611)
library(GEOquery); library(writexl); library(readxl); library(dplyr); library(tibble); library(limma)
library(ggplot2); library(ggrepel)
BASE <- "C:/7.22_GEO_IBD"
NEW <- file.path(BASE, "new")

# ============ GSE87640: Methylation (GPL13534) ============
cat("=== GSE87640: Methylation (Cells) ===\n")
dir <- file.path(NEW, "GSE87640"); out_dir <- file.path(BASE, "GSE87640"); dir.create(out_dir, showWarnings=FALSE)
tryCatch({
  sm <- file.path(dir, "GSE87640_series_matrix.txt.gz")
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  cat(sprintf("Methylation: %d x %d\n", nrow(exp), ncol(exp)))
  # Save as CSV (too large for xlsx)
  write.csv(exp, file.path(out_dir, "GSE87640_methylation_beta.csv"), row.names=TRUE)
  cat("Saved methylation beta values!\n")

  pd <- pData(eset)
  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
  }
  write.csv(si, file.path(out_dir, "GSE87640_methylation_sample_info.csv"), row.names=FALSE)
  cat("Saved sample info!\n")
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# ============ GSE112611: Methylation (GPL21145) ============
cat("\n=== GSE112611: Methylation (EPIC) ===\n")
dir <- file.path(NEW, "GSE112611"); out_dir <- file.path(BASE, "GSE112611"); dir.create(out_dir, showWarnings=FALSE)

# Try to extract beta values from the beta_values.txt.gz file
# Format: ID_REF, sample1_beta, sample1_pval, sample2_beta, sample2_pval, ...
# We need to extract every other column starting from column 2 (beta values)
cat("Reading beta values (this may take a while)...\n")
tryCatch({
  # Read just the header to count samples
  con <- gzfile(file.path(dir, "GSE112611_beta_values.txt.gz"), "rt")
  header <- readLines(con, n=1)
  close(con)
  cols <- strsplit(header, "\t")[[1]]
  cat(sprintf("Header columns: %d\n", length(cols)))
  # Columns: ID_REF, S1_beta, S1_pval, S2_beta, S2_pval, ...
  n_samples <- (length(cols) - 1) / 2
  cat(sprintf("Samples: %d\n", n_samples))

  # Read only beta value columns (every other column starting from col 2)
  # Using awk to extract columns 1 and 2,4,6,8,... (beta values)
  beta_cols <- paste(c(1, seq(2, length(cols), 2)), collapse=",")
  tmp_file <- file.path(tempdir(), "gse112611_beta.csv")
  cmd <- sprintf('awk -F"\\t" "{print $1",\" $2; for(i=4;i<=NF;i+=2) printf \\",\\\"$i; print \\"\\\"}" "%s" > "%s"',
                 file.path(dir, "GSE112611_beta_values.txt.gz"), tmp_file)
  # Simpler approach: use R to read in chunks
  cat("Reading beta values in chunks...\n")
  chunk_size <- 10000
  con <- gzfile(file.path(dir, "GSE112611_beta_values.txt.gz"), "rt")
  header <- readLines(con, n=1)
  col_names <- c("ProbeID", paste0("Sample", 1:n_samples, "_beta"))

  # Write CSV header
  write(paste(col_names, collapse=","), file.path(out_dir, "GSE112611_beta_values.csv"))

  i <- 0
  while(TRUE) {
    chunk <- readLines(con, n=chunk_size)
    if(length(chunk) == 0) break
    # Parse each line
    for(line in chunk) {
      parts <- strsplit(line, "\t")[[1]]
      probe_id <- parts[1]
      beta_vals <- parts[seq(2, length(parts), 2)]  # Every other column starting from 2
      write(paste(c(probe_id, beta_vals), collapse=","),
            file.path(out_dir, "GSE112611_beta_values.csv"), append=TRUE)
    }
    i <- i + length(chunk)
    cat(sprintf("  Read %d probes...\n", i))
  }
  close(con)
  cat(sprintf("Saved beta values: %d probes\n", i))
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# Get sample info from series_matrix
cat("\nGetting sample info...\n")
tryCatch({
  sm <- file.path(dir, "GSE112611_series_matrix.txt.gz")
  eset <- getGEO(filename=sm, getGPL=FALSE)
  pd <- pData(eset)
  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
  }
  write.csv(si, file.path(out_dir, "GSE112611_sample_info.csv"), row.names=FALSE)
  cat("Saved sample info!\n")
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

cat("\nDone!\n")