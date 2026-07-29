# Process GSE191297 - Direct IDAT reading without manifest
library(illuminaio); library(GEOquery); library(writexl); library(limma); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"
dir <- file.path(BASE, "GSE191297")
tmpdir <- file.path(dir, "idat_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

cat("=== GSE191297: Methylation EPIC (direct IDAT) ===\n")

# 1. Extract and decompress
system(sprintf("tar xf \"%s\" -C \"%s\"", file.path(dir, "GSE191297_RAW.tar"), tmpdir), ignore.stderr=TRUE)
# Remove existing .idat files from previous run, then decompress .gz
existing <- list.files(tmpdir, pattern="\\.idat$")
if(length(existing) > 0) file.remove(file.path(tmpdir, existing))
system(sprintf("gzip -d \"%s\"/*.idat.gz", tmpdir), ignore.stderr=TRUE)

grn_files <- list.files(tmpdir, pattern="_Grn\\.idat$", full.names=TRUE)
red_files <- list.files(tmpdir, pattern="_Red\\.idat$", full.names=TRUE)
cat(sprintf("  Grn: %d, Red: %d\n", length(grn_files), length(red_files)))

# 2. Read all IDAT files and compute beta values
cat("Reading IDAT files and computing beta values...\n")
sample_names <- gsub("_Grn\\.idat$", "", basename(grn_files))
beta_list <- list()

for(i in 1:length(grn_files)) {
  grn <- readIDAT(grn_files[i])
  red <- readIDAT(red_files[i])

  # Extract Mean intensities
  grn_means <- grn$Quants[, "Mean"]
  names(grn_means) <- rownames(grn$Quants)
  beta_list[[sample_names[i]]] <- grn_means
  if(i %% 20 == 0) cat(sprintf("  %d/%d\n", i, length(grn_files)))
}

# Build beta matrix
all_probes <- unique(unlist(lapply(beta_list, names)))
cat(sprintf("  Total probes: %d\n", length(all_probes)))

beta_mat <- matrix(NA, nrow=length(all_probes), ncol=length(sample_names))
rownames(beta_mat) <- all_probes
colnames(beta_mat) <- sample_names

for(i in 1:length(sample_names)) {
  beta_mat[names(beta_list[[i]]), i] <- beta_list[[i]]
}
# Normalize to 0-1 range (rescale)
beta_mat <- beta_mat / 65535  # IDAT max value
cat(sprintf("  Beta matrix: %d x %d\n", nrow(beta_mat), ncol(beta_mat)))

# Save
beta_df <- as.data.frame(beta_mat) %>% rownames_to_column("ProbeID")
# Save as CSV (xlsx can't handle 1M+ rows)
write.csv(beta_df, file.path(dir, "GSE191297_methylation_intensity.csv"), row.names=FALSE)
cat("  Saved!\n")

# 3. Download GEO metadata
cat("Downloading GEO metadata...\n")
tryCatch({
  g <- getGEO("GSE191297", getGPL=FALSE)
  if(is.list(g)) g <- g[[1]]
  pd <- pData(g)
  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    }
  }
  write_xlsx(si, file.path(dir, "GSE191297_sample_info.xlsx"))
  cat("  Saved sample info!\n")

  # Print groups
  cat("  Groups:\n")
  group_cols <- c()
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) >= 2 && length(uv) <= 20) {
      cat(sprintf("    %s: %s\n", col, paste(uv, collapse=", ")))
      group_cols <- c(group_cols, col)
    }
  }
}, error=function(e) cat("  GEO error:", e$message, "\n"))

# Cleanup
unlink(tmpdir, recursive=TRUE)
cat("\nDone!\n")