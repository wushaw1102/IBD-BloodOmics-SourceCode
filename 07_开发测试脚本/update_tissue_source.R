library(jsonlite)

# Known tissue source mapping based on verification
tissue_source_map <- list(
  # Methylation - all confirmed peripheral blood
  "GSE112611" = "Peripheral Blood",
  "GSE191297" = "Peripheral Blood",
  "GSE32148"  = "Peripheral Blood",
  "GSE81961"  = "Peripheral Blood",
  "GSE87640"  = "Peripheral Blood (sorted cells)",
  "GSE87648"  = "Peripheral Blood (Whole Blood)",

  # scRNA - mixed
  "GSE125527" = "Mixed (PBMC + Rectal mucosa)",
  "GSE250488" = "Peripheral Blood",
  "GSE261334" = "Mixed (Intestinal biopsies + Blood)",
  "GSE284677" = "Mixed (Peripheral Blood + Intestinal biopsies)",
  "GSE298194" = "Unknown (RAW.tar only)",
  "GSE330122" = "Peripheral Blood (TCR+scRNA, PBMC)",

  # miRNA
  "GSE169569" = "Peripheral Blood",
  "GSE169570" = "Peripheral Blood",
  "GSE237994" = "Unknown (miRNA counts only)",

  # VDJ
  "GSE319270" = "Peripheral Blood (TCR repertoire)",

  # SNP
  "GSE90102"  = "Peripheral Blood"
)

# Load metadata
meta_path <- "C:/ibd_deploy/metadata_index.json"
meta <- fromJSON(meta_path, simplifyVector = FALSE)

# For datasets not in the map, infer from type
for (i in seq_along(meta)) {
  gse <- meta[[i]]$gse
  if (!is.null(tissue_source_map[[gse]])) {
    meta[[i]]$tissue_source <- tissue_source_map[[gse]]
  } else {
    # Transcriptome datasets - default to "Mixed/Unknown" (varies by study)
    meta[[i]]$tissue_source <- "Mixed/Unknown (see GEO)"
  }
}

# Save back
writeLines(toJSON(meta, pretty = TRUE, auto_unbox = TRUE), meta_path)
cat("Updated metadata_index.json with tissue_source field\n")
cat("Total datasets:", length(meta), "\n")

# Verify
m <- fromJSON(meta_path, simplifyVector = TRUE)
cat("\n=== Sample of tissue_source field ===\n")
non_tx <- m[m$dataset_type != "Transcriptome", c("gse", "dataset_type", "tissue_source")]
for (i in 1:nrow(non_tx)) {
  cat(sprintf("%-12s %-12s %s\n", non_tx$gse[i], non_tx$dataset_type[i], non_tx$tissue_source[i]))
}

# Verify a few Transcriptome
cat("\n=== Sample Transcriptome ===\n")
tx_sample <- m[m$dataset_type == "Transcriptome", c("gse", "tissue_source")][1:5, ]
for (i in 1:nrow(tx_sample)) {
  cat(sprintf("%-12s %s\n", tx_sample$gse[i], tx_sample$tissue_source[i]))
}