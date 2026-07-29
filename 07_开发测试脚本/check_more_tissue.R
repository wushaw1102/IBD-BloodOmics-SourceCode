library(readxl)

# GSE169570 - check GEO sample info which might have tissue info
cat("=== GSE169570 (miRNA) sample_info_GEO ===\n")
f <- "C:/7.22_GEO_IBD/GSE169570/GSE169570_sample_info_GEO.xlsx"
if (file.exists(f)) {
  df <- read_excel(f, n_max=5)
  cat("Columns:", paste(colnames(df), collapse=", "), "\n")
  # Check for source/tissue columns
  for (cn in colnames(df)) {
    vals <- as.character(df[[cn]])
    if (any(grepl("blood|peripheral|tissue|colon|intest|biops|mucos|rect|ileum", vals, ignore.case=TRUE))) {
      cat("  ", cn, ":", paste(unique(vals), collapse=" | ", sep=""), "\n")
    }
  }
  cat("\nFirst 3 rows:\n")
  print(head(df, 3))
}

# GSE330122 - check cell_metadata more carefully for tissue info
cat("\n=== GSE330122 (scRNA) cell_metadata - check barcode/disease ===\n")
f2 <- "C:/7.22_GEO_IBD/GSE330122/GSE330122_cell_metadata.xlsx"
df2 <- read_excel(f2, n_max=10)
# Check barcode field which showed "08_Remission_UC" - seems like blood TCR
cat("barcode values:", paste(unique(df2$barcode)[1:10], collapse=", "), "\n")
cat("orig.ident values:", paste(unique(df2$orig.ident), collapse=", "), "\n")
# Check if there's any tissue-related info
for (cn in colnames(df2)) {
  vals <- as.character(df2[[cn]])
  if (any(grepl("blood|peripheral|tissue|colon|intest|biops|mucos|rect|ileum|PBMC|PB", vals, ignore.case=TRUE))) {
    cat("  ", cn, " contains tissue info:", paste(unique(vals)[1:5], collapse=" | "), "\n")
  }
}

# GSE112611 - check beta_values file for any sample title hints
cat("\n=== GSE112611 (Methylation) beta_values first row ===\n")
f3 <- "C:/7.22_GEO_IBD/GSE112611/GSE112611_beta_values.csv"
lines <- readLines(f3, n=2)
cat("Header:", substr(lines[1], 1, 200), "\n")

# GSE191297 methylation_intensity
cat("\n=== GSE191297 (Methylation) intensity first row ===\n")
f4 <- "C:/7.22_GEO_IBD/GSE191297/GSE191297_methylation_intensity.csv"
lines2 <- readLines(f4, n=2)
cat("Header:", substr(lines2[1], 1, 200), "\n")

# Check GSE169569 for more info - might have a GEO sample info too
cat("\n=== GSE169569 files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE169569/"))

# Check GSE169569 sample info more carefully
f5 <- "C:/7.22_GEO_IBD/GSE169569/GSE169569_sample_info.xlsx"
df5 <- read_excel(f5)
cat("\nAll columns:", paste(colnames(df5), collapse=", "), "\n")
cat("nrow:", nrow(df5), "\n")
for (cn in colnames(df5)) {
  vals <- unique(as.character(df5[[cn]]))
  if (length(vals) <= 20) {
    cat("  ", cn, ":", paste(vals, collapse=" | "), "\n")
  }
}
