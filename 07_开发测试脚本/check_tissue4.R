library(readxl)

# GSE87648 sample_info
cat("=== GSE87648 (Methylation) sample_info ===\n")
df <- read_excel("C:/7.22_GEO_IBD/GSE87648/GSE87648_sample_info.xlsx")
cat("Columns:", paste(colnames(df), collapse=", "), "\n")
print(head(df, 5))
tissue_cols <- grep("tissue|source|cell|blood|type|sample", colnames(df), ignore.case=TRUE, value=TRUE)
for (tc in tissue_cols) {
  cat(tc, ":", paste(unique(df[[tc]]), collapse=", "), "\n")
}

# GSE32148 sample_info
cat("\n=== GSE32148 (Methylation) sample_info ===\n")
df2 <- read_excel("C:/7.22_GEO_IBD/GSE32148/GSE32148_sample_info.xlsx")
cat("Columns:", paste(colnames(df2), collapse=", "), "\n")
print(head(df2, 5))
tissue_cols2 <- grep("tissue|source|cell|blood|type|sample", colnames(df2), ignore.case=TRUE, value=TRUE)
for (tc in tissue_cols2) {
  cat(tc, ":", paste(unique(df2[[tc]]), collapse=", "), "\n")
}

# GSE81961 sample_info
cat("\n=== GSE81961 (Methylation) sample_info ===\n")
df3 <- read_excel("C:/7.22_GEO_IBD/GSE81961/GSE81961_sample_info.xlsx")
cat("Columns:", paste(colnames(df3), collapse=", "), "\n")
print(head(df3, 5))
tissue_cols3 <- grep("tissue|source|cell|blood|type|sample", colnames(df3), ignore.case=TRUE, value=TRUE)
for (tc in tissue_cols3) {
  cat(tc, ":", paste(unique(df3[[tc]]), collapse=", "), "\n")
}

# GSE87640 full info
cat("\n=== GSE87640 (Methylation) full diagnosis ===\n")
df4 <- read.csv("C:/7.22_GEO_IBD/GSE87640/GSE87640_methylation_sample_info.csv")
cat("All columns:", paste(colnames(df4), collapse=", "), "\n")
print(head(df4[, c("SampleID","Title","cell_type","full_diagnosis","simplified_diagnosis")], 10))

# GSE90102 series matrix - read first 50 lines for title/summary
cat("\n=== GSE90102 (SNP) series matrix ===\n")
lines <- readLines(gzfile("C:/7.22_GEO_IBD/GSE90102/GSE90102_series_matrix.txt.gz"), n=50)
for (l in lines) {
  if (grepl("!Series_title|!Series_summary|!Series_overall_design|!Sample_title|!Sample_source", l)) {
    cat(l, "\n")
  }
}

# Check GSE319270 VDJ - read series matrix if exists
cat("\n=== GSE319270 (VDJ) files ===\n")
files <- list.files("C:/7.22_GEO_IBD/GSE319270/")
print(files)
# Try to read series matrix
sm <- list.files("C:/7.22_GEO_IBD/GSE319270/", pattern="series_matrix", full.names=TRUE, ignore.case=TRUE)
if (length(sm) > 0) {
  lines2 <- readLines(gzfile(sm[1]), n=50)
  for (l in lines2) {
    if (grepl("!Series_title|!Series_summary|!Series_overall_design|!Sample_title|!Sample_source", l)) {
      cat(l, "\n")
    }
  }
}
