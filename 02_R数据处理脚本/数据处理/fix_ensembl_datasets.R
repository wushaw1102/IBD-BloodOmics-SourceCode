# Fix datasets with Ensembl IDs by using gene symbols from original data
library(readxl); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

# GSE161031: has gene_symbol column in original
cat("=== GSE161031 ===\n")
dir <- file.path(BASE, "GSE161031")
f <- file.path(dir, "GSE161031_CD.SP140.raw_gene_counts_matrix.tab.gz")
data <- read.table(f, header=TRUE, check.names=FALSE, sep="\t", stringsAsFactors=FALSE)
cat(sprintf("Original: %d x %d\n", nrow(data), ncol(data)))
# Use gene_symbol as first column
data <- data[, c("gene_symbol", setdiff(colnames(data), c("transcript_ID","length","gene_symbol")))]
colnames(data)[1] <- "Gene"
data <- data[!duplicated(data$Gene) & data$Gene != "", ]
write_xlsx(data, file.path(dir, "GSE161031_expression_genesymbol.xlsx"))
cat(sprintf("Saved: %d genes\n", nrow(data)))

# GSE159034: has Gene Name column
cat("\n=== GSE159034 ===\n")
dir <- file.path(BASE, "GSE159034")
f <- file.path(dir, "GSE159034_Linear_NormalizedExpression.txt.gz")
data <- read.table(f, header=TRUE, check.names=FALSE, sep="\t", stringsAsFactors=FALSE)
cat(sprintf("Original: %d x %d\n", nrow(data), ncol(data)))
data <- data[, c("Gene Name", setdiff(colnames(data), c("Gene ID","Gene Name")))]
colnames(data)[1] <- "Gene"
data <- data[!duplicated(data$Gene) & data$Gene != "", ]
write_xlsx(data, file.path(dir, "GSE159034_expression_genesymbol.xlsx"))
cat(sprintf("Saved: %d genes\n", nrow(data)))

cat("\nDone!\n")