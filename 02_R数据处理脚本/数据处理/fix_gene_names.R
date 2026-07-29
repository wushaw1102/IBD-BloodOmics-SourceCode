# Fix: Re-save expression matrices with gene symbols instead of IDs
# For datasets that have gene names in the original data
library(readxl); library(writexl); library(dplyr); library(tidyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

# 1. GSE177044 - has gene_name column, re-save with gene_name as first col
cat("=== GSE177044: Use gene_name column ===\n")
dir <- file.path(BASE, "GSE177044")
for(f in list.files(dir, pattern="raw.*counts.*\\.csv\\.gz$", full.names=TRUE)) {
  data <- read.csv(f, check.names=FALSE)
  if("gene_name" %in% colnames(data)) {
    cat(sprintf("  %s: %d x %d, using gene_name\n", basename(f), nrow(data), ncol(data)))
    # Remove Geneid, keep gene_name
    data$Geneid <- NULL
    colnames(data)[1] <- "Gene"
    # Remove duplicates
    data <- data[!duplicated(data$Gene), ]
    out_name <- paste0(gsub("\\.csv\\.gz$", "", basename(f)), "_genesymbol.xlsx")
    write_xlsx(data, file.path(dir, out_name))
    cat(sprintf("  Saved: %s (%d genes)\n", out_name, nrow(data)))
  }
}

# 2. GSE143507 - already has Gene_name column, just rename
cat("\n=== GSE143507: Rename Gene_name column ===\n")
dir <- file.path(BASE, "GSE143507")
f <- file.path(dir, "GSE143507_TPM_expression.xlsx")
if(file.exists(f)) {
  data <- read_excel(f)
  if("Gene_name" %in% colnames(data)) {
    colnames(data)[1] <- "Gene"
    data <- data[!duplicated(data$Gene), ]
    write_xlsx(data, file.path(dir, "GSE143507_TPM_genesymbol.xlsx"))
    cat(sprintf("  Saved: %d genes\n", nrow(data)))
  }
}

# 3. GSE247146 - already has GeneSymbol column
cat("\n=== GSE247146: Use GeneSymbol column ===\n")
dir <- file.path(BASE, "GSE247146")
f <- list.files(dir, pattern="NormalizationMatrix.*\\.xlsx$", full.names=TRUE)[1]
if(file.exists(f)) {
  data <- read_excel(f)
  if("GeneSymbol" %in% colnames(data)) {
    cat(sprintf("  Original: %d x %d\n", nrow(data), ncol(data)))
    colnames(data)[1] <- "Gene"
    write_xlsx(data, file.path(dir, "GSE247146_normalized_genesymbol.xlsx"))
    cat("  Saved!\n")
  }
}

# 4. GSE155301 - has gene counts with ENSEMBL IDs, but normalized has Gene.Name
cat("\n=== GSE155301: Use Gene.Name column ===\n")
dir <- file.path(BASE, "GSE155301")
f <- file.path(dir, "GSE155301_normalized_blood_expression.xlsx")
if(file.exists(f)) {
  data <- read_excel(f)
  if("Gene.Name" %in% colnames(data)) {
    cat(sprintf("  Original: %d x %d\n", nrow(data), ncol(data)))
    colnames(data)[1] <- "Gene"
    data <- data[!duplicated(data$Gene), ]
    write_xlsx(data, file.path(dir, "GSE155301_normalized_blood_genesymbol.xlsx"))
    cat("  Saved!\n")
  }
}

# 5. GSE159034 - has ProbeID, re-read from original file
cat("\n=== GSE159034: Re-process from original ===\n")
dir <- file.path(BASE, "GSE159034")
f <- file.path(dir, "GSE159034_Linear_NormalizedExpression.txt.gz")
if(file.exists(f)) {
  data <- read.table(f, header=TRUE, row.names=1, check.names=FALSE, sep="\t")
  cat(sprintf("  Original: %d x %d\n", nrow(data), ncol(data)))
  # First column might have probe IDs, try to get GPL
  # Use existing expression matrix
  expr <- read_excel(file.path(dir, "GSE159034_expression_matrix.xlsx"))
  # The first column is ProbeID, keep as is for now
  cat("  Keeping ProbeID as identifier (no gene symbol mapping available)\n")
}

# 6. GSE161031 - raw counts, need GPL
cat("\n=== GSE161031: Re-process from original ===\n")
dir <- file.path(BASE, "GSE161031")
f <- file.path(dir, "GSE161031_CD.SP140.raw_gene_counts_matrix.tab.gz")
if(file.exists(f)) {
  data <- read.table(f, header=TRUE, row.names=1, check.names=FALSE, sep="\t")
  cat(sprintf("  Original: %d x %d\n", nrow(data), ncol(data)))
  # Ensembl IDs, can't map without org.Hs.eg.db
  cat("  Ensembl IDs - need Bioconductor for mapping\n")
}

# 7. GSE186507 - has Ensembl IDs
cat("\n=== GSE186507: Check original format ===\n")
dir <- file.path(BASE, "GSE186507")
f <- file.path(dir, "GSE186507_MSCCR_Blood_counts.txt.gz")
if(file.exists(f)) {
  con <- gzfile(f, "rt")
  hdr <- readLines(con, n=2)
  close(con)
  cat(sprintf("  Header: %s\n", substr(hdr[1], 1, 100)))
  # First column is Ensembl ID
  cat("  Ensembl IDs - need Bioconductor for mapping\n")
}

# 8. GSE191328 - featureCounts, has Geneid
cat("\n=== GSE191328: Check original format ===\n")
dir <- file.path(BASE, "GSE191328")
# Already processed, has Ensembl IDs
cat("  Ensembl IDs - need Bioconductor for mapping\n")

# 9. GSE83381 - has Ensembl IDs
cat("\n=== GSE83381: Check original format ===\n")
dir <- file.path(BASE, "GSE83381")
# Already processed, has Ensembl IDs
cat("  Ensembl IDs - need Bioconductor for mapping\n")

# 10. GSE214600 - has mouse gene symbols
cat("\n=== GSE214600: Check original format ===\n")
dir <- file.path(BASE, "GSE214600")
f <- file.path(dir, "GSE214600_Peters_et_al_raw_counts_matrix.csv.gz")
if(file.exists(f)) {
  data <- read.csv(f, check.names=FALSE)
  cat(sprintf("  Original: %d x %d\n", nrow(data), ncol(data)))
  cat(sprintf("  First col name: %s\n", colnames(data)[1]))
  cat(sprintf("  First value: %s\n", data[1,1]))
  # First column is row.names, gene IDs are in the first column
  # The .csv.gz has row names as first column with no header
  # Re-read with proper format
  data2 <- read.csv(f, row.names=1, check.names=FALSE)
  cat(sprintf("  With row names: %d x %d\n", nrow(data2), ncol(data2)))
  # These are mouse gene symbols like "0610005C13Rik"
  # Save as is (they are already gene identifiers, just mouse)
  write_xlsx(data2 %>% rownames_to_column("Gene"),
             file.path(dir, "GSE214600_raw_counts_genesymbol.xlsx"))
  cat("  Saved with gene symbols!\n")
}

cat("\nDone! Some datasets need Bioconductor servers for Ensembl-to-gene mapping.\n")