# Process remaining datasets
library(GEOquery)
library(writexl)
library(dplyr)
library(tibble)

BASE <- "C:/7.22_GEO_IBD"

# GSE87650 - mRNA expression
cat("=== GSE87650 ===\n")
dir <- file.path(BASE, "GSE87650")
sm <- list.files(dir, pattern="series_matrix.txt.gz", full.names=TRUE)[1]
tryCatch({
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
  cat(sprintf("  Expression: %d x %d\n", nrow(exp), ncol(exp)))
  pd <- pData(eset)
  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  rownames(si) <- rownames(pd)
  # Extract characteristics
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    }
  }
  # Print groups
  for(col in colnames(si)) {
    if(nchar(col)>0 && !col %in% c("SampleID","Title")) {
      uv <- unique(si[[col]])
      if(length(uv) <= 10) cat(sprintf("  %s: %s\n", col, paste(uv, collapse=", ")))
    }
  }
  write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(dir, "GSE87650_expression_matrix.xlsx"))
  write_xlsx(si, file.path(dir, "GSE87650_sample_info.xlsx"))
  cat("  GSE87650 done!\n")
}, error=function(e) cat(sprintf("  Error: %s\n", e$message)))

# GSE94648 - Whole blood CD/UC vs Control
cat("\n=== GSE94648 ===\n")
dir <- file.path(BASE, "GSE94648")
sm <- list.files(dir, pattern="series_matrix.txt.gz", full.names=TRUE)[1]
tryCatch({
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
  cat(sprintf("  Expression: %d x %d\n", nrow(exp), ncol(exp)))
  pd <- pData(eset)
  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  rownames(si) <- rownames(pd)
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    } else {
      si[[col]] <- vals
    }
  }
  for(col in colnames(si)) {
    if(nchar(col)>0 && !col %in% c("SampleID","Title")) {
      uv <- unique(si[[col]])
      if(length(uv) <= 10) cat(sprintf("  %s: %s\n", col, paste(uv, collapse=", ")))
    }
  }
  write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(dir, "GSE94648_expression_matrix.xlsx"))
  write_xlsx(si, file.path(dir, "GSE94648_sample_info.xlsx"))
  cat("  GSE94648 done!\n")
}, error=function(e) cat(sprintf("  Error: %s\n", e$message)))

# GSE122618 - check xlsx report
cat("\n=== GSE122618 ===\n")
dir <- file.path(BASE, "GSE122618")
f <- list.files(dir, pattern="\\.xlsx$", full.names=TRUE)[1]
if(!is.na(f)) {
  tryCatch({
    sheets <- readxl::excel_sheets(f)
    cat(sprintf("  Sheets: %s\n", paste(sheets, collapse=", ")))
    for(s in sheets[1:min(2, length(sheets))]) {
      d <- readxl::read_excel(f, sheet=s)
      cat(sprintf("  Sheet %s: %d x %d, cols: %s\n", s, nrow(d), ncol(d), paste(head(colnames(d),5), collapse=", ")))
    }
  }, error=function(e) cat(sprintf("  Error: %s\n", e$message)))
}

cat("\nAll remaining datasets processed!\n")