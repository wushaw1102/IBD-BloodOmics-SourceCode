# Convert remaining GPL datasets using re-downloaded annotation files
library(readxl); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"
GPL_DIR <- file.path(BASE, "GPL")

# GPL17585 Brainarray: PROBEID, ENSEMBL, SYMBOL, GENENAME, ENTREZID
read_gpl17585 <- function() {
  f <- file.path(GPL_DIR, "GPL17585_annotation.txt")
  data <- read.table(f, header=TRUE, sep="\t", stringsAsFactors=FALSE)
  data.frame(probe=data$PROBEID, symbol=data$SYMBOL, stringsAsFactors=FALSE)
}

# GPL21464: ID, ORF, Description - use Description as gene name
read_gpl21464 <- function() {
  f <- file.path(GPL_DIR, "GPL21464_annotation.txt")
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, fill=TRUE)
  data.frame(probe=data$ID, symbol=data$Description, stringsAsFactors=FALSE)
}

# GPL23159: parse SPOT_ID for gene symbol
read_gpl23159 <- function() {
  f <- file.path(GPL_DIR, "GPL23159_annotation.txt")
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, fill=TRUE)
  # Extract gene symbol from SPOT_ID column
  # Format: "NM_123 // RefSeq // gene symbol // ..."
  parse_gene <- function(x) {
    if(is.na(x) || x == "") return(NA)
    first_entry <- strsplit(x, " /// ")[[1]][1]
    parts <- strsplit(first_entry, " // ")[[1]]
    if(length(parts) >= 3) {
      desc <- parts[3]
      # Try to extract from "gene symbol [Source:...]"
      m <- regexpr("\\S+ \\[Source:", desc)
      if(m > 0) {
        sym <- regmatches(desc, m)
        return(gsub(" \\[Source:.*", "", sym))
      }
      # Try parentheses
      m2 <- regexpr("\\(([^)]+)\\)", desc)
      if(m2 > 0) return(gsub("[()]", "", regmatches(desc, m2)[[1]]))
      return(desc)
    }
    return(NA)
  }
  symbols <- sapply(data$SPOT_ID, parse_gene)
  data.frame(probe=data$probeset_id, symbol=symbols, stringsAsFactors=FALSE)
}

# GPL8786: miRNA array - use miRNA_ID_LIST
read_gpl8786 <- function() {
  f <- file.path(GPL_DIR, "GPL8786_annotation.txt")
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, fill=TRUE)
  data.frame(probe=data$ID, symbol=data$miRNA_ID_LIST, stringsAsFactors=FALSE)
}

process_dataset <- function(gse_id, gpl_reader, label) {
  dir <- file.path(BASE, gse_id)
  expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
  expr_files <- expr_files[!grepl("and_sample|genesymbol", expr_files)]
  if(length(expr_files)==0) return()
  f <- expr_files[1]
  out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
  out_path <- file.path(dir, out_name)
  if(file.exists(out_path)) { cat(sprintf("  %s: already done\n", gse_id)); return() }

  cat(sprintf("  %s (%s)\n", gse_id, label))
  map <- gpl_reader()
  cat(sprintf("    GPL mapping: %d rows\n", nrow(map)))

  data <- read_excel(f)
  ids <- as.character(data[[1]])
  cat(sprintf("    Expression: %d probes\n", length(ids)))

  symbols <- map$symbol[match(ids, map$probe)]
  mapped <- sum(!is.na(symbols) & symbols != "" & symbols != "NA")
  cat(sprintf("    Mapped: %d/%d\n", mapped, length(ids)))

  if(mapped < 100) {
    # Try without _at suffix for GPL21464
    ids_clean <- gsub("_at$", "", ids)
    symbols <- map$symbol[match(ids_clean, map$probe)]
    mapped2 <- sum(!is.na(symbols) & symbols != "" & symbols != "NA")
    cat(sprintf("    Retry (no _at): %d/%d\n", mapped2, length(ids)))
    if(mapped2 > mapped) { mapped <- mapped2 }
    else { symbols <- map$symbol[match(ids, map$probe)] }
  }

  if(mapped >= 100) {
    data[[1]] <- symbols
    colnames(data)[1] <- "Gene"
    data <- data[!is.na(data$Gene) & data$Gene != "" & data$Gene != "NA", ]
    if(any(duplicated(data$Gene))) {
      data <- data %>%
        group_by(Gene) %>%
        summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
        as.data.frame()
    }
    write_xlsx(data, out_path)
    cat(sprintf("    Saved: %d genes\n", nrow(data)))
  } else {
    cat("    Could not map probes\n")
  }
}

cat("=== Converting remaining datasets ===\n\n")

# GSE138009 (GPL17585) - expression has 0 probes from series_matrix
# But there's a RAW.tar file that might have expression data
cat("GSE138009 (GPL17585):\n")
cat("  Series_matrix has 0 expression probes - need to use alternative data\n")

# GSE100922 (GPL21464)
cat("\nGPL21464:\n")
process_dataset("GSE100922", read_gpl21464, "GPL21464")

# GSE107865, GSE186963 (GPL23159)
cat("\nGPL23159:\n")
process_dataset("GSE107865", read_gpl23159, "GPL23159")
process_dataset("GSE186963", read_gpl23159, "GPL23159")

# GSE32273 (GPL8786 - miRNA)
cat("\nGPL8786:\n")
process_dataset("GSE32273", read_gpl8786, "GPL8786")

cat("\nDone!\n")