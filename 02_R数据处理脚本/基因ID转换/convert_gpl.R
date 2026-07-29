# Convert probe IDs to gene symbols using local GPL annotation files
library(readxl); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"
GPL_DIR <- file.path(BASE, "GPL")

# Read GPL mapping file
read_gpl <- function(gpl_id) {
  f <- file.path(GPL_DIR, paste0(gpl_id, ".txt"))
  if(!file.exists(f)) return(NULL)
  cat(sprintf("    Reading %s...\n", gpl_id))

  # Find the data start line (first non-comment line with tab-separated columns)
  lines <- readLines(f, n=2000)
  data_start <- 0
  for(i in 1:length(lines)) {
    if(grepl("^ID\t", lines[i]) || grepl("^ID	", lines[i])) {
      data_start <- i
      break
    }
  }
  if(data_start == 0) return(NULL)

  # Read from the data start
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, skip=data_start-1, nrows=-1,
                     fill=TRUE, blank.lines.skip=TRUE)

  # Find ID and gene symbol columns
  id_col <- grep("^ID$", colnames(data), value=TRUE, ignore.case=TRUE)
  if(length(id_col)==0) id_col <- colnames(data)[1]

  # Try different gene symbol column names
  sym_col <- NULL
  for(sym_name in c("Gene.Symbol", "Gene_Symbol", "Symbol", "GENE_SYMBOL", "gene_symbols", "Gene Symbol", "Symbol")) {
    if(sym_name %in% colnames(data)) { sym_col <- sym_name; break }
  }

  if(is.null(sym_col)) {
    cat(sprintf("    Columns: %s\n", paste(colnames(data)[1:min(5, ncol(data))], collapse=", ")))
    return(NULL)
  }

  mapping <- data.frame(probe=as.character(data[[id_col]]),
                        symbol=as.character(data[[sym_col]]), stringsAsFactors=FALSE)
  # Clean (take first gene symbol if multiple)
  mapping$symbol <- sapply(strsplit(mapping$symbol, " /// "), "[", 1)
  mapping$symbol[mapping$symbol == ""] <- NA
  mapping$symbol[mapping$symbol == "---"] <- NA
  cat(sprintf("    Mapped: %d probe-gene pairs\n", sum(!is.na(mapping$symbol))))
  return(mapping)
}

# GPL6244: parse gene_assignment column (format: ACCESSION // GENE_SYMBOL // ...)
read_gpl6244 <- function() {
  f <- file.path(GPL_DIR, "GPL6244.txt")
  lines <- readLines(f)
  # Find data start
  data_start <- grep("^ID\t", lines)[1]
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, skip=data_start-1, fill=TRUE)
  parse_gene_from_assignment <- function(x) {
    if(is.na(x) || x == "---" || x == "") return(NA)
    # Take the first transcript's gene symbol (second field)
    first_entry <- strsplit(x, " /// ")[[1]][1]
    parts <- strsplit(first_entry, " // ")[[1]]
    if(length(parts) >= 2) return(parts[2])
    return(NA)
  }
  symbols <- sapply(data$gene_assignment, parse_gene_from_assignment)
  data.frame(probe=data$ID, symbol=symbols, stringsAsFactors=FALSE)
}

# GPL17585: parse gene_symbols column
read_gpl17585 <- function() {
  f <- file.path(GPL_DIR, "GPL17585.txt")
  lines <- readLines(f)
  data_start <- grep("^ID\t", lines)[1]
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, skip=data_start-1, fill=TRUE)
  # Column 14 is gene_symbols
  symbols <- as.character(data[[14]])
  symbols[symbols == ""] <- NA
  data.frame(probe=data$ID, symbol=symbols, stringsAsFactors=FALSE)
}

# GPL23159: parse SPOT_ID for gene symbol
read_gpl23159 <- function() {
  f <- file.path(GPL_DIR, "GPL23159.txt")
  lines <- readLines(f)
  data_start <- grep("^ID\t", lines)[1]
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, skip=data_start-1, fill=TRUE, nrows=100000)
  # Use probeset_id column for matching
  # SPOT_ID has format: "NM_123 // RefSeq // gene symbol // ..."
  # Extract gene symbol from the first transcript entry
  parse_gene <- function(x) {
    if(is.na(x) || x == "") return(NA)
    # First transcript entry
    first_entry <- strsplit(x, " /// ")[[1]][1]
    parts <- strsplit(first_entry, " // ")[[1]]
    # Gene symbol is usually in the description
    # Try to extract from "Homo sapiens gene symbol (SYMBOL)"
    desc <- if(length(parts) >= 3) parts[3] else NA
    if(!is.na(desc)) {
      m <- regexpr("gene_biotype:protein_coding", desc)
      if(m > 0) {
        # Extract from format: "gene symbol [Source:...]"
        m2 <- regexpr("\\S+ \\[Source:", desc)
        if(m2 > 0) {
          sym <- regmatches(desc, m2)
          sym <- gsub(" \\[Source:.*", "", sym)
          return(sym)
        }
      }
      # Try to extract from parentheses
      m3 <- regexpr("\\(([^)]+)\\)", desc)
      if(m3 > 0) {
        return(regmatches(desc, m3)[[1]] %>% gsub("[()]", "", .))
      }
      # Return the whole description as fallback
      return(desc)
    }
    return(NA)
  }
  symbols <- sapply(data$SPOT_ID, parse_gene)
  # Use probeset_id as probe identifier
  data.frame(probe=data$probeset_id, symbol=symbols, stringsAsFactors=FALSE)
}

# GPL19109: has ENTREZ_GENE_ID, use SPOT_ID as gene name
read_gpl19109 <- function() {
  f <- file.path(GPL_DIR, "GPL19109.txt")
  lines <- readLines(f)
  data_start <- grep("^ID\t", lines)[1]
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, skip=data_start-1, fill=TRUE)
  data.frame(probe=data$ID, symbol=data$SPOT_ID, stringsAsFactors=FALSE)
}

# GPL21464: Brainarray, probes are Entrez IDs (ORF column)
read_gpl21464 <- function() {
  f <- file.path(GPL_DIR, "GPL21464.txt")
  lines <- readLines(f)
  data_start <- grep("^ID\t", lines)[1]
  data <- read.table(f, header=TRUE, sep="\t", quote="", comment.char="",
                     stringsAsFactors=FALSE, skip=data_start-1, fill=TRUE)
  # Use Description as gene name
  # Clean up description (remove "//" parts)
  data.frame(probe=data$ID, symbol=data$Description, stringsAsFactors=FALSE)
}

# Process each dataset with its GPL
process_dataset <- function(gse_id, gpl_id, special=FALSE) {
  dir <- file.path(BASE, gse_id)
  expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
  expr_files <- expr_files[!grepl("and_sample|genesymbol", expr_files)]
  if(length(expr_files)==0) return()
  f <- expr_files[1]

  out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
  out_path <- file.path(dir, out_name)
  if(file.exists(out_path)) { cat(sprintf("  %s: already done\n", gse_id)); return() }

  cat(sprintf("  %s (GPL %s)\n", gse_id, gpl_id))

  # Get mapping
  if(special == "gpl6244") {
    map <- read_gpl6244()
  } else if(special == "gpl17585") {
    map <- read_gpl17585()
  } else if(special == "gpl21464") {
    map <- read_gpl21464()
  } else if(special == "gpl23159") {
    map <- read_gpl23159()
  } else if(special == "gpl19109") {
    map <- read_gpl19109()
  } else {
    map <- read_gpl(gpl_id)
  }
  if(is.null(map)) { cat("    No mapping available\n"); return() }

  # Load expression
  data <- read_excel(f)
  ids <- as.character(data[[1]])
  cat(sprintf("    Expression: %d probes\n", length(ids)))

  # Map
  symbols <- map$symbol[match(ids, map$probe)]
  mapped <- sum(!is.na(symbols) & symbols != "")
  cat(sprintf("    Mapped: %d/%d\n", mapped, length(ids)))

  if(mapped < 100) {
    cat("    Too few mapped, trying alternative matching...\n")
    symbols <- map$symbol[match(toupper(ids), toupper(map$probe))]
    mapped <- sum(!is.na(symbols) & symbols != "")
    cat(sprintf("    After retry: %d/%d\n", mapped, length(ids)))
  }

  if(mapped >= 100) {
    data[[1]] <- symbols
    colnames(data)[1] <- "Gene"
    data <- data[!is.na(data$Gene) & data$Gene != "", ]
    # Dedup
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

# Process all datasets
cat("=== Converting probe IDs to gene symbols ===\n\n")

# GPL570: GSE11499, GSE33943 (Affy U133 Plus 2.0)
cat("GPL570:\n")
process_dataset("GSE11499", "GPL570")
process_dataset("GSE33943", "GPL570")

# GPL13158: GSE100833, GSE66824 (Affy U133 Plus 2.0)
cat("GPL13158:\n")
process_dataset("GSE100833", "GPL13158")
process_dataset("GSE66824", "GPL13158")

# GPL10558: GSE169568, GSE86434, GSE87650 (Illumina HT-12)
cat("GPL10558:\n")
process_dataset("GSE169568", "GPL10558")
process_dataset("GSE86434", "GPL10558")
process_dataset("GSE87650", "GPL10558")

# GPL6244: GSE126124, GSE21231 (Gene 1.0 ST)
cat("GPL6244:\n")
process_dataset("GSE126124", "GPL6244", special="gpl6244")
process_dataset("GSE21231", "GPL6244", special="gpl6244")

# GPL17585: GSE138009
cat("GPL17585:\n")
process_dataset("GSE138009", "GPL17585", special="gpl17585")

# GPL19109: GSE94648
cat("GPL19109:\n")
process_dataset("GSE94648", "GPL19109", special="gpl19109")

# GPL21185: GSE242140
cat("GPL21185:\n")
process_dataset("GSE242140", "GPL21185")

# GPL21464: GSE100922
cat("GPL21464:\n")
process_dataset("GSE100922", "GPL21464", special="gpl21464")

# GPL23159: GSE107865, GSE186963
cat("GPL23159:\n")
process_dataset("GSE107865", "GPL23159", special="gpl23159")
process_dataset("GSE186963", "GPL23159", special="gpl23159")

# GPL8786: GSE32273
cat("GPL8786:\n")
process_dataset("GSE32273", "GPL8786")

cat("\nDone!\n")