# Convert GSE186963 using GPL23159 - read only needed columns
library(readxl); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

# Read GPL23159 - only probeset_id (col2) and SPOT_ID (col10)
# Use read.table with selected columns via colClasses to avoid memory issues
cat("Reading GPL23159 annotation...\n")
f <- "C:/7.22_GEO_IBD/GPL/GPL23159_annotation.txt"
# Count lines to skip header
lines <- readLines(f, n=10120)
data_start <- grep("^ID\tprobeset_id", lines)
cat(sprintf("Data starts at line: %d\n", data_start))

# Read only columns 2 and 10 using awk to pre-process
# Use system to call awk and create a temp file
tmp_map <- tempfile(fileext=".txt")
cmd <- sprintf('awk -F"\\t" \'NR>%d && NF>=10 {print $2 "\\t" $10}\' "%s" > "%s"', data_start, f, tmp_map)
system(cmd, ignore.stderr=TRUE)

# Read the mapping
cat("Reading mapping file...\n")
map <- read.table(tmp_map, header=FALSE, sep="\t", quote="",
                  stringsAsFactors=FALSE, comment.char="")
colnames(map) <- c("probe", "spot")
cat(sprintf("Mapping: %d rows\n", nrow(map)))

# Extract gene symbol from SPOT_ID
# Format: "NM_123 // RefSeq // Homo sapiens gene name (SYMBOL), mRNA."
# or "ENST... // ENSEMBL // gene description [gene_biotype:protein_coding]"
# or "CCDS... // ccdsGene // gene name [Source:HGNC Symbol;Acc:HGNC:XXXXX]"
extract_symbol <- function(spot) {
  if(is.na(spot) || spot == "") return(NA)
  # Split by first " /// "
  entries <- strsplit(spot, " /// ")[[1]]
  for(entry in entries) {
    # Look for HGNC symbol pattern
    if(grepl("Source:HGNC Symbol", entry)) {
      m <- regexpr(">([A-Z0-9][A-Z0-9a-z.-]+) \\[Source:HGNC", entry)
      if(m > 0) {
        sym <- regmatches(entry, m)
        sym <- gsub("^>| \\[Source:HGNC.*$", "", sym)
        return(sym)
      }
      # Try another pattern
      m <- regexpr("Homo sapiens .+ \\(([A-Z0-9][A-Z0-9a-z.-]+)\\)", entry)
      if(m > 0) {
        sym <- regmatches(entry, m)
        sym <- gsub(".*\\(([A-Z0-9][A-Z0-9a-z.-]+)\\).*", "\\1", sym)
        return(sym)
      }
    }
    # Try the first entry's gene symbol
    parts <- strsplit(entry, " // ")[[1]]
    if(length(parts) >= 3) {
      desc <- parts[3]
      # Try parentheses
      m <- regexpr("\\(([A-Z0-9][A-Z0-9a-z.-]+)\\)", desc)
      if(m > 0) {
        sym <- regmatches(desc, m)
        sym <- gsub("[()]", "", sym)
        return(sym)
      }
    }
  }
  return(NA)
}

cat("Extracting gene symbols...\n")
symbols <- sapply(map$spot, extract_symbol, USE.NAMES=FALSE)
map$symbol <- symbols
cat(sprintf("Symbols extracted: %d/%d\n", sum(!is.na(symbols)), nrow(map)))

# Clean up
map <- map[!is.na(map$symbol) & map$symbol != "", c("probe", "symbol")]

# Save mapping for re-use
write.table(map, file.path(BASE, "GPL", "gpl23159_clean.txt"),
            sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)
cat(sprintf("Saved clean mapping: %d rows\n", nrow(map)))

# Convert GSE186963
cat("\nConverting GSE186963...\n")
dir <- file.path(BASE, "GSE186963")
expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
expr_files <- expr_files[!grepl("and_sample|genesymbol", expr_files)]
if(length(expr_files) > 0) {
  f <- expr_files[1]
  out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
  out_path <- file.path(dir, out_name)

  if(!file.exists(out_path)) {
    data <- read_excel(f)
    ids <- as.character(data[[1]])
    cat(sprintf("Expression: %d probes\n", length(ids)))

    symbols <- map$symbol[match(ids, map$probe)]
    mapped <- sum(!is.na(symbols))
    cat(sprintf("Mapped: %d/%d\n", mapped, length(ids)))

    if(mapped >= 100) {
      data[[1]] <- symbols
      colnames(data)[1] <- "Gene"
      data <- data[!is.na(data$Gene) & data$Gene != "", ]
      if(any(duplicated(data$Gene))) {
        data <- data %>%
          group_by(Gene) %>%
          summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
          as.data.frame()
      }
      write_xlsx(data, out_path)
      cat(sprintf("Saved: %d genes\n", nrow(data)))
    }
  }
}

# Convert GSE107865
cat("\nConverting GSE107865...\n")
dir <- file.path(BASE, "GSE107865")
expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
expr_files <- expr_files[!grepl("and_sample|genesymbol", expr_files)]
if(length(expr_files) > 0) {
  f <- expr_files[1]
  out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
  out_path <- file.path(dir, out_name)

  if(!file.exists(out_path)) {
    data <- read_excel(f)
    ids <- as.character(data[[1]])
    cat(sprintf("Expression: %d probes\n", length(ids)))

    symbols <- map$symbol[match(ids, map$probe)]
    mapped <- sum(!is.na(symbols))
    cat(sprintf("Mapped: %d/%d\n", mapped, length(ids)))

    if(mapped >= 100) {
      data[[1]] <- symbols
      colnames(data)[1] <- "Gene"
      data <- data[!is.na(data$Gene) & data$Gene != "", ]
      if(any(duplicated(data$Gene))) {
        data <- data %>%
          group_by(Gene) %>%
          summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
          as.data.frame()
      }
      write_xlsx(data, out_path)
      cat(sprintf("Saved: %d genes\n", nrow(data)))
    } else {
      cat(sprintf("Only %d mapped, can't convert\n", mapped))
    }
  }
}

cat("\nDone!\n")