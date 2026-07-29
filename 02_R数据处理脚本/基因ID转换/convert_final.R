library(readxl); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

map <- read.table("C:/7.22_GEO_IBD/GPL/gpl23159_map.txt", header=FALSE, sep="\t", stringsAsFactors=FALSE)
colnames(map) <- c("probe","symbol")
cat(sprintf("Mapping: %d probes\n", nrow(map)))

convert <- function(gse_id) {
  dir <- file.path(BASE, gse_id)
  f <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
  f <- f[!grepl("and_sample|genesymbol", f)]
  if(length(f)==0) return()
  f <- f[1]
  out_path <- file.path(dir, gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f)))
  if(file.exists(out_path)) { cat(sprintf("  %s: already done\n", gse_id)); return() }
  data <- read_excel(f)
  ids <- as.character(data[[1]])
  symbols <- map$symbol[match(ids, map$probe)]
  mapped <- sum(!is.na(symbols))
  cat(sprintf("  %s: %d/%d mapped\n", gse_id, mapped, length(ids)))
  if(mapped >= 100) {
    data[[1]] <- symbols; colnames(data)[1] <- "Gene"
    data <- data[!is.na(data$Gene) & data$Gene != "", ]
    if(any(duplicated(data$Gene))) {
      data <- data %>% group_by(Gene) %>% summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>% as.data.frame()
    }
    write_xlsx(data, out_path)
    cat(sprintf("  Saved: %d genes\n", nrow(data)))
  }
}

cat("=== Converting ===\n")
convert("GSE186963")
convert("GSE107865")
cat("Done!\n")