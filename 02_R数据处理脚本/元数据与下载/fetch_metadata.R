library(GEOquery)
for(gse in c("GSE143507","GSE191328","GSE83381","GSE169569","GSE169570")) {
  cat(sprintf("\n=== %s ===\n", gse))
  tryCatch({
    g <- getGEO(gse, getGPL=FALSE)
    if(is.list(g)) g <- g[[1]]
    pd <- pData(g)
    for(col in colnames(pd)) {
      vals <- as.character(pd[[col]])
      if(length(unique(vals)) <= 15 && length(unique(vals)) >= 2) {
        cat(sprintf("  %s: %s\n", col, paste(unique(vals), collapse=", ")))
      }
    }
  }, error=function(e) cat(sprintf("  Error: %s\n", e$message)))
}