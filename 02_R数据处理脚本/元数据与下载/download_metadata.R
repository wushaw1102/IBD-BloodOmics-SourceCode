library(GEOquery); library(writexl); library(dplyr); library(tibble); library(limma)
BASE <- "C:/7.22_GEO_IBD"

process_with_metadata <- function(gse_id) {
  cat(sprintf("\n=== %s ===\n", gse_id))
  dir <- file.path(BASE, gse_id)

  # Download GEO series matrix
  g <- getGEO(gse_id, getGPL=FALSE)
  if(is.list(g)) g <- g[[1]]
  exp <- exprs(g)
  pd <- pData(g)

  if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
  cat(sprintf("  Expression: %d x %d\n", nrow(exp), ncol(exp)))

  # Build sample info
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
      if(length(uv) <= 15) cat(sprintf("  %s: %s\n", col, paste(uv, collapse=", ")))
    }
  }

  # Save sample info
  write_xlsx(si, file.path(dir, paste0(gse_id, "_sample_info.xlsx")))
  cat("  Saved sample info!\n")

  # Save expression matrix (already exists, but save with proper row names)
  write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"),
             file.path(dir, paste0(gse_id, "_expression_matrix.xlsx")))
  cat("  Saved expression matrix!\n")

  # DEG analysis if control+IBD groups exist
  for(col in colnames(si)) {
    vals <- as.character(si[[col]])
    has_ctrl <- any(grepl("control|healthy|non.disease", vals, ignore.case=TRUE))
    has_ibd <- any(grepl("colitis|crohn|ulcerative", vals, ignore.case=TRUE))
    if(has_ctrl && has_ibd && length(unique(vals)) <= 15) {
      cat(sprintf("  Running DEG using column: %s\n", col))
      ctrl_idx <- grepl("control|healthy|non.disease", vals, ignore.case=TRUE)
      test_idx <- grepl("colitis|crohn|ulcerative", vals, ignore.case=TRUE)
      keep <- ctrl_idx | test_idx
      cat(sprintf("  Control: %d, IBD: %d\n", sum(ctrl_idx), sum(test_idx)))

      if(sum(ctrl_idx)>=2 && sum(test_idx)>=2) {
        e_sub <- exp[, keep]
        g_sub <- factor(ifelse(grepl("colitis|crohn|ulcerative", vals[keep], ignore.case=TRUE), "IBD", "Control"),
                       levels=c("Control","IBD"))
        design <- model.matrix(~g_sub)
        fit <- lmFit(e_sub, design) %>% eBayes()
        deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$logFC
        deg$change <- "NS"
        deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
        deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
        cat(sprintf("  Up: %d, Down: %d\n", sum(deg$change=="Up"), sum(deg$change=="Down")))

        deg_dir <- file.path(dir, "DEG_results")
        dir.create(deg_dir, showWarnings=FALSE)
        write_xlsx(deg, file.path(deg_dir, paste0(gse_id, "_IBD_vs_Control_DEG.xlsx")))
        cat("  Saved DEG results!\n")
      }
      break
    }
  }
}

# Process each dataset
process_with_metadata("GSE169569")
process_with_metadata("GSE169570")
process_with_metadata("GSE83381")
process_with_metadata("GSE191328")
process_with_metadata("GSE143507")

cat("\nAll metadata processing complete!\n")