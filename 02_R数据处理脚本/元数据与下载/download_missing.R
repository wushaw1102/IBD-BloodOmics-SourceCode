# Download missing datasets and process them
library(GEOquery); library(writexl); library(limma); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

# 1. GSE122618 - already has RawCounts, just save as expression matrix
cat("=== GSE122618: Save RawCounts as expression matrix ===\n")
dir <- file.path(BASE, "GSE122618")
if(file.exists(file.path(dir, "GSE122618_RawCounts.xlsx"))) {
  d <- readxl::read_excel(file.path(dir, "GSE122618_RawCounts.xlsx"))
  cat(sprintf("  RawCounts: %d x %d\n", nrow(d), ncol(d)))
  write_xlsx(d, file.path(dir, "GSE122618_expression_matrix.xlsx"))
  cat("  Saved as expression matrix!\n")

  # Also try to get GEO metadata
  tryCatch({
    g <- getGEO("GSE122618", getGPL=FALSE)
    if(is.list(g)) g <- g[[1]]
    pd <- pData(g)
    si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
    for(col in grep("characteristics", colnames(pd), value=TRUE)) {
      vals <- as.character(pd[[col]])
      parts <- strsplit(vals[1], ": ")[[1]]
      if(length(parts)==2) {
        key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
        si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
      }
    }
    write_xlsx(si, file.path(dir, "GSE122618_sample_info.xlsx"))
    cat("  Saved sample info!\n")
  }, error=function(e) cat("  GEO error:", e$message, "\n"))
}

# 2. GSE190564 - download from GEO
cat("\n=== GSE190564: Download from GEO ===\n")
dir <- file.path(BASE, "GSE190564")
tryCatch({
  g <- getGEO("GSE190564", getGPL=FALSE, destdir=dir)
  if(is.list(g)) g <- g[[1]]
  exp <- exprs(g)
  pd <- pData(g)
  if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
  cat(sprintf("  Expression: %d x %d\n", nrow(exp), ncol(exp)))

  write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"),
             file.path(dir, "GSE190564_expression_matrix.xlsx"))

  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    }
  }
  write_xlsx(si, file.path(dir, "GSE190564_sample_info.xlsx"))
  cat("  Saved!\n")

  # Run DEG
  group_cols <- c()
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) >= 2 && length(uv) <= 20) {
      cat(sprintf("  Group: %s (%d levels)\n", col, length(uv)))
      group_cols <- c(group_cols, col)
    }
  }

  if(length(group_cols) > 0) {
    deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
    for(col in group_cols) {
      vals <- as.character(si[[col]])
      uv <- unique(vals); uv <- uv[!is.na(uv) & uv != ""]
      if(length(uv) < 2) next
      for(i in 1:min(length(uv)-1, 5)) {
        for(j in (i+1):min(length(uv), i+5)) {
          grp1 <- uv[i]; grp2 <- uv[j]
          idx1 <- which(vals == grp1); idx2 <- which(vals == grp2)
          if(length(idx1)<2 || length(idx2)<2) next
          common <- intersect(c(rownames(si)[idx1], rownames(si)[idx2]), colnames(exp))
          if(length(common) < 4) next
          e_sub <- exp[, common]
          g_sub <- factor(ifelse(common %in% rownames(si)[idx1], grp1, grp2), levels=c(grp1, grp2))
          design <- model.matrix(~g_sub)
          fit <- lmFit(e_sub, design) %>% eBayes()
          deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
          deg$FC <- 2^deg$logFC; deg$change <- "NS"
          deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
          deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
          nu <- sum(deg$change=="Up",na.rm=TRUE); nd <- sum(deg$change=="Down",na.rm=TRUE)
          if(nu+nd > 0) {
            comp_name <- paste0(gsub("[^a-zA-Z0-9]","_",grp1), "_vs_", gsub("[^a-zA-Z0-9]","_",grp2))
            write_xlsx(deg, file.path(deg_dir, paste0("GSE190564_", comp_name, "_DEG.xlsx")))
            cat(sprintf("  DEG: %s vs %s: Up=%d Down=%d\n", grp1, grp2, nu, nd))
          }
        }
      }
    }
  }
}, error=function(e) cat("  Download error:", e$message, "\n"))

# 3. GSE125527 - scRNA: process UMI sparse matrix
cat("\n=== GSE125527: Process scRNA ===\n")
dir <- file.path(BASE, "GSE125527")
# Check if we can build a pseudo-bulk expression matrix
# The UMI_cell_table_sparse is huge (196MB), but we can load cell metadata
if(file.exists(file.path(dir, "GSE125527_cell_metadata.csv.gz"))) {
  md <- read.csv(file.path(dir, "GSE125527_cell_metadata.csv.gz"))
  cat(sprintf("  Cell metadata: %d x %d\n", nrow(md), ncol(md)))
  cat("  Columns:", paste(colnames(md), collapse=", "), "\n")
  # Save as sample info
  write_xlsx(md, file.path(dir, "GSE125527_sample_info.xlsx"))
  cat("  Saved sample info!\n")
}

# 4. GSE250488 - scRNA: try to load h5ad or rds
cat("\n=== GSE250488: Process scRNA ===\n")
dir <- file.path(BASE, "GSE250488")
if(file.exists(file.path(dir, "GSE250488_blood_RNA.rds.gz"))) {
  # Try to load rds
  tryCatch({
    library(Seurat)
    data <- readRDS(gzfile(file.path(dir, "GSE250488_blood_RNA.rds.gz")))
    cat(sprintf("  Seurat object: %d cells x %d features\n", ncol(data), nrow(data)))
    # Save metadata
    md <- data@meta.data
    write_xlsx(md, file.path(dir, "GSE250488_cell_metadata.xlsx"))
    cat("  Saved cell metadata!\n")
    # Extract expression matrix (subset to first 1000 genes)
    expr <- GetAssayData(data, slot="counts")[1:min(1000, nrow(data)), ]
    expr_df <- as.data.frame(as.matrix(expr)) %>% rownames_to_column("Gene")
    write_xlsx(expr_df, file.path(dir, "GSE250488_expression_subset.xlsx"))
    cat("  Saved expression subset!\n")
  }, error=function(e) cat("  Seurat error:", e$message, "\n"))
}

# 5. GSE330122 - scRNA: Seurat RDS
cat("\n=== GSE330122: Process scRNA ===\n")
dir <- file.path(BASE, "GSE330122")
if(file.exists(file.path(dir, "GSE330122_integrated_seurat_object_all12donors.rds"))) {
  tryCatch({
    library(Seurat)
    data <- readRDS(file.path(dir, "GSE330122_integrated_seurat_object_all12donors.rds"))
    cat(sprintf("  Seurat object: %d cells x %d features\n", ncol(data), nrow(data)))
    md <- data@meta.data
    write_xlsx(md, file.path(dir, "GSE330122_cell_metadata.xlsx"))
    cat("  Saved cell metadata!\n")
  }, error=function(e) cat("  Seurat error:", e$message, "\n"))
}

cat("\nAll done!\n")