# Process 4 new datasets
library(GEOquery); library(writexl); library(readxl); library(dplyr); library(tibble); library(limma)
BASE <- "C:/7.22_GEO_IBD"
NEW <- file.path(BASE, "new")
GPL_DIR <- file.path(BASE, "GPL")

# ============ 1. GSE138009: GPL17585 series_matrix ============
cat("=== GSE138009: GPL17585 expression ===\n")
dir <- file.path(NEW, "GSE138009")
out_dir <- file.path(BASE, "GSE138009")
dir.create(out_dir, showWarnings=FALSE)

sm <- file.path(dir, "GSE138009-GPL17585_series_matrix.txt.gz")
tryCatch({
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  cat(sprintf("Expression: %d x %d\n", nrow(exp), ncol(exp)))
  if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)

  exp_df <- as.data.frame(exp) %>% rownames_to_column("ProbeID")
  write_xlsx(exp_df, file.path(out_dir, "GSE138009_expression_matrix.xlsx"))
  cat("Saved expression matrix!\n")

  # Sample info
  pd <- pData(eset)
  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    }
  }
  write_xlsx(si, file.path(out_dir, "GSE138009_sample_info.xlsx"))
  cat("Saved sample info!\n")

  # Convert to gene symbols using GPL17585_annotation
  annot <- read.table(file.path(GPL_DIR, "GPL17585_annotation.txt"), header=TRUE, sep="\t", stringsAsFactors=FALSE)
  symbols <- annot$SYMBOL[match(rownames(exp), annot$PROBEID)]
  mapped <- sum(!is.na(symbols) & symbols != "NA")
  cat(sprintf("Mapped: %d/%d\n", mapped, nrow(exp)))

  if(mapped > 100) {
    exp_sym <- exp_df
    exp_sym[[1]] <- symbols
    colnames(exp_sym)[1] <- "Gene"
    exp_sym <- exp_sym[!is.na(exp_sym$Gene) & exp_sym$Gene != "" & exp_sym$Gene != "NA", ]
    if(any(duplicated(exp_sym$Gene))) {
      exp_sym <- exp_sym %>% group_by(Gene) %>% summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>% as.data.frame()
    }
    write_xlsx(exp_sym, file.path(out_dir, "GSE138009_expression_genesymbol.xlsx"))
    cat(sprintf("Saved: %d genes\n", nrow(exp_sym)))
  }

  # DEG
  cat("DEG analysis...\n")
  group_cols <- c()
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) >= 2 && length(uv) <= 15) group_cols <- c(group_cols, col)
  }
  for(col in group_cols) {
    vals <- as.character(si[[col]])
    uv <- unique(vals); uv <- uv[!is.na(uv) & uv != ""]
    if(length(uv) < 2) next
    deg_dir <- file.path(out_dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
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
          comp_name <- paste0(gsub("[^a-zA-Z0-9]","_",substr(grp1,1,20)), "_vs_", gsub("[^a-zA-Z0-9]","_",substr(grp2,1,20)))
          write_xlsx(deg, file.path(deg_dir, paste0("GSE138009_", comp_name, "_DEG.xlsx")))
          cat(sprintf("  %s vs %s: Up=%d Down=%d\n", grp1, grp2, nu, nd))
        }
      }
    }
  }
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# ============ 2. GSE190564: series_matrix ============
cat("\n=== GSE190564: series_matrix ===\n")
dir <- file.path(NEW, "GSE190564")
out_dir <- file.path(BASE, "GSE190564")
dir.create(out_dir, showWarnings=FALSE)

sm <- file.path(dir, "GSE190564_series_matrix.txt.gz")
tryCatch({
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  cat(sprintf("Expression: %d x %d\n", nrow(exp), ncol(exp)))
  if(nrow(exp) > 0) {
    if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
    write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(out_dir, "GSE190564_expression_matrix.xlsx"))

    pd <- pData(eset)
    si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
    for(col in grep("characteristics", colnames(pd), value=TRUE)) {
      vals <- as.character(pd[[col]])
      parts <- strsplit(vals[1], ": ")[[1]]
      if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
    }
    write_xlsx(si, file.path(out_dir, "GSE190564_sample_info.xlsx"))
    cat("Saved!\n")
  }
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# ============ 3. GSE87650: methylation data ============
cat("\n=== GSE87650: methylation data ===\n")
dir <- file.path(NEW, "GSE87650")
out_dir <- file.path(BASE, "GSE87650")

# Process methylation series matrix
sm <- file.path(dir, "GSE87650-GPL13534_series_matrix.txt.gz")
tryCatch({
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  cat(sprintf("Methylation expression: %d x %d\n", nrow(exp), ncol(exp)))
  if(nrow(exp) > 0) {
    write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(out_dir, "GSE87650_methylation_beta.xlsx"))

    pd <- pData(eset)
    si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
    for(col in grep("characteristics", colnames(pd), value=TRUE)) {
      vals <- as.character(pd[[col]])
      parts <- strsplit(vals[1], ": ")[[1]]
      if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
    }
    write_xlsx(si, file.path(out_dir, "GSE87650_methylation_sample_info.xlsx"))
    cat("Saved methylation data!\n")
  }
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# ============ 4. GSE244831: series_matrix ============
cat("\n=== GSE244831: series_matrix ===\n")
dir <- file.path(NEW, "GSE244831")
out_dir <- file.path(BASE, "GSE244831")
dir.create(out_dir, showWarnings=FALSE)

for(sm_file in list.files(dir, pattern="series_matrix.txt.gz$", full.names=TRUE)) {
  tryCatch({
    eset <- getGEO(filename=sm_file, getGPL=FALSE)
    exp <- exprs(eset)
    cat(sprintf("  %s: %d x %d\n", basename(sm_file), nrow(exp), ncol(exp)))
    if(nrow(exp) > 0) {
      write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(out_dir, paste0(basename(gsub("\\.txt\\.gz$","",sm_file)), "_expression.xlsx")))
      pd <- pData(eset)
      si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
      for(col in grep("characteristics", colnames(pd), value=TRUE)) {
        vals <- as.character(pd[[col]])
        parts <- strsplit(vals[1], ": ")[[1]]
        if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
      }
      write_xlsx(si, file.path(out_dir, paste0(basename(gsub("\\.txt\\.gz$","",sm_file)), "_sample_info.xlsx")))
      cat("  Saved!\n")
    }
  }, error=function(e) cat(sprintf("  Error: %s\n", e$message)))
}

cat("\nDone!\n")