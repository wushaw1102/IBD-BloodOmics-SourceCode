# Process GSE138009 and convert Ensembl IDs to gene symbols
library(GEOquery); library(writexl); library(readxl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"
GPL_DIR <- file.path(BASE, "GPL")

# Part 1: GSE138009 - re-extract expression from series_matrix
cat("=== Part 1: GSE138009 ===\n")
dir <- file.path(BASE, "GSE138009")
sm <- file.path(dir, "GSE138009-GPL17586_series_matrix.txt.gz")
tryCatch({
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  cat(sprintf("Expression: %d x %d\n", nrow(exp), ncol(exp)))
  if(max(exp,na.rm=TRUE)>100) { exp <- log2(exp+1); cat("log2 transformed\n") }

  # Save expression matrix
  exp_df <- as.data.frame(exp) %>% rownames_to_column("ProbeID")
  write_xlsx(exp_df, file.path(dir, "GSE138009_expression_matrix.xlsx"))
  cat("Saved expression matrix!\n")

  # Get sample info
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
  write_xlsx(si, file.path(dir, "GSE138009_sample_info.xlsx"))
  cat("Saved sample info!\n")

  # Convert to gene symbols using GPL17585_annotation.txt
  annot_file <- file.path(GPL_DIR, "GPL17585_annotation.txt")
  if(file.exists(annot_file)) {
    cat("Converting to gene symbols...\n")
    annot <- read.table(annot_file, header=TRUE, sep="\t", stringsAsFactors=FALSE)
    cat(sprintf("Annotation: %d probes\n", nrow(annot)))

    probe_ids <- rownames(exp)
    symbols <- annot$SYMBOL[match(probe_ids, annot$PROBEID)]
    mapped <- sum(!is.na(symbols) & symbols != "NA")
    cat(sprintf("Mapped: %d/%d\n", mapped, length(probe_ids)))

    if(mapped > 100) {
      exp_symbol <- exp_df
      exp_symbol[[1]] <- symbols
      colnames(exp_symbol)[1] <- "Gene"
      exp_symbol <- exp_symbol[!is.na(exp_symbol$Gene) & exp_symbol$Gene != "" & exp_symbol$Gene != "NA", ]
      if(any(duplicated(exp_symbol$Gene))) {
        exp_symbol <- exp_symbol %>%
          group_by(Gene) %>%
          summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
          as.data.frame()
      }
      write_xlsx(exp_symbol, file.path(dir, "GSE138009_expression_genesymbol.xlsx"))
      cat(sprintf("Saved: %d genes\n", nrow(exp_symbol)))
    }
  }

  # Run DEG analysis
  cat("Running DEG analysis...\n")
  group_cols <- c()
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) >= 2 && length(uv) <= 15) {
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
          if(length(idx1) < 2 || length(idx2) < 2) next
          sample_names <- rownames(si)[c(idx1, idx2)]
          common <- intersect(sample_names, colnames(exp))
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
  }
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# Part 2: Install org.Hs.eg.db from local file
cat("\n=== Part 2: Install org.Hs.eg.db ===\n")
rdb_file <- file.path(GPL_DIR, "org.Hs.eg.db.rdb")
if(file.exists(rdb_file)) {
  # Try to copy to the package library
  lib_path <- .libPaths()[1]
  pkg_dir <- file.path(lib_path, "org.Hs.eg.db")
  if(!dir.exists(pkg_dir)) {
    cat("The .rdb file alone is not sufficient to install the package.\n")
    cat("Need the full package. Trying to install via BiocManager...\n")
  }
}

# Check if org.Hs.eg.db is already available
if(requireNamespace("org.Hs.eg.db", quietly=TRUE)) {
  cat("org.Hs.eg.db is available!\n")

  # Convert Ensembl IDs for remaining datasets
  library(org.Hs.eg.db)
  ensembl_datasets <- c("GSE159034", "GSE161031", "GSE186507", "GSE191328", "GSE83381", "GSE171770")

  for(gse_id in ensembl_datasets) {
    cat(sprintf("\n=== %s ===\n", gse_id))
    dir <- file.path(BASE, gse_id)
    expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
    expr_files <- expr_files[!grepl("and_sample|genesymbol", expr_files)]
    if(length(expr_files) == 0) next

    for(f in expr_files) {
      out_name <- gsub("\\.xlsx$", "_genesymbol.xlsx", basename(f))
      out_path <- file.path(dir, out_name)
      if(file.exists(out_path)) { cat(sprintf("  %s: already done\n", basename(f))); next }

      data <- read_excel(f)
      ids <- as.character(data[[1]])
      cat(sprintf("  %s: %d IDs\n", basename(f), length(ids)))

      # Clean Ensembl IDs (remove version)
      clean_ids <- gsub("\\..*$", "", ids)
      # For GSE171770, IDs are like "ENSG00000000005;0;0;..." - need to split
      if(gse_id == "GSE171770") {
        clean_ids <- gsub(";.*$", "", ids)
      }

      symbols <- mapIds(org.Hs.eg.db, keys=clean_ids, column="SYMBOL", keytype="ENSEMBL", multiVals="first")
      mapped <- sum(!is.na(symbols))
      cat(sprintf("  Mapped: %d/%d\n", mapped, length(ids)))

      if(mapped >= 100) {
        data[[1]] <- as.character(symbols)
        colnames(data)[1] <- "Gene"
        data <- data[!is.na(data$Gene) & data$Gene != "", ]
        if(any(duplicated(data$Gene))) {
          data <- data %>%
            group_by(Gene) %>%
            summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>%
            as.data.frame()
        }
        write_xlsx(data, out_path)
        cat(sprintf("  Saved: %d genes\n", nrow(data)))
      }
    }
  }
} else {
  cat("org.Hs.eg.db not available. Ensembl ID conversion skipped.\n")
}

cat("\nAll done!\n")