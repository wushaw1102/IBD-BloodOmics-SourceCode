library(GEOquery); library(writexl); library(dplyr); library(tibble); library(limma)
BASE <- "C:/7.22_GEO_IBD"

# For each dataset, download metadata from GEO and match to existing expression data
# Then run DEG analysis

process_dataset <- function(gse_id, expr_file, id_col, expr_is_counts=FALSE) {
  cat(sprintf("\n=== %s ===\n", gse_id))
  dir <- file.path(BASE, gse_id)

  # 1. Load expression data
  if(grepl("\\.xlsx$", expr_file)) {
    expr_data <- readxl::read_excel(file.path(dir, expr_file))
  }
  cat(sprintf("  Expression: %d x %d\n", nrow(expr_data), ncol(expr_data)-1))

  # 2. Download metadata from GEO
  g <- getGEO(gse_id, getGPL=FALSE)
  if(is.list(g)) g <- g[[1]]
  pd <- pData(g)

  # Build sample info
  si <- data.frame(SampleID = rownames(pd), Title = as.character(pd$title), stringsAsFactors=FALSE)
  rownames(si) <- rownames(pd)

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
  write_xlsx(si, file.path(dir, paste0(gse_id, "_sample_info_GEO.xlsx")))
  cat("  Saved GEO sample info!\n")

  # 3. DEG analysis if control+IBD groups exist
  if(expr_is_counts) {
    # Convert to matrix for limma
    num_cols <- sapply(expr_data, is.numeric)
    expr_mat <- as.matrix(expr_data[, num_cols])
    rownames(expr_mat) <- as.character(expr_data[[id_col]])
    # log2 CPM for counts
    lib_sizes <- colSums(expr_mat)
    cpm <- t(t(expr_mat + 1) / lib_sizes * 1e6)
    expr_mat <- log2(cpm)
  } else {
    num_cols <- sapply(expr_data, is.numeric)
    expr_mat <- as.matrix(expr_data[, num_cols])
    rownames(expr_mat) <- as.character(expr_data[[id_col]])
  }

  # Find control+IBD groups
  for(col in colnames(si)) {
    vals <- as.character(si[[col]])
    has_ctrl <- any(grepl("control|healthy|non.disease", vals, ignore.case=TRUE))
    has_ibd <- any(grepl("colitis|crohn|ulcerative", vals, ignore.case=TRUE))
    if(has_ctrl && has_ibd) {
      cat(sprintf("  DEG using: %s\n", col))
      ctrl_idx <- grepl("control|healthy", vals, ignore.case=TRUE)
      test_idx <- grepl("colitis|crohn|ulcerative", vals, ignore.case=TRUE)
      keep <- ctrl_idx | test_idx
      cat(sprintf("  Control: %d, IBD: %d\n", sum(ctrl_idx), sum(test_idx)))
      if(sum(ctrl_idx)>=2 && sum(test_idx)>=2) {
        # Match samples
        common_samples <- intersect(colnames(expr_mat), rownames(si)[keep])
        cat(sprintf("  Matched samples: %d\n", length(common_samples)))
        if(length(common_samples) >= 5) {
          e_sub <- expr_mat[, common_samples]
          g_sub <- factor(ifelse(grepl("colitis|crohn|ulcerative", si[common_samples, col], ignore.case=TRUE), "IBD", "Control"),
                         levels=c("Control","IBD"))
          design <- model.matrix(~g_sub)
          fit <- lmFit(e_sub, design) %>% eBayes()
          deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
          deg$FC <- 2^deg$logFC
          deg$change <- "NS"
          deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
          deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
          nu <- sum(deg$change=="Up", na.rm=TRUE)
          nd <- sum(deg$change=="Down", na.rm=TRUE)
          cat(sprintf("  Up: %d, Down: %d\n", nu, nd))
          deg_dir <- file.path(dir, "DEG_results")
          dir.create(deg_dir, showWarnings=FALSE)
          write_xlsx(deg, file.path(deg_dir, paste0(gse_id, "_IBD_vs_Control_DEG.xlsx")))
          cat("  Saved!\n")
        }
      }
      break
    }
  }
}

# Process each dataset
# GSE169569: miRNA data, samples named D5594, D5595 etc.
process_dataset("GSE169569", "GSE169569_miRNA_expression.xlsx", "miRNA", expr_is_counts=TRUE)

# GSE169570: miRNA data, samples named C0192, C0193 etc.
process_dataset("GSE169570", "GSE169570_miRNA_expression.xlsx", "miRNA", expr_is_counts=TRUE)

# GSE83381: RNA-seq counts, samples named cd_snp1_0h etc.
process_dataset("GSE83381", "GSE83381_raw_counts.xlsx", "Geneid", expr_is_counts=TRUE)

# GSE191328: featureCounts, samples named GSM5743705 etc.
process_dataset("GSE191328", "GSE191328_raw_counts.xlsx", "Geneid", expr_is_counts=TRUE)

# GSE143507: TPM data
process_dataset("GSE143507", "GSE143507_TPM_expression.xlsx", "Gene_name", expr_is_counts=FALSE)

cat("\nAll metadata processing complete!\n")