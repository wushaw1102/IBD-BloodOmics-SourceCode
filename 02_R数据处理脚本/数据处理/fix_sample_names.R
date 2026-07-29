library(GEOquery); library(writexl); library(dplyr); library(tibble); library(limma)
BASE <- "C:/7.22_GEO_IBD"

# Fix: re-extract with GSM IDs as sample names and run DEG
fix_and_deg <- function(gse_id, pattern, id_col, is_counts=FALSE) {
  cat(sprintf("\n=== %s ===\n", gse_id))
  dir <- file.path(BASE, gse_id)
  tar_file <- file.path(dir, paste0(gse_id, "_RAW.tar"))
  tmpdir <- file.path(dir, "tmp_fix")
  dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

  system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
  files <- list.files(tmpdir, pattern=pattern, full.names=TRUE)
  cat(sprintf("  Found %d files\n", length(files)))

  # Extract with GSM ID as sample name
  all_data <- list()
  for(f in files) {
    # Extract GSM ID from filename (first part before underscore)
    gsm_id <- gsub("^(GSM[0-9]+)_.*", "\\1", basename(f))
    d <- read.table(f, header=TRUE, stringsAsFactors=FALSE, sep="\t")

    if(gse_id %in% c("GSE169569", "GSE169570")) {
      # miRNA: aggregate by mir column
      d_agg <- aggregate(freq ~ mir, data=d, sum)
      all_data[[gsm_id]] <- d_agg
      colnames(all_data[[gsm_id]])[2] <- gsm_id
    } else if(gse_id == "GSE83381" && grepl("counts", f)) {
      # Counts: no header, Geneid in col1
      colnames(d) <- c("Geneid", gsm_id)
      all_data[[gsm_id]] <- d
    } else if(gse_id == "GSE191328") {
      # featureCounts: has header, skip first line
      d <- read.table(f, header=TRUE, stringsAsFactors=FALSE, skip=1)
      count_col <- ncol(d)
      all_data[[gsm_id]] <- d[, c(1, count_col)]
      colnames(all_data[[gsm_id]]) <- c("Geneid", gsm_id)
    }
    cat(".")
  }
  cat("\n")

  # Merge
  all_genes <- unique(unlist(lapply(all_data, function(x) x[[1]])))
  expr_matrix <- data.frame(Feature = all_genes, stringsAsFactors=FALSE)
  colnames(expr_matrix)[1] <- id_col
  for(sname in names(all_data)) {
    expr_matrix[[sname]] <- all_data[[sname]][[sname]][match(all_genes, all_data[[sname]][[1]])]
  }
  expr_matrix[is.na(expr_matrix)] <- 0
  cat(sprintf("  Matrix: %d x %d\n", nrow(expr_matrix), ncol(expr_matrix)-1))

  # Save
  fn <- file.path(dir, paste0(gse_id, "_", ifelse(grepl("mir|GSE169", gse_id), "miRNA", "counts"), "_expression_GSM.xlsx"))
  write_xlsx(expr_matrix, fn)
  cat("  Saved!\n")

  # Download GEO metadata
  g <- getGEO(gse_id, getGPL=FALSE)
  if(is.list(g)) g <- g[[1]]
  pd <- pData(g)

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
  write_xlsx(si, file.path(dir, paste0(gse_id, "_sample_info_GSM.xlsx")))

  # DEG analysis
  if(is_counts) {
    num_cols <- sapply(expr_matrix, is.numeric)
    expr_mat <- as.matrix(expr_matrix[, num_cols])
    rownames(expr_mat) <- as.character(expr_matrix[[id_col]])
    lib_sizes <- colSums(expr_mat)
    cpm <- t(t(expr_mat + 1) / lib_sizes * 1e6)
    expr_mat <- log2(cpm)
  } else {
    num_cols <- sapply(expr_matrix, is.numeric)
    expr_mat <- as.matrix(expr_matrix[, num_cols])
    rownames(expr_mat) <- as.character(expr_matrix[[id_col]])
  }

  for(col in colnames(si)) {
    vals <- as.character(si[[col]])
    has_ctrl <- any(grepl("control|healthy|non.disease", vals, ignore.case=TRUE))
    has_ibd <- any(grepl("colitis|crohn|ulcerative", vals, ignore.case=TRUE))
    if(has_ctrl && has_ibd) {
      cat(sprintf("  DEG using: %s\n", col))
      ctrl_idx <- grepl("control|healthy", vals, ignore.case=TRUE) | vals == "non-disease"
      test_idx <- grepl("colitis|crohn|ulcerative", vals, ignore.case=TRUE)
      keep <- ctrl_idx | test_idx
      cat(sprintf("  Control: %d, IBD: %d\n", sum(ctrl_idx), sum(test_idx)))

      if(sum(ctrl_idx)>=2 && sum(test_idx)>=2) {
        common <- intersect(colnames(expr_mat), rownames(si)[keep])
        cat(sprintf("  Matched: %d\n", length(common)))
        if(length(common) >= 5) {
          e_sub <- expr_mat[, common]
          g_sub <- factor(ifelse(grepl("colitis|crohn|ulcerative", si[common, col], ignore.case=TRUE), "IBD", "Control"),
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
          cat("  Saved DEG!\n")
        }
      }
      break
    }
  }

  unlink(tmpdir, recursive=TRUE)
}

# Process each
fix_and_deg("GSE169569", "mirna.txt.gz$", "miRNA", is_counts=TRUE)
fix_and_deg("GSE169570", "mirna.txt.gz$", "miRNA", is_counts=TRUE)
fix_and_deg("GSE83381", "ready.counts.txt.gz$", "Geneid", is_counts=TRUE)
fix_and_deg("GSE191328", "featureCounts.txt.gz$", "Geneid", is_counts=TRUE)

cat("\nAll done!\n")