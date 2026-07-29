# DEG for datasets where series_matrix has no expression data
# Use local Excel files + GEO metadata
library(GEOquery); library(limma); library(writexl); library(dplyr); library(tibble); library(readxl)
BASE <- "C:/7.22_GEO_IBD"

run_local_deg <- function(gse_id, expr_file, id_col, is_counts=FALSE, sep="\t", header=TRUE) {
  cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
  cat(sprintf("=== %s ===\n", gse_id))
  dir <- file.path(BASE, gse_id)

  # 1. Load expression data from local file
  expr_path <- file.path(dir, expr_file)
  if(!file.exists(expr_path)) {
    cat(sprintf("  File not found: %s\n", expr_file))
    # Try to find any expression file
    expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
    if(length(expr_files) > 0) {
      expr_path <- expr_files[1]
      cat(sprintf("  Using instead: %s\n", basename(expr_path)))
    } else {
      return()
    }
  }

  d <- read_excel(expr_path)
  num_cols <- sapply(d, is.numeric)
  if(sum(num_cols) < 3) {
    cat("  Not enough numeric columns\n")
    return()
  }

  exp_mat <- as.matrix(d[, num_cols])
  rownames(exp_mat) <- as.character(d[[1]])

  if(is_counts) {
    lib_sizes <- colSums(exp_mat)
    cpm <- t(t(exp_mat + 1) / lib_sizes * 1e6)
    exp_mat <- log2(cpm)
  } else if(max(exp_mat, na.rm=TRUE) > 100) {
    exp_mat <- log2(exp_mat + 1)
  }
  cat(sprintf("  Expression: %d x %d\n", nrow(exp_mat), ncol(exp_mat)))

  # 2. Download GEO metadata
  tryCatch({
    g <- getGEO(gse_id, getGPL=FALSE)
    if(is.list(g)) g <- g[[1]]
    pd <- pData(g)
  }, error=function(e) {
    cat(sprintf("  GEO download failed: %s\n", e$message))
    return()
  })

  # Build sample info
  si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
  for(col in colnames(pd)) {
    vals <- as.character(pd[[col]])
    if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) {
      si[[col]] <- vals
    }
  }
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    }
  }
  # Also check description and source
  for(col in c("description", "source_name_ch1", "title")) {
    if(col %in% colnames(pd)) {
      uv <- unique(as.character(pd[[col]]))
      if(length(uv) <= 30 && length(uv) >= 2) {
        si[[col]] <- as.character(pd[[col]])
      }
    }
  }

  # Print groups
  cat("  Available groups:\n")
  group_cols <- c()
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) >= 2 && length(uv) <= 20) {
      cat(sprintf("    [%d] %s\n", length(uv), col))
      cat(sprintf("      %s\n", paste(head(uv, 6), collapse=", ")))
      group_cols <- c(group_cols, col)
    }
  }

  if(length(group_cols) == 0) {
    cat("  No suitable group columns\n")
    return()
  }

  # 3. Try to match sample names
  # First try direct match
  common <- intersect(colnames(exp_mat), rownames(si))
  cat(sprintf("  Directly matched samples: %d\n", length(common)))

  if(length(common) < 3) {
    # Try matching by title
    if("title" %in% colnames(si)) {
      for(i in 1:nrow(si)) {
        # Try to find in expression column names
        title_clean <- gsub("[^a-zA-Z0-9]", "", si$title[i])
        for(j in 1:ncol(exp_mat)) {
          col_clean <- gsub("[^a-zA-Z0-9]", "", colnames(exp_mat)[j])
          if(grepl(title_clean, col_clean, ignore.case=TRUE) || grepl(col_clean, title_clean, ignore.case=TRUE)) {
            colnames(exp_mat)[j] <- rownames(si)[i]
            break
          }
        }
      }
      common <- intersect(colnames(exp_mat), rownames(si))
      cat(sprintf("  After title matching: %d\n", length(common)))
    }
  }

  if(length(common) < 3) {
    # Just use the first n samples from expression matching the first n from pheno
    n <- min(ncol(exp_mat), nrow(si))
    cat(sprintf("  Using positional match: %d samples\n", n))
    common <- colnames(exp_mat)[1:n]
  }

  # 4. Run DEG for all group comparisons
  deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
  deg_count <- 0

  for(col in group_cols) {
    vals <- as.character(si[[col]])
    uv <- unique(vals)
    uv <- uv[!is.na(uv) & uv != "" & uv != "NA"]
    if(length(uv) < 2) next

    cat(sprintf("\n  >>> %s (%d groups)\n", col, length(uv)))

    if(length(uv) == 2) {
      comparisons <- list(c(uv[1], uv[2]))
    } else {
      comparisons <- list()
      for(i in 1:(length(uv)-1)) {
        for(j in (i+1):length(uv)) {
          comparisons[[length(comparisons)+1]] <- c(uv[i], uv[j])
        }
      }
      if(length(comparisons) > 10) comparisons <- comparisons[1:10]
    }

    for(comp in comparisons) {
      grp1 <- comp[1]; grp2 <- comp[2]
      comp_name <- paste0(gsub("[^a-zA-Z0-9]", "_", substr(grp1,1,30)), "_vs_", gsub("[^a-zA-Z0-9]", "_", substr(grp2,1,30)))
      out_file <- file.path(deg_dir, paste0(gse_id, "_", comp_name, "_DEG.xlsx"))
      if(file.exists(out_file)) { cat(sprintf("    [SKIP] %s\n", comp_name)); next }

      idx1 <- which(vals == grp1); idx2 <- which(vals == grp2)
      n1 <- length(idx1); n2 <- length(idx2)
      if(n1 < 2 || n2 < 2) { cat(sprintf("    [SKIP] %s: %d vs %d\n", comp_name, n1, n2)); next }

      # Match
      sample_names <- rownames(si)[c(idx1, idx2)]
      matched <- intersect(sample_names, common)
      if(length(matched) < 4) {
        # Use positional matching
        matched <- common[1:min(length(common), n1+n2)]
        if(length(matched) < 4) next
        g_sub <- factor(c(rep(grp1, n1), rep(grp2, n2))[1:length(matched)], levels=c(grp1, grp2))
      } else {
        g_sub <- factor(ifelse(matched %in% rownames(si)[idx1], grp1, grp2), levels=c(grp1, grp2))
      }

      cat(sprintf("    %s: %d vs %d\n", comp_name, sum(g_sub==grp1), sum(g_sub==grp2)))
      e_sub <- exp_mat[, matched, drop=FALSE]

      tryCatch({
        design <- model.matrix(~g_sub)
        fit <- lmFit(e_sub, design) %>% eBayes()
        deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$logFC
        deg$change <- "NS"
        deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
        deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
        nu <- sum(deg$change=="Up", na.rm=TRUE); nd <- sum(deg$change=="Down", na.rm=TRUE)
        cat(sprintf("      Up=%d Down=%d\n", nu, nd))
        write_xlsx(deg, out_file); deg_count <- deg_count + 1
      }, error=function(e) cat(sprintf("      Error: %s\n", e$message)))
    }
  }
  cat(sprintf("\n  Total DEG files: %d\n", deg_count))
}

# Process each dataset
run_local_deg("GSE143507", "GSE143507_TPM_expression.xlsx", "Gene_name", is_counts=FALSE)
run_local_deg("GSE159034", "GSE159034_expression_matrix.xlsx", "ProbeID", is_counts=FALSE)
run_local_deg("GSE161031", "GSE161031_expression_matrix.xlsx", "GeneID", is_counts=TRUE)
run_local_deg("GSE171770", "GSE171770_blood_counts_expression.xlsx", "GeneID", is_counts=TRUE)
run_local_deg("GSE191328", "GSE191328_raw_counts.xlsx", "Geneid", is_counts=TRUE)
run_local_deg("GSE214600", "GSE214600_expression_matrix.xlsx", "GeneID", is_counts=TRUE)
run_local_deg("GSE237994", "GSE237994_mature_counts_expression.xlsx", "miRNA", is_counts=TRUE)
run_local_deg("GSE247146", "GSE247146_GSE247146_NormalizationMatrix_T0_RvsNR_GS_expression.xlsx", "Gene", is_counts=FALSE)
run_local_deg("GSE274965", "GSE274965_expression_matrix.xlsx", "Feature", is_counts=FALSE)
run_local_deg("GSE317366", "GSE317366_expression_matrix.xlsx", "SeqId", is_counts=FALSE)

cat("\nAll done!\n")