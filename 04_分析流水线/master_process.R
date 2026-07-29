###############################################################################
# IBD外周血数据集全面处理脚本
# Master Process: 提取表达谱 -> 样本信息 -> Excel导出 -> 差异分析
# 支持: 芯片数据(series_matrix), NGS数据(counts), 甲基化, miRNA, scRNA等
###############################################################################

rm(list=ls())

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(DESeq2)
  library(writexl)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

BASE_DIR <- "C:/7.22_GEO_IBD"
setwd(BASE_DIR)

# ============== 工具函数 ==============

# 提取系列矩阵中的样本信息
extract_sample_info_from_series_matrix <- function(eset) {
  pd <- pData(eset)
  colnames(pd) <- make.names(colnames(pd))

  # 查找分组信息列
  group_cols <- grep("disease|diagnosis|group|condition|status|source|title|characteristics",
                     colnames(pd), value=TRUE, ignore.case=TRUE)

  si <- data.frame(SampleID = rownames(pd), row.names = rownames(pd))

  if("title" %in% colnames(pd)) si$Title <- as.character(pd$title)
  if("geo_accession" %in% colnames(pd)) si$GEO_Accession <- as.character(pd$geo_accession)

  for(col in group_cols) {
    tryCatch({
      vals <- as.character(pd[[col]])
      si[[col]] <- vals
    }, error=function(e) NULL)
  }

  # 处理characteristics列
  char_cols <- grep("characteristics", colnames(pd), value=TRUE, ignore.case=TRUE)
  for(col in char_cols) {
    tryCatch({
      vals <- as.character(pd[[col]])
      parts <- strsplit(vals, ": ")
      keys <- sapply(parts, `[`, 1)
      if(length(unique(keys)) == 1) {
        values <- sapply(parts, `[`, 2)
        key_name <- gsub("[^a-zA-Z0-9]", "_", unique(keys))
        si[[key_name]] <- values
      }
    }, error=function(e) NULL)
  }

  return(si)
}

# 自动检测分组
detect_groups <- function(si) {
  for(col in colnames(si)) {
    col_lower <- tolower(col)
    if(grepl("disease|diagnosis|group|condition|status", col_lower)) {
      vals <- unique(na.omit(as.character(si[[col]])))
      if(length(vals) >= 2 && length(vals) <= 10) {
        has_control <- any(grepl("control|healthy|normal", vals, ignore.case=TRUE))
        has_ibd <- any(grepl("ibd|uc|cd|colitis|crohn", vals, ignore.case=TRUE))
        return(list(column=col, values=vals, has_control=has_control, has_ibd=has_ibd, detail=paste(vals, collapse=", ")))
      }
    }
  }
  return(list(column=NA, values=NA, has_control=FALSE, has_ibd=FALSE, detail="No group info found"))
}

# 安全导出Excel
safe_write_xlsx <- function(data, filepath) {
  tryCatch({
    dir.create(dirname(filepath), showWarnings=FALSE, recursive=TRUE)
    if(is.data.frame(data)) {
      write_xlsx(list(Sheet1=data), filepath)
    } else if(is.list(data) && !is.data.frame(data)) {
      write_xlsx(data, filepath)
    }
    cat(sprintf("    -> Saved: %s\n", basename(filepath)))
    return(TRUE)
  }, error=function(e) {
    cat(sprintf("    !! Excel write failed: %s\n", e$message))
    csv_path <- sub("\\.xlsx$", ".csv", filepath)
    if(is.data.frame(data)) {
      tryCatch(write.csv(data, csv_path, row.names=FALSE), error=function(e2) NULL)
    }
    return(FALSE)
  })
}

# ============== 处理函数 ==============

# 1. 处理系列矩阵文件 (芯片数据)
process_series_matrix <- function(gse_dir, gse_id) {
  cat(sprintf("\n[%s] Processing series_matrix (microarray)...\n", gse_id))

  sm_files <- list.files(gse_dir, pattern="series_matrix.txt.gz$", full.names=TRUE)
  if(length(sm_files) == 0) {
    cat(sprintf("  !! No series_matrix file found in %s\n", gse_dir))
    return(NULL)
  }

  results <- list()

  for(sm_file in sm_files) {
    cat(sprintf("  Loading: %s\n", basename(sm_file)))

    tryCatch({
      eset <- getGEO(filename=sm_file, getGPL=FALSE)
      exp_mat <- exprs(eset)

      if(max(exp_mat, na.rm=TRUE) > 100) {
        cat(sprintf("    log2 transform (max=%.0f)\n", max(exp_mat, na.rm=TRUE)))
        exp_mat <- log2(exp_mat + 1)
      }

      cat(sprintf("    Expression: %d probes x %d samples\n", nrow(exp_mat), ncol(exp_mat)))

      si <- extract_sample_info_from_series_matrix(eset)
      cat(sprintf("    Sample info: %d columns\n", ncol(si)))

      grp <- detect_groups(si)
      cat(sprintf("    Groups: %s\n", grp$detail))

      # 保存表达谱
      expr_df <- as.data.frame(exp_mat) %>% rownames_to_column("ProbeID")
      safe_write_xlsx(expr_df, file.path(gse_dir, paste0(gse_id, "_expression_matrix.xlsx")))

      # 保存样本信息
      safe_write_xlsx(si, file.path(gse_dir, paste0(gse_id, "_sample_info.xlsx")))

      # 合并保存
      safe_write_xlsx(list(
        Expression_Matrix = expr_df,
        Sample_Info = si
      ), file.path(gse_dir, paste0(gse_id, "_expression_and_sample_info.xlsx")))

      results[[basename(sm_file)]] <- list(
        exp = exp_mat,
        si = si,
        group = grp
      )

    }, error=function(e) {
      cat(sprintf("  !! Error processing %s: %s\n", sm_file, e$message))
    })
  }

  return(results)
}

# 2. 处理预处理的表达文件
process_preprocessed_file <- function(gse_dir, gse_id, file_pattern, sep=",", header=TRUE, row_col=1) {
  cat(sprintf("\n[%s] Processing pre-processed file: %s\n", gse_id, file_pattern))

  files <- list.files(gse_dir, pattern=file_pattern, full.names=TRUE)
  if(length(files) == 0) {
    cat(sprintf("  !! No file matching '%s'\n", file_pattern))
    return(NULL)
  }

  for(f in files) {
    cat(sprintf("  Reading: %s\n", basename(f)))
    tryCatch({
      data <- read.table(f, sep=sep, header=header, row.names=row_col,
                        stringsAsFactors=FALSE, check.names=FALSE, quote="\"")
      cat(sprintf("    Dim: %d x %d\n", nrow(data), ncol(data)))

      # 从列名推断分组
      sample_names <- colnames(data)
      si <- data.frame(SampleID = sample_names, row.names=sample_names)

      inferred_groups <- unique(gsub("[0-9].*$", "", sample_names))
      if(length(inferred_groups) >= 2 && length(inferred_groups) <= 10) {
        si$Inferred_Group <- gsub("[0-9].*$", "", sample_names)
        cat(sprintf("    Inferred groups: %s\n", paste(inferred_groups, collapse=", ")))
      }

      out_name <- paste0(gse_id, "_", gsub("\\.(csv|tsv|txt)\\.gz$", "", basename(f)), "_expression.xlsx")
      safe_write_xlsx(data, file.path(gse_dir, out_name))

      si_out_name <- paste0(gse_id, "_", gsub("\\.(csv|tsv|txt)\\.gz$", "", basename(f)), "_sample_info.xlsx")
      safe_write_xlsx(si, file.path(gse_dir, si_out_name))

      return(list(data=data, si=si))

    }, error=function(e) {
      cat(sprintf("  !! Error: %s\n", e$message))
    })
  }
  return(NULL)
}

# 3. GSE171770
process_gse171770 <- function(gse_dir) {
  cat("\n[GSE171770] Processing blood counts + clinical info...\n")
  tryCatch({
    counts <- read.csv(file.path(gse_dir, "GSE171770_RawCounts_blood_Olamkicept.csv.gz"),
                       row.names=1, check.names=FALSE)
    cat(sprintf("  Blood counts: %d x %d\n", nrow(counts), ncol(counts)))
    expr_df <- as.data.frame(counts) %>% rownames_to_column("GeneID")
    safe_write_xlsx(expr_df, file.path(gse_dir, "GSE171770_blood_counts_expression.xlsx"))

    if(file.exists(file.path(gse_dir, "GSE171770_Clinical_Information_FUTURE.xlsx"))) {
      clin <- read_excel(file.path(gse_dir, "GSE171770_Clinical_Information_FUTURE.xlsx"))
      cat(sprintf("  Clinical info: %d x %d\n", nrow(clin), ncol(clin)))
      safe_write_xlsx(clin, file.path(gse_dir, "GSE171770_sample_info.xlsx"))
    }
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 4. GSE177044
process_gse177044 <- function(gse_dir) {
  cat("\n[GSE177044] Processing raw counts...\n")
  files <- list.files(gse_dir, pattern="raw.*counts.*\\.csv\\.gz", full.names=TRUE)
  for(f in files) {
    tryCatch({
      data <- read.csv(f, row.names=1, check.names=FALSE)
      cat(sprintf("  %s: %d x %d\n", basename(f), nrow(data), ncol(data)))
      sn <- colnames(data)
      expr_df <- as.data.frame(data) %>% rownames_to_column("GeneID")
      base <- gsub("\\.csv\\.gz$", "", basename(f))
      safe_write_xlsx(expr_df, file.path(gse_dir, paste0(base, "_expression.xlsx")))
      si <- data.frame(SampleID=sn, row.names=sn)
      safe_write_xlsx(si, file.path(gse_dir, paste0(base, "_sample_info.xlsx")))
    }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
  }
}

# 5. GSE186507
process_gse186507 <- function(gse_dir) {
  cat("\n[GSE186507] Processing MSCCR blood counts...\n")
  tryCatch({
    counts <- read.table(file.path(gse_dir, "GSE186507_MSCCR_Blood_counts.txt.gz"),
                        header=TRUE, row.names=1, check.names=FALSE)
    cat(sprintf("  Counts: %d x %d\n", nrow(counts), ncol(counts)))
    safe_write_xlsx(as.data.frame(counts) %>% rownames_to_column("GeneID"),
                   file.path(gse_dir, "GSE186507_expression_matrix.xlsx"))
    si <- data.frame(SampleID=colnames(counts), row.names=colnames(counts))
    safe_write_xlsx(si, file.path(gse_dir, "GSE186507_sample_info.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 6. GSE214600
process_gse214600 <- function(gse_dir) {
  cat("\n[GSE214600] Processing raw counts matrix...\n")
  tryCatch({
    data <- read.csv(file.path(gse_dir, "GSE214600_Peters_et_al_raw_counts_matrix.csv.gz"),
                    row.names=1, check.names=FALSE)
    cat(sprintf("  Counts: %d x %d\n", nrow(data), ncol(data)))
    safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("GeneID"),
                   file.path(gse_dir, "GSE214600_expression_matrix.xlsx"))
    si <- data.frame(SampleID=colnames(data), row.names=colnames(data))
    safe_write_xlsx(si, file.path(gse_dir, "GSE214600_sample_info.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 7. GSE247146
process_gse247146 <- function(gse_dir) {
  cat("\n[GSE247146] Processing Excel matrices...\n")
  for(f in list.files(gse_dir, pattern="\\.xlsx$", full.names=TRUE)) {
    tryCatch({
      data <- read_excel(f)
      cat(sprintf("  %s: %d x %d\n", basename(f), nrow(data), ncol(data)))
      safe_write_xlsx(data, file.path(gse_dir, paste0("GSE247146_", gsub("\\.xlsx$", "_expression.xlsx", basename(f)))))
    }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
  }
}

# 8. GSE317366
process_gse317366 <- function(gse_dir) {
  cat("\n[GSE317366] Processing SomaScan data...\n")
  tryCatch({
    data <- read_excel(file.path(gse_dir, "GSE317366_SomaScan_1-3k_pediatric_IBD_raw_data.xlsx"))
    cat(sprintf("  SomaScan: %d x %d\n", nrow(data), ncol(data)))
    safe_write_xlsx(data, file.path(gse_dir, "GSE317366_expression_matrix.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 9. GSE155301
process_gse155301 <- function(gse_dir) {
  cat("\n[GSE155301] Processing gene counts...\n")
  tryCatch({
    counts <- read.csv(file.path(gse_dir, "GSE155301_gene_counts.csv.gz"),
                      row.names=1, check.names=FALSE)
    cat(sprintf("  Raw counts: %d x %d\n", nrow(counts), ncol(counts)))
    safe_write_xlsx(as.data.frame(counts) %>% rownames_to_column("GeneID"),
                   file.path(gse_dir, "GSE155301_gene_counts_expression.xlsx"))

    blood <- read.table(file.path(gse_dir, "GSE155301_normalized_gene_counts_blood.tsv.gz"),
                       header=TRUE, row.names=1, check.names=FALSE, sep="\t")
    cat(sprintf("  Normalized blood: %d x %d\n", nrow(blood), ncol(blood)))
    safe_write_xlsx(as.data.frame(blood) %>% rownames_to_column("GeneID"),
                   file.path(gse_dir, "GSE155301_normalized_blood_expression.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 10. GSE155302
process_gse155302 <- function(gse_dir) {
  cat("\n[GSE155302] Processing miRNA counts...\n")
  tryCatch({
    mirna <- read.csv(file.path(gse_dir, "GSE155302_miRNA_counts.csv.gz"),
                     row.names=1, check.names=FALSE)
    cat(sprintf("  miRNA counts: %d x %d\n", nrow(mirna), ncol(mirna)))
    safe_write_xlsx(as.data.frame(mirna) %>% rownames_to_column("miRNA"),
                   file.path(gse_dir, "GSE155302_miRNA_expression.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 11. GSE159034
process_gse159034 <- function(gse_dir) {
  cat("\n[GSE159034] Processing linear normalized expression...\n")
  tryCatch({
    data <- read.table(file.path(gse_dir, "GSE159034_Linear_NormalizedExpression.txt.gz"),
                      header=TRUE, row.names=1, check.names=FALSE, sep="\t")
    cat(sprintf("  Expression: %d x %d\n", nrow(data), ncol(data)))
    safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("ProbeID"),
                   file.path(gse_dir, "GSE159034_expression_matrix.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 12. GSE161031
process_gse161031 <- function(gse_dir) {
  cat("\n[GSE161031] Processing raw gene counts...\n")
  tryCatch({
    data <- read.table(file.path(gse_dir, "GSE161031_CD.SP140.raw_gene_counts_matrix.tab.gz"),
                      header=TRUE, row.names=1, check.names=FALSE, sep="\t")
    cat(sprintf("  Counts: %d x %d\n", nrow(data), ncol(data)))
    safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("GeneID"),
                   file.path(gse_dir, "GSE161031_expression_matrix.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 13. GSE169568
process_gse169568 <- function(gse_dir) {
  cat("\n[GSE169568] Processing...\n")
  process_series_matrix(gse_dir, "GSE169568")
  tryCatch({
    data <- read.table(file.path(gse_dir, "GSE169568_non-normalized.txt.gz"),
                      header=TRUE, row.names=1, check.names=FALSE, sep="\t")
    cat(sprintf("  Non-normalized: %d x %d\n", nrow(data), ncol(data)))
    safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("ProbeID"),
                   file.path(gse_dir, "GSE169568_non_normalized_expression.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 14. GSE237994
process_gse237994 <- function(gse_dir) {
  cat("\n[GSE237994] Processing miRNA counts...\n")
  for(f in list.files(gse_dir, pattern="counts\\.csv\\.gz$", full.names=TRUE)) {
    tryCatch({
      data <- read.csv(f, row.names=1, check.names=FALSE)
      cat(sprintf("  %s: %d x %d\n", basename(f), nrow(data), ncol(data)))
      base <- gsub("\\.csv\\.gz$", "", basename(f))
      safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("miRNA"),
                     file.path(gse_dir, paste0(base, "_expression.xlsx")))
    }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
  }
}

# 15. GSE274965
process_gse274965 <- function(gse_dir) {
  cat("\n[GSE274965] Processing...\n")
  tryCatch({
    data <- read.table(file.path(gse_dir, "GSE274965_Processed_data_file.txt.gz"),
                      header=TRUE, row.names=1, check.names=FALSE, sep="\t")
    cat(sprintf("  Data: %d x %d\n", nrow(data), ncol(data)))
    safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("Feature"),
                   file.path(gse_dir, "GSE274965_expression_matrix.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 16. GSE32148
process_gse32148 <- function(gse_dir) {
  cat("\n[GSE32148] Processing peripheral blood matrices...\n")
  process_series_matrix(gse_dir, "GSE32148")
  for(f in list.files(gse_dir, pattern="matrix_.*peripheralBlood\\.txt\\.gz$", full.names=TRUE)) {
    tryCatch({
      data <- read.table(f, header=TRUE, row.names=1, check.names=FALSE, sep="\t")
      cat(sprintf("  %s: %d x %d\n", basename(f), nrow(data), ncol(data)))
      base <- gsub("\\.txt\\.gz$", "", basename(f))
      safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("ProbeID"),
                     file.path(gse_dir, paste0(base, "_expression.xlsx")))
    }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
  }
}

# 17. GSE86434
process_gse86434 <- function(gse_dir) {
  cat("\n[GSE86434] Processing...\n")
  process_series_matrix(gse_dir, "GSE86434")
  tryCatch({
    data <- read.table(file.path(gse_dir, "GSE86434_non-normalized_data.txt.gz"),
                      header=TRUE, row.names=1, check.names=FALSE, sep="\t")
    cat(sprintf("  Non-normalized: %d x %d\n", nrow(data), ncol(data)))
    safe_write_xlsx(as.data.frame(data) %>% rownames_to_column("ProbeID"),
                   file.path(gse_dir, "GSE86434_non_normalized_expression.xlsx"))
  }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
}

# 18. GSE87648 (甲基化)
process_gse87648 <- function(gse_dir) {
  cat("\n[GSE87648] Processing methylation data...\n")
  process_series_matrix(gse_dir, "GSE87648")
  for(f in list.files(gse_dir, pattern="processedMeth.*\\.txt\\.gz$", full.names=TRUE)) {
    tryCatch({
      data <- read.table(f, header=TRUE, check.names=FALSE, sep="\t")
      cat(sprintf("  %s: %d x %d\n", basename(f), nrow(data), ncol(data)))
      base <- gsub("\\.txt\\.gz$", "", basename(f))
      safe_write_xlsx(data, file.path(gse_dir, paste0(base, "_methylation.xlsx")))
    }, error=function(e) cat(sprintf("  !! Error: %s\n", e$message)))
  }
}

# ============== 差异分析函数 ==============

perform_deg_analysis <- function(gse_id, expr, si, group_col, data_type="microarray") {
  cat(sprintf("\n  >>> DEG Analysis for %s <<<\n", gse_id))

  groups <- as.character(si[[group_col]])
  all_grps <- unique(groups)
  cat(sprintf("  Groups found: %s\n", paste(all_grps, collapse=", ")))

  control_grp <- all_grps[grep("control|healthy|normal", all_grps, ignore.case=TRUE)]
  ibd_grps <- all_grps[grep("ibd|uc|cd|colitis|crohn", all_grps, ignore.case=TRUE)]

  if(length(control_grp) == 0 || length(ibd_grps) == 0) {
    cat("  !! Cannot determine control/IBD groups, skipping DEG\n")
    return(NULL)
  }

  cat(sprintf("  Control: %s, IBD: %s\n", control_grp[1], paste(ibd_grps, collapse=", ")))

  deg_dir <- file.path(BASE_DIR, gse_id, "DEG_results")
  dir.create(deg_dir, showWarnings=FALSE, recursive=TRUE)

  all_deg <- list()

  # 每个IBD组 vs Control
  for(ibd in ibd_grps) {
    comp_name <- paste0(ibd, "_vs_", control_grp[1])
    cat(sprintf("  Running: %s\n", comp_name))

    tryCatch({
      keep <- groups %in% c(control_grp[1], ibd)
      e_sub <- expr[, keep]
      g_sub <- factor(groups[keep], levels=c(control_grp[1], ibd))

      if(data_type == "microarray") {
        design <- model.matrix(~g_sub)
        fit <- lmFit(e_sub, design) %>% eBayes()
        deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$logFC
        deg$P.Value <- deg$P.Value
      } else {
        count_sub <- round(e_sub)
        count_sub <- count_sub[rowSums(count_sub) > 0, ]
        si_sub <- data.frame(Group=g_sub)
        dds <- DESeqDataSetFromMatrix(count_sub, si_sub, design=~Group)
        dds <- DESeq(dds)
        res <- results(dds, contrast=c("Group", ibd, control_grp[1]))
        deg <- as.data.frame(res) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$log2FoldChange
        deg$P.Value <- deg$pvalue
      }

      deg$change <- "NS"
      deg$change[!is.na(deg$P.Value) & deg$P.Value < 0.05 & deg$logFC > log2(1.5)] <- "Up"
      deg$change[!is.na(deg$P.Value) & deg$P.Value < 0.05 & deg$logFC < -log2(1.5)] <- "Down"

      nu <- sum(deg$change == "Up", na.rm=TRUE)
      nd <- sum(deg$change == "Down", na.rm=TRUE)
      cat(sprintf("    Up=%d Down=%d\n", nu, nd))

      safe_write_xlsx(deg, file.path(deg_dir, paste0(comp_name, "_DEG_results.xlsx")))
      all_deg[[comp_name]] <- deg

    }, error=function(e) {
      cat(sprintf("    !! DEG error: %s\n", e$message))
    })
  }

  # IBD合并 vs Control
  if(length(ibd_grps) >= 2) {
    cat(sprintf("  Running: IBD_vs_Control\n"))
    tryCatch({
      keep <- groups %in% c(control_grp[1], ibd_grps)
      e_sub <- expr[, keep]
      g_sub <- factor(ifelse(groups[keep] %in% ibd_grps, "IBD", "Control"), levels=c("Control", "IBD"))

      if(data_type == "microarray") {
        design <- model.matrix(~g_sub)
        fit <- lmFit(e_sub, design) %>% eBayes()
        deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$logFC
      } else {
        count_sub <- round(e_sub)
        count_sub <- count_sub[rowSums(count_sub) > 0, ]
        si_sub <- data.frame(Group=g_sub)
        dds <- DESeqDataSetFromMatrix(count_sub, si_sub, design=~Group)
        dds <- DESeq(dds)
        res <- results(dds, contrast=c("Group", "IBD", "Control"))
        deg <- as.data.frame(res) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$log2FoldChange
        deg$P.Value <- deg$pvalue
      }

      deg$change <- "NS"
      deg$change[!is.na(deg$P.Value) & deg$P.Value < 0.05 & deg$logFC > log2(1.5)] <- "Up"
      deg$change[!is.na(deg$P.Value) & deg$P.Value < 0.05 & deg$logFC < -log2(1.5)] <- "Down"

      nu <- sum(deg$change == "Up", na.rm=TRUE)
      nd <- sum(deg$change == "Down", na.rm=TRUE)
      cat(sprintf("    Up=%d Down=%d\n", nu, nd))

      safe_write_xlsx(deg, file.path(deg_dir, "IBD_vs_Control_DEG_results.xlsx"))
      all_deg[["IBD_vs_Control"]] <- deg

    }, error=function(e) {
      cat(sprintf("    !! DEG error: %s\n", e$message))
    })
  }

  return(all_deg)
}

# ============== 主流程 ==============

cat("================================================================\n")
cat("IBD外周血数据集全面处理脚本\n")
cat("================================================================\n\n")

all_dirs <- list.dirs(BASE_DIR, recursive=FALSE)
all_dirs <- all_dirs[!grepl("脚本", all_dirs)]
gse_ids <- basename(all_dirs)
cat(sprintf("发现 %d 个数据集\n\n", length(gse_ids)))

# 处理日志
log_file <- file.path(BASE_DIR, "processing_log.txt")
sink(log_file, split=TRUE)
cat(sprintf("Processing started: %s\n\n", Sys.time()))

for(gse_id in gse_ids) {
  gse_dir <- file.path(BASE_DIR, gse_id)
  cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
  cat(sprintf("Processing: %s\n", gse_id))
  cat(sprintf("%s\n", paste(rep("=", 60), collapse="")))

  files <- list.files(gse_dir)
  cat(sprintf("  Files: %s\n", paste(files, collapse=", ")))

  has_series_matrix <- any(grepl("series_matrix", files))
  has_counts_csv <- any(grepl("counts.*\\.csv\\.gz", files))
  has_counts_tsv <- any(grepl("counts.*\\.tsv\\.gz", files))
  has_raw_tar <- any(grepl("RAW\\.tar$", files))
  has_excel <- any(grepl("\\.xlsx$", files))
  has_processed_txt <- any(grepl("processed|normalized|non.normalized", files, ignore.case=TRUE))

  # 根据数据集名称分发
  result <- NULL

  if(gse_id == "GSE171770") {
    process_gse171770(gse_dir)
  } else if(gse_id == "GSE177044") {
    process_gse177044(gse_dir)
  } else if(gse_id == "GSE186507") {
    process_gse186507(gse_dir)
  } else if(gse_id == "GSE214600") {
    process_gse214600(gse_dir)
  } else if(gse_id == "GSE247146") {
    process_gse247146(gse_dir)
  } else if(gse_id == "GSE317366") {
    process_gse317366(gse_dir)
  } else if(gse_id == "GSE155301") {
    process_gse155301(gse_dir)
  } else if(gse_id == "GSE155302") {
    process_gse155302(gse_dir)
  } else if(gse_id == "GSE159034") {
    process_gse159034(gse_dir)
  } else if(gse_id == "GSE161031") {
    process_gse161031(gse_dir)
  } else if(gse_id == "GSE169568") {
    process_gse169568(gse_dir)
  } else if(gse_id == "GSE237994") {
    process_gse237994(gse_dir)
  } else if(gse_id == "GSE274965") {
    process_gse274965(gse_dir)
  } else if(gse_id == "GSE32148") {
    process_gse32148(gse_dir)
  } else if(gse_id == "GSE86434") {
    process_gse86434(gse_dir)
  } else if(gse_id == "GSE87648") {
    process_gse87648(gse_dir)
  } else if(gse_id == "GSE190564") {
    cat("  Empty directory, skipping\n")
  } else if(has_series_matrix) {
    result <- process_series_matrix(gse_dir, gse_id)
    if(!is.null(result)) {
      for(r in result) {
        if(!is.null(r$group) && !is.na(r$group$column)) {
          if(r$group$has_control && r$group$has_ibd) {
            perform_deg_analysis(gse_id, r$exp, r$si, r$group$column, "microarray")
          }
        }
      }
    }
  } else if(has_counts_csv) {
    process_preprocessed_file(gse_dir, gse_id, "counts.*\\.csv\\.gz", sep=",", header=TRUE, row_col=1)
  } else if(has_counts_tsv) {
    process_preprocessed_file(gse_dir, gse_id, "counts.*\\.tsv\\.gz", sep="\t", header=TRUE, row_col=1)
  } else if(has_processed_txt) {
    for(f in files[grepl("processed|normalized|non.normalized", files, ignore.case=TRUE)]) {
      if(grepl("\\.txt\\.gz$", f)) {
        process_preprocessed_file(gse_dir, gse_id, f, sep="\t", header=TRUE, row_col=1)
      }
    }
  } else if(has_raw_tar) {
    cat(sprintf("  Only RAW.tar available - need to extract and process CEL/fastq files\n"))
  } else {
    cat("  No recognizable data files found\n")
  }
}

# ============== 生成汇总报告 ==============
cat("\n\n================================================================\n")
cat("生成汇总报告\n")
cat("================================================================\n\n")

all_excel_files <- list.files(BASE_DIR, pattern="\\.xlsx$", recursive=TRUE)
cat(sprintf("共生成 %d 个Excel文件\n\n", length(all_excel_files)))

by_dataset <- split(all_excel_files, dirname(all_excel_files))
cat("各数据集文件数:\n")
for(ds in names(by_dataset)) {
  cat(sprintf("  %s: %d files\n", basename(ds), length(by_dataset[[ds]])))
}

# 汇总表
ds_names <- sapply(names(by_dataset), basename)
summary_table <- data.frame(
  Dataset = ds_names,
  Excel_Files = sapply(by_dataset, length),
  Has_Expression = sapply(names(by_dataset), function(d) any(grepl("expression", by_dataset[[d]], ignore.case=TRUE))),
  Has_SampleInfo = sapply(names(by_dataset), function(d) any(grepl("sample_info|样本", by_dataset[[d]]))),
  Has_DEG = sapply(names(by_dataset), function(d) any(grepl("DEG", by_dataset[[d]]))),
  stringsAsFactors=FALSE
)
write_xlsx(summary_table, file.path(BASE_DIR, "00_dataset_summary.xlsx"))
cat("\n汇总表已保存: 00_dataset_summary.xlsx\n")

cat(sprintf("\nProcessing completed: %s\n", Sys.time()))
sink()

cat("\n全部处理完成！\n")
cat(sprintf("处理日志: %s\n", log_file))