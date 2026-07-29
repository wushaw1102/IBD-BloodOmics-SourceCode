# Run DEG for ALL remaining datasets with expression + control/IBD groups
library(GEOquery); library(limma); library(writexl); library(dplyr); library(tibble); library(readxl)
BASE <- "C:/7.22_GEO_IBD"

# List of datasets with expression but no DEG
datasets <- c("GSE100833","GSE100922","GSE107865","GSE11499","GSE126124","GSE138009",
              "GSE143507","GSE155301","GSE155302","GSE159034","GSE161031","GSE171770",
              "GSE177044","GSE186507","GSE186963","GSE191328","GSE191331","GSE21231",
              "GSE214600","GSE237994","GSE242140","GSE247146","GSE274965","GSE317366",
              "GSE32149","GSE33943","GSE66824","GSE87648","GSE87650")

run_deg_from_geo <- function(gse_id) {
  cat(sprintf("\n=== %s ===\n", gse_id))
  dir <- file.path(BASE, gse_id)

  # Check if series_matrix exists locally
  sm_files <- list.files(dir, pattern="series_matrix.txt.gz$", full.names=TRUE)
  if(length(sm_files) == 0) {
    cat("  No local series_matrix, trying GEO download...\n")
    tryCatch({
      g <- getGEO(gse_id, getGPL=FALSE)
      if(is.list(g)) g <- g[[1]]
      exp <- exprs(g)
      pd <- pData(g)
    }, error=function(e) { cat(sprintf("  GEO download failed: %s\n", e$message)); return(NULL) })
  } else {
    tryCatch({
      eset <- getGEO(filename=sm_files[1], getGPL=FALSE)
      exp <- exprs(eset)
      pd <- pData(eset)
    }, error=function(e) { cat(sprintf("  Local load failed: %s\n", e$message)); return(NULL) })
  }

  if(!exists("exp") || nrow(exp) == 0) {
    cat("  No expression data from GEO\n")
    # Try loading from local Excel
    local_expr <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
    if(length(local_expr) > 0) {
      cat("  Trying local expression file...\n")
      d <- read_excel(local_expr[1])
      num_cols <- sapply(d, is.numeric)
      if(sum(num_cols) >= 3) {
        exp <- as.matrix(d[, num_cols])
        rownames(exp) <- as.character(d[[1]])
        # Need pd from GEO
        g <- getGEO(gse_id, getGPL=FALSE)
        if(is.list(g)) g <- g[[1]]
        pd <- pData(g)
      } else {
        cat("  Not enough numeric columns\n")
        return()
      }
    } else {
      cat("  No expression data available\n")
      return()
    }
  }

  if(max(exp,na.rm=TRUE)>100 && max(exp,na.rm=TRUE)<1e7) {
    exp <- log2(exp+1)
    cat("  log2 transformed\n")
  }
  cat(sprintf("  Expression: %d x %d\n", nrow(exp), ncol(exp)))

  # Build sample info
  si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
  for(col in colnames(pd)) {
    vals <- as.character(pd[[col]])
    if(length(unique(vals)) <= 20 && length(unique(vals)) >= 2) {
      si[[col]] <- vals
    }
  }
  # Parse characteristics
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    }
  }

  # Print groups
  cat("  Groups found:\n")
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) <= 20 && length(uv) >= 2) {
      cat(sprintf("    %s: %s\n", col, paste(uv, collapse=", ")))
    }
  }

  # Try all possible group columns for DEG
  deg_run <- FALSE
  for(col in colnames(si)) {
    vals <- as.character(si[[col]])
    has_ctrl <- any(grepl("\\bcontrol\\b|\\bhealthy\\b|\\bnormal\\b|\\bnon.ibd\\b|\\bhealthy control\\b", vals, ignore.case=TRUE))
    has_ibd <- any(grepl("\\bcolitis\\b|\\bcrohn\\b|\\buc\\b|\\bcd\\b|\\bibd\\b|\\bulcerative\\b", vals, ignore.case=TRUE))

    if(has_ctrl && has_ibd && !deg_run) {
      cat(sprintf("  >>> DEG using: %s\n", col))

      # More precise pattern matching
      ctrl_pat <- "control|healthy|normal"
      test_pat <- "colitis|crohn|uc$|^cd$|ibd|ulcerative"

      ctrl_idx <- grepl(ctrl_pat, vals, ignore.case=TRUE) & !grepl(test_pat, vals, ignore.case=TRUE)
      test_idx <- grepl(test_pat, vals, ignore.case=TRUE)

      # Also try column-specific matching
      if(sum(ctrl_idx) < 2) {
        # Try common patterns
        for(ctrl_word in c("Control", "Healthy", "Normal", "non-IBD", "HC", "HL")) {
          ctrl_idx <- vals == ctrl_word
          if(sum(ctrl_idx) >= 2) break
        }
      }
      if(sum(test_idx) < 2) {
        for(test_word in c("UC", "CD", "Crohn", "Colitis", "IBD", "Ulcerative colitis", "Crohn's disease")) {
          test_idx <- grepl(test_word, vals, ignore.case=TRUE)
          if(sum(test_idx) >= 2) break
        }
      }

      keep <- ctrl_idx | test_idx
      cat(sprintf("  Control: %d, IBD: %d\n", sum(ctrl_idx), sum(test_idx)))

      if(sum(ctrl_idx) >= 2 && sum(test_idx) >= 2) {
        # Match samples between expression and pheno
        common <- intersect(colnames(exp), rownames(si)[keep])
        if(length(common) == 0) {
          # Try matching by position
          common <- rownames(si)[keep][1:min(sum(keep), ncol(exp))]
          if(length(common) > 0) {
            e_sub <- exp[, 1:length(common)]
            g_sub <- factor(ifelse(test_idx[keep][1:length(common)], "IBD", "Control"),
                          levels=c("Control","IBD"))
          } else {
            cat("  No matching samples\n")
            next
          }
        } else {
          e_sub <- exp[, common]
          g_sub <- factor(ifelse(test_idx[match(common, rownames(si))], "IBD", "Control"),
                         levels=c("Control","IBD"))
        }

        cat(sprintf("  Running DEG: %d samples\n", length(g_sub)))
        design <- model.matrix(~g_sub)
        fit <- lmFit(e_sub, design) %>% eBayes()
        deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$logFC
        deg$change <- "NS"
        deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
        deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
        nu <- sum(deg$change=="Up", na.rm=TRUE); nd <- sum(deg$change=="Down", na.rm=TRUE)
        cat(sprintf("  Up: %d, Down: %d\n", nu, nd))

        if(nu+nd > 0) {
          deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
          write_xlsx(deg, file.path(deg_dir, paste0(gse_id, "_IBD_vs_Control_DEG.xlsx")))
          cat("  Saved!\n")
          deg_run <- TRUE
        }
      }
    }
  }

  if(!deg_run) {
    cat("  No suitable control/IBD groups found for DEG\n")
  }
}

# Run for all datasets
for(gse in datasets) {
  tryCatch({
    run_deg_from_geo(gse)
  }, error=function(e) {
    cat(sprintf("  !! Error: %s\n", e$message))
  })
}

cat("\n=== ALL DEG ANALYSIS COMPLETE ===\n")