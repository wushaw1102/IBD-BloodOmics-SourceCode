# DEG for ALL datasets with ANY group comparisons (not just control vs IBD)
library(GEOquery); library(limma); library(writexl); library(dplyr); library(tibble); library(readxl)
BASE <- "C:/7.22_GEO_IBD"

# Datasets that need DEG (all remaining without DEG)
datasets <- c("GSE100922","GSE107865","GSE11499","GSE138009","GSE143507","GSE159034",
              "GSE161031","GSE171770","GSE186963","GSE191328","GSE191331","GSE21231",
              "GSE214600","GSE237994","GSE242140","GSE247146","GSE274965","GSE317366",
              "GSE32149","GSE66824","GSE87648","GSE87650")

run_all_deg <- function(gse_id) {
  cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
  cat(sprintf("=== %s ===\n", gse_id))
  dir <- file.path(BASE, gse_id)

  # Load data
  sm_files <- list.files(dir, pattern="series_matrix.txt.gz$", full.names=TRUE)
  if(length(sm_files) > 0) {
    eset <- getGEO(filename=sm_files[1], getGPL=FALSE)
    exp <- exprs(eset)
    pd <- pData(eset)
  } else {
    tryCatch({
      g <- getGEO(gse_id, getGPL=FALSE)
      if(is.list(g)) g <- g[[1]]
      exp <- exprs(g)
      pd <- pData(g)
    }, error=function(e) {
      cat(sprintf("  GEO download failed: %s\n", e$message))
      # Try local file
      expr_files <- list.files(dir, pattern="expression.*\\.xlsx$", full.names=TRUE)
      if(length(expr_files) > 0) {
        d <- read_excel(expr_files[1])
        num_cols <- sapply(d, is.numeric)
        if(sum(num_cols) >= 3) {
          exp <<- as.matrix(d[, num_cols])
          rownames(exp) <<- as.character(d[[1]])
          g <- getGEO(gse_id, getGPL=FALSE)
          if(is.list(g)) g <- g[[1]]
          pd <<- pData(g)
        }
      }
      return(NULL)
    })
  }

  if(!exists("exp") || nrow(exp) == 0) {
    cat("  No expression data available\n")
    return()
  }

  if(max(exp,na.rm=TRUE)>100 && max(exp,na.rm=TRUE)<1e7) exp <- log2(exp+1)
  cat(sprintf("  Expression: %d x %d\n", nrow(exp), ncol(exp)))

  # Build comprehensive sample info
  si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
  for(col in colnames(pd)) {
    vals <- as.character(pd[[col]])
    if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) {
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
  # Also check description and source
  for(col in c("description", "source_name_ch1", "title")) {
    if(col %in% colnames(pd)) {
      vals <- as.character(pd[[col]])
      uv <- unique(vals)
      if(length(uv) <= 30 && length(uv) >= 2) {
        si[[col]] <- vals
      }
    }
  }

  # Print all groups found
  cat("  Available group columns:\n")
  group_cols <- c()
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    n_unique <- length(uv)
    if(n_unique >= 2 && n_unique <= 20) {
      cat(sprintf("    [%s] %s\n", n_unique, col))
      cat(sprintf("      %s\n", paste(head(uv, 8), collapse=", ")))
      group_cols <- c(group_cols, col)
    }
  }

  if(length(group_cols) == 0) {
    cat("  No suitable group columns found\n")
    return()
  }

  # Run DEG for every group column with 2+ groups
  deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
  deg_count <- 0

  for(col in group_cols) {
    vals <- as.character(si[[col]])
    uv <- unique(vals)
    uv <- uv[!is.na(uv) & uv != "" & uv != "NA"]

    if(length(uv) < 2) next

    cat(sprintf("\n  >>> DEG: %s (%d groups)\n", col, length(uv)))

    # For each pair of groups (or all groups if 2)
    if(length(uv) == 2) {
      comparisons <- list(c(uv[1], uv[2]))
    } else {
      # Generate all pairwise comparisons
      comparisons <- list()
      for(i in 1:(length(uv)-1)) {
        for(j in (i+1):length(uv)) {
          comparisons[[length(comparisons)+1]] <- c(uv[i], uv[j])
        }
      }
      # Limit to max 10 comparisons to avoid explosion
      if(length(comparisons) > 10) {
        comparisons <- comparisons[1:10]
      }
    }

    for(comp in comparisons) {
      grp1 <- comp[1]; grp2 <- comp[2]
      comp_name <- paste0(gsub("[^a-zA-Z0-9]", "_", grp1), "_vs_", gsub("[^a-zA-Z0-9]", "_", grp2))

      # Skip if file already exists
      out_file <- file.path(deg_dir, paste0(gse_id, "_", comp_name, "_DEG.xlsx"))
      if(file.exists(out_file)) {
        cat(sprintf("    [SKIP] %s already exists\n", comp_name))
        next
      }

      # Find samples
      idx1 <- which(vals == grp1)
      idx2 <- which(vals == grp2)
      n1 <- length(idx1); n2 <- length(idx2)

      if(n1 < 2 || n2 < 2) {
        cat(sprintf("    [SKIP] %s: too few samples (%d vs %d)\n", comp_name, n1, n2))
        next
      }

      # Match samples to expression data
      all_idx <- c(idx1, idx2)
      sample_names <- rownames(si)[all_idx]
      common <- intersect(sample_names, colnames(exp))

      if(length(common) < 4) {
        cat(sprintf("    [SKIP] %s: only %d matched samples\n", comp_name, length(common)))
        next
      }

      # Create groups
      sample_groups <- ifelse(sample_names %in% rownames(si)[idx1], grp1, grp2)
      names(sample_groups) <- sample_names

      # Subset
      e_sub <- exp[, common, drop=FALSE]
      g_sub <- factor(sample_groups[common], levels=c(grp1, grp2))

      cat(sprintf("    %s: %s=%d, %s=%d\n", comp_name, grp1, sum(g_sub==grp1), grp2, sum(g_sub==grp2)))

      # Run limma
      tryCatch({
        design <- model.matrix(~g_sub)
        fit <- lmFit(e_sub, design) %>% eBayes()
        deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
        deg$FC <- 2^deg$logFC
        deg$change <- "NS"
        deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
        deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
        nu <- sum(deg$change=="Up", na.rm=TRUE)
        nd <- sum(deg$change=="Down", na.rm=TRUE)
        cat(sprintf("      Up=%d Down=%d\n", nu, nd))

        if(nu+nd > 0 || TRUE) {  # Save even if 0
          write_xlsx(deg, out_file)
          deg_count <- deg_count + 1
          cat(sprintf("      Saved!\n"))
        }
      }, error=function(e) {
        cat(sprintf("      Error: %s\n", e$message))
      })
    }
  }

  cat(sprintf("\n  Total DEG files created: %d\n", deg_count))
}

# Run for all datasets
for(gse in datasets) {
  tryCatch({
    run_all_deg(gse)
  }, error=function(e) {
    cat(sprintf("  !! Error in %s: %s\n", gse, e$message))
  })
}

cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
cat("ALL DONE!\n")