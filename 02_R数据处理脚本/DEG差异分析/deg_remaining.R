# DEG analysis for remaining datasets with control+IBD groups
library(GEOquery); library(limma); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

run_deg <- function(gse_id, grp_col, ctrl_vals, test_vals, ctrl_name="Control", test_name="IBD") {
  dir <- file.path(BASE, gse_id)
  sm <- list.files(dir, pattern="series_matrix.txt.gz", full.names=TRUE)[1]
  if(is.na(sm)) { cat(sprintf("%s: no series_matrix\n", gse_id)); return() }
  cat(sprintf("\n=== %s ===\n", gse_id))
  eset <- getGEO(filename=sm, getGPL=FALSE)
  exp <- exprs(eset)
  if(max(exp,na.rm=TRUE)>100) { exp <- log2(exp+1); cat("  log2 transformed\n") }
  pd <- pData(eset)

  # Find the right column
  vals <- as.character(pd[[grp_col]])
  ctrl_idx <- grepl(ctrl_vals, vals, ignore.case=TRUE)
  test_idx <- grepl(test_vals, vals, ignore.case=TRUE)
  keep <- ctrl_idx | test_idx
  cat(sprintf("  Total samples: %d, Control: %d, %s: %d\n", sum(keep), sum(ctrl_idx), test_name, sum(test_idx)))

  if(sum(ctrl_idx) < 2 || sum(test_idx) < 2) { cat("  Too few samples, skip\n"); return() }

  e_sub <- exp[, keep]
  g_sub <- factor(ifelse(grepl(test_vals, vals[keep], ignore.case=TRUE), test_name, ctrl_name), levels=c(ctrl_name, test_name))

  design <- model.matrix(~g_sub)
  fit <- lmFit(e_sub, design) %>% eBayes()
  deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
  deg$FC <- 2^deg$logFC
  deg$change <- "NS"
  deg$change[deg$P.Value < 0.05 & deg$logFC > log2(1.5)] <- "Up"
  deg$change[deg$P.Value < 0.05 & deg$logFC < -log2(1.5)] <- "Down"
  nu <- sum(deg$change=="Up"); nd <- sum(deg$change=="Down")
  cat(sprintf("  DEG: Up=%d Down=%d\n", nu, nd))

  deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
  fn <- file.path(deg_dir, paste0(gse_id, "_", test_name, "_vs_", ctrl_name, "_DEG.xlsx"))
  write_xlsx(deg, fn)
  cat(sprintf("  Saved: %s\n", fn))
}

# GSE94648 - has case_phenotype: Colitis, Control, Crohn
run_deg("GSE94648", "case_phenotype", "Control", "Colitis|Crohn", "Control", "IBD")

# GSE169568 - has groups with control + IBD
# Already processed in series_matrix, but let's check
cat("\n=== GSE169568 (checking) ===\n")
dir <- file.path(BASE, "GSE169568")
sm <- list.files(dir, pattern="series_matrix.txt.gz", full.names=TRUE)[1]
eset <- getGEO(filename=sm, getGPL=FALSE)
pd <- pData(eset)
for(col in colnames(pd)) {
  vals <- as.character(pd[[col]])
  if(length(unique(vals)) <= 10 && length(unique(vals)) >= 2) {
    cat(sprintf("  %s: %s\n", col, paste(unique(vals), collapse=", ")))
  }
}

# GSE86434 - has multiple groups
cat("\n=== GSE86434 (checking groups) ===\n")
dir <- file.path(BASE, "GSE86434")
sm <- list.files(dir, pattern="series_matrix.txt.gz", full.names=TRUE)[1]
if(!is.na(sm)) {
  eset <- getGEO(filename=sm, getGPL=FALSE)
  pd <- pData(eset)
  for(col in colnames(pd)) {
    vals <- as.character(pd[[col]])
    if(length(unique(vals)) <= 15 && length(unique(vals)) >= 2) {
      cat(sprintf("  %s: %s\n", col, paste(unique(vals), collapse=", ")))
    }
  }
}

cat("\nDEG analysis complete!\n")