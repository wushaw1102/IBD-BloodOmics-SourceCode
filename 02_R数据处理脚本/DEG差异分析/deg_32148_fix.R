library(GEOquery);library(limma);library(writexl);library(dplyr);library(tibble)
BASE <- "C:/7.22_GEO_IBD"
cat("=== GSE32148 DEG (fixed) ===\n")
dir <- file.path(BASE, "GSE32148")
sm <- list.files(dir, pattern="series_matrix.txt.gz", full.names=TRUE)[1]
eset <- getGEO(filename=sm, getGPL=FALSE)
exp <- exprs(eset)
if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
pd <- pData(eset)
# Use disease state:ch1
vals <- as.character(pd[["disease state:ch1"]])
cat("Groups:", table(vals), "\n")
ctrl_idx <- grepl("normal", vals, ignore.case=TRUE)
test_idx <- grepl("colitis|crohn", vals, ignore.case=TRUE)
keep <- ctrl_idx | test_idx
cat("Control:", sum(ctrl_idx), "IBD:", sum(test_idx), "\n")
if(sum(ctrl_idx)>=2 && sum(test_idx)>=2) {
  e_sub <- exp[, keep]
  g_sub <- factor(ifelse(grepl("colitis|crohn", vals[keep], ignore.case=TRUE), "IBD", "Control"), levels=c("Control","IBD"))
  design <- model.matrix(~g_sub)
  fit <- lmFit(e_sub, design) %>% eBayes()
  deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
  deg$FC <- 2^deg$logFC
  deg$change <- "NS"
  deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
  deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
  cat("Up:", sum(deg$change=="Up"), "Down:", sum(deg$change=="Down"), "\n")
  deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
  write_xlsx(deg, file.path(deg_dir, "GSE32148_IBD_vs_Control_DEG.xlsx"))
  cat("Saved!\n")
}
cat("Done\n")