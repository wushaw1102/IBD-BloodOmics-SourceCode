# Process GSE87650 methylation data (485K x 624, save as CSV)
library(GEOquery); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

cat("=== GSE87650 methylation ===\n")
sm <- "C:/7.22_GEO_IBD/new/GSE87650/GSE87650-GPL13534_series_matrix.txt.gz"
eset <- getGEO(filename=sm, getGPL=FALSE)
exp <- exprs(eset)
cat(sprintf("Methylation: %d x %d\n", nrow(exp), ncol(exp)))

# Save as CSV
write.csv(exp, file.path(BASE, "GSE87650/GSE87650_methylation_beta.csv"), row.names=TRUE)
cat("Saved CSV!\n")

# Sample info
pd <- pData(eset)
si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
write.csv(si, file.path(BASE, "GSE87650/GSE87650_methylation_sample_info.csv"), row.names=FALSE)
cat("Saved sample info!\n")
cat("Done!\n")