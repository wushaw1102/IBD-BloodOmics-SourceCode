library(jsonlite)
m <- fromJSON("C:/ibd_deploy/metadata_index.json", simplifyVector = TRUE)

cat("=== dataset_type distribution ===\n")
print(table(m$dataset_type))

cat("\n=== Boolean flag counts ===\n")
cat("is_methylation:", sum(m$is_methylation), "\n")
cat("is_scrna:", sum(m$is_scrna), "\n")
cat("is_mirna:", sum(m$is_mirna), "\n")

cat("\n=== All datasets by type ===\n")
for (tp in unique(m$dataset_type)) {
  idx <- m$dataset_type == tp
  cat("\n--- Type:", tp, "(", sum(idx), "datasets) ---\n")
  sub <- data.frame(
    GSE = m$gse[idx],
    Samples = m$sample_rows[idx],
    GeneDesc = m$gene_desc[idx],
    GeneSource = m$gene_source[idx],
    is_meth = m$is_methylation[idx],
    is_scrna = m$is_scrna[idx],
    is_mirna = m$is_mirna[idx],
    stringsAsFactors = FALSE
  )
  print(sub, row.names = FALSE)
}

cat("\n=== Cross-check: is_methylation=TRUE but type != Methylation ===\n")
mm <- m[m$is_methylation & m$dataset_type != "Methylation", ]
if (nrow(mm) > 0) print(mm[, c("gse","dataset_type")], row.names=FALSE) else cat("None\n")

cat("\n=== Cross-check: is_scrna=TRUE but type != scRNA ===\n")
ss <- m[m$is_scrna & m$dataset_type != "scRNA", ]
if (nrow(ss) > 0) print(ss[, c("gse","dataset_type")], row.names=FALSE) else cat("None\n")

cat("\n=== Cross-check: is_mirna=TRUE but type != miRNA ===\n")
nn <- m[m$is_mirna & m$dataset_type != "miRNA", ]
if (nrow(nn) > 0) print(nn[, c("gse","dataset_type")], row.names=FALSE) else cat("None\n")
