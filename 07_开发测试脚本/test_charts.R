library(jsonlite)
library(ggplot2)

meta_raw <- fromJSON("C:/ibd_deploy/metadata_index.json", simplifyVector = TRUE)
meta <- data.frame(
  GSE = meta_raw$gse,
  Type = meta_raw$dataset_type,
  Samples = meta_raw$sample_rows,
  Genes = meta_raw$expr_rows,
  DEGs = meta_raw$deg_count,
  stringsAsFactors = FALSE
)
meta$DEGs[is.na(meta$DEGs)] <- 0

cat("=== meta$Type values ===\n")
print(table(meta$Type))
cat("\n=== meta$Samples summary ===\n")
cat("NAs:", sum(is.na(meta$Samples)), "\n")
cat("Range:", range(meta$Samples, na.rm=TRUE), "\n")

TYPE_COLORS <- c(
  "Transcriptome" = "#3b82f6", "scRNA" = "#8b5cf6", "Methylation" = "#10b981",
  "miRNA" = "#f59e0b", "VDJ" = "#ec4899", "SNP" = "#ef4444"
)
TYPE_LABELS <- c(
  "Transcriptome" = "Transcriptome", "scRNA" = "scRNA-seq",
  "Methylation" = "Methylation", "miRNA" = "miRNA",
  "VDJ" = "VDJ (Immune Repertoire)", "SNP" = "SNP (Genomics)"
)

# Test chart_type
cat("\n=== Testing chart_type ===\n")
tryCatch({
  df <- as.data.frame(table(meta$Type))
  colnames(df) <- c("Type", "Count")
  cat("Type table:\n")
  print(df)
  p <- ggplot(df, aes(x = reorder(Type, Count), y = Count, fill = Type)) +
    geom_bar(stat = "identity", width = 0.65, show.legend = FALSE) +
    scale_fill_manual(values = TYPE_COLORS) +
    coord_flip()
  cat("chart_type: OK\n")
}, error = function(e) cat("chart_type ERROR:", conditionMessage(e), "\n"))

# Test chart_samples
cat("\n=== Testing chart_samples ===\n")
tryCatch({
  df <- meta[order(-meta$Samples), ][1:min(15, nrow(meta)), ]
  cat("Top 15:\n")
  print(df[, c("GSE","Samples")])
  p <- ggplot(df, aes(x = reorder(GSE, Samples), y = Samples, fill = Samples)) +
    geom_bar(stat = "identity", width = 0.65) +
    scale_fill_gradient(low = "#93c5fd", high = "#1e40af") +
    coord_flip()
  cat("chart_samples: OK\n")
}, error = function(e) cat("chart_samples ERROR:", conditionMessage(e), "\n"))

# Test chart_omics
cat("\n=== Testing chart_omics ===\n")
tryCatch({
  omics_counts <- as.data.frame(table(meta$Type))
  colnames(omics_counts) <- c("Type", "Count")
  omics_counts <- omics_counts[omics_counts$Count > 0, ]
  omics_counts <- omics_counts[order(-omics_counts$Count), ]
  omics_counts$Label <- TYPE_LABELS[as.character(omics_counts$Type)]
  omics_counts$Label <- factor(omics_counts$Label, levels = omics_counts$Label)
  omics_counts$Pct <- omics_counts$Count / sum(omics_counts$Count) * 100
  p <- ggplot(omics_counts, aes(x = "", y = Count, fill = Label)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 1.5) +
    coord_polar("y")
  cat("chart_omics: OK\n")
}, error = function(e) cat("chart_omics ERROR:", conditionMessage(e), "\n"))
