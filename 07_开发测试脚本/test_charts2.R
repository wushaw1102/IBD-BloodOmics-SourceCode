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

TYPE_COLORS <- c(
  "Transcriptome" = "#3b82f6", "scRNA" = "#8b5cf6", "Methylation" = "#10b981",
  "miRNA" = "#f59e0b", "VDJ" = "#ec4899", "SNP" = "#ef4444"
)
TYPE_LABELS <- c(
  "Transcriptome" = "Transcriptome", "scRNA" = "scRNA-seq",
  "Methylation" = "Methylation", "miRNA" = "miRNA",
  "VDJ" = "VDJ (Immune Repertoire)", "SNP" = "SNP (Genomics)"
)

theme_ibd <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = 14, color = "#1e293b", hjust = 0),
      axis.title = element_text(color = "#475569", size = 11, face = "bold"),
      axis.text = element_text(color = "#64748b", size = 10),
      axis.line = element_line(color = "#e2e8f0", linewidth = 0.5),
      panel.grid.major = element_line(color = "#f1f5f9", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "#ffffff", color = NA),
      plot.background = element_rect(fill = "#ffffff", color = NA),
      plot.margin = margin(10, 18, 10, 10),
      legend.position = "right"
    )
}

# Test chart_type (updated)
cat("=== Testing chart_type (updated) ===\n")
tryCatch({
  df <- as.data.frame(table(meta$Type))
  colnames(df) <- c("Type", "Count")
  p <- ggplot(df, aes(x = reorder(Type, Count), y = Count, fill = Type)) +
    geom_bar(stat = "identity", width = 0.65, show.legend = FALSE) +
    geom_text(aes(label = Count), hjust = -0.3, size = 4, fontface = "bold", color = "#1e293b") +
    coord_flip() +
    scale_fill_manual(values = TYPE_COLORS) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = NULL, x = NULL, y = NULL) +
    theme_ibd(13) +
    theme(legend.position = "none")
  ggsave("C:/ibd_deploy/test_chart_type.png", p, width = 4, height = 4, dpi = 100)
  cat("chart_type: OK - saved test_chart_type.png\n")
}, error = function(e) cat("chart_type ERROR:", conditionMessage(e), "\n"))

# Test chart_omics (updated)
cat("\n=== Testing chart_omics (updated) ===\n")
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
    coord_polar("y") +
    geom_text(aes(label = paste0(Count, " (", round(Pct, 0), "%)")),
              position = position_stack(vjust = 0.5),
              fontface = "bold", size = 3, color = "#fff") +
    scale_fill_manual(values = setNames(TYPE_COLORS[as.character(omics_counts$Type)], omics_counts$Label)) +
    labs(title = NULL) +
    theme_void(base_size = 11) +
    theme(legend.position = "right",
          legend.text = element_text(size = 9, color = "#475569"),
          legend.title = element_blank(),
          legend.key.size = unit(0.7, "cm"))
  ggsave("C:/ibd_deploy/test_chart_omics.png", p, width = 4, height = 4, dpi = 100)
  cat("chart_omics: OK - saved test_chart_omics.png\n")
}, error = function(e) cat("chart_omics ERROR:", conditionMessage(e), "\n"))

# Test chart_samples (updated)
cat("\n=== Testing chart_samples (updated) ===\n")
tryCatch({
  df <- meta[order(-meta$Samples), ][1:min(15, nrow(meta)), ]
  p <- ggplot(df, aes(x = reorder(GSE, Samples), y = Samples, fill = Samples)) +
    geom_bar(stat = "identity", width = 0.65) +
    geom_text(aes(label = format(Samples, big.mark=",")), hjust = -0.15, size = 3, color = "#475569") +
    coord_flip() +
    scale_fill_gradient(low = "#93c5fd", high = "#1e40af") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(title = NULL, x = NULL, y = NULL) +
    theme_ibd(11) +
    theme(legend.position = "none",
          axis.text.y = element_text(size = 9, color = "#475569", family = "mono"))
  ggsave("C:/ibd_deploy/test_chart_samples.png", p, width = 4, height = 5, dpi = 100)
  cat("chart_samples: OK - saved test_chart_samples.png\n")
}, error = function(e) cat("chart_samples ERROR:", conditionMessage(e), "\n"))

cat("\nAll tests done.\n")
