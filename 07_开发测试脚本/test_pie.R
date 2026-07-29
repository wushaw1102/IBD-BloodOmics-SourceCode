library(jsonlite)
library(ggplot2)

meta_raw <- fromJSON("C:/ibd_deploy/metadata_index.json", simplifyVector = TRUE)
meta <- data.frame(
  GSE = meta_raw$gse,
  Type = meta_raw$dataset_type,
  Samples = meta_raw$sample_rows,
  stringsAsFactors = FALSE
)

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
      plot.subtitle = element_text(color = "#64748b", size = 11),
      axis.title = element_text(color = "#475569", size = 11, face = "bold"),
      axis.text = element_text(color = "#64748b", size = 10),
      axis.line = element_line(color = "#e2e8f0", linewidth = 0.5),
      panel.grid.major = element_line(color = "#f1f5f9", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "#ffffff", color = NA),
      plot.background = element_rect(fill = "#ffffff", color = NA),
      plot.margin = margin(10, 18, 10, 10),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 11, color = "#475569"),
      legend.text = element_text(size = 10, color = "#64748b"),
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      strip.text = element_text(face = "bold", size = 11, color = "#475569"),
      strip.background = element_rect(fill = "#f8fafc", color = "#e2e8f0")
    )
}

# Test the new pie chart
omics_counts <- as.data.frame(table(meta$Type))
colnames(omics_counts) <- c("Type", "Count")
omics_counts <- omics_counts[omics_counts$Count > 0, ]
omics_counts <- omics_counts[order(-omics_counts$Count), ]
omics_counts$Label <- TYPE_LABELS[as.character(omics_counts$Type)]
omics_counts$Label <- factor(omics_counts$Label, levels = omics_counts$Label)
omics_counts$Pct <- omics_counts$Count / sum(omics_counts$Count) * 100

omics_counts$cumsum <- cumsum(omics_counts$Count)
omics_counts$mid_y <- omics_counts$cumsum - omics_counts$Count / 2
total_n <- sum(omics_counts$Count)
omics_counts$angle <- 90 - 360 * omics_counts$mid_y / total_n
omics_counts$hjust <- ifelse(abs(omics_counts$angle) > 90, 1, 0)

cat("=== Pie chart data ===\n")
print(omics_counts[, c("Type", "Count", "Pct", "mid_y", "angle", "hjust")])

p <- ggplot() +
  geom_bar(data = omics_counts, aes(x = 0.5, y = Count, fill = Label),
           stat = "identity", width = 1, color = "white", linewidth = 1.5) +
  coord_polar("y") +
  geom_text(data = omics_counts,
            aes(x = 1.15, y = mid_y,
                label = paste0(Count, " (", round(Pct, 0), "%)"),
                hjust = hjust),
            size = 3, fontface = "bold", color = "#1e293b") +
  scale_fill_manual(values = setNames(TYPE_COLORS[as.character(omics_counts$Type)], omics_counts$Label)) +
  xlim(0, 1.5) +
  labs(title = NULL) +
  theme_void(base_size = 11) +
  theme(legend.position = "right",
        legend.text = element_text(size = 9, color = "#475569"),
        legend.title = element_blank(),
        legend.key.size = unit(0.7, "cm"))

ggsave("C:/ibd_deploy/test_pie.png", p, width = 6, height = 5, dpi = 150)
cat("\nPie chart saved to test_pie.png\n")
cat("chart_omics: OK\n")
