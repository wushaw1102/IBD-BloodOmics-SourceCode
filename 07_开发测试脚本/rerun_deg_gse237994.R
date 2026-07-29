# GSE237994: Re-run DEG analysis with correctly transposed matrix
# Problem: Original DEG treated samples (52) as "genes" and miRNAs (1671) as "samples"
# Fix: Transpose matrix, assign correct groups, re-run limma

library(limma)
library(jsonlite)

# ---- 1. Read raw mature counts CSV ----
cat("=== Reading mature counts CSV ===\n")
counts_file <- "C:/7.22_GEO_IBD/GSE237994/GSE237994_mature_counts.csv.gz"
counts <- read.csv(gzfile(counts_file), check.names = FALSE, row.names = 1)
cat("Raw data dimensions (samples x miRNAs):", dim(counts), "\n")
cat("First 5 row names:", head(rownames(counts), 5), "\n")
cat("First 5 col names:", head(colnames(counts), 5), "\n")

# ---- 2. Transpose: miRNAs as rows, samples as columns ----
expr <- t(as.matrix(counts))
cat("\nTransposed dimensions (miRNAs x samples):", dim(expr), "\n")

# ---- 3. Clean miRNA names ----
# Original format: "hsa-let-7a-5p_MIMAT0000062_Homo_sapiens_let-7a-5p"
# Extract just: "hsa-let-7a-5p"
raw_names <- rownames(expr)
clean_names <- sub("_MIMAT.*$", "", raw_names)
clean_names <- sub("_MI[0-9].*$", "", clean_names)  # for hairpin-style names
cat("\nmiRNA name cleaning examples:\n")
for (i in head(seq_along(raw_names), 10)) {
  cat("  ", raw_names[i], " -> ", clean_names[i], "\n")
}
rownames(expr) <- clean_names

# ---- 4. Map samples to groups ----
sample_groups <- fromJSON("C:/Users/admin/WorkBuddy/2026-07-28-03-01-45/GSE237994_sample_groups.json")
cat("\n=== Sample group mapping ===\n")
cat("Total samples in metadata:", nrow(sample_groups), "\n")

# Build mapping: seq_id (e.g. "21Feb18_A01") -> diagnosis, time_point
seq_to_diag <- setNames(sample_groups$diagnosis, sample_groups$seq_id)
seq_to_tp <- setNames(sample_groups$time_point, sample_groups$seq_id)

# Match expression column names to seq_ids
# Column names like "21Feb18_A01-L2_S13_L002_R1_001.mature"
# seq_id is the "21Feb18_A01" part
col_seq_ids <- sub("^((21Feb18_[A-H][0-9]+)).*$", "\\1", colnames(expr))
diag_groups <- seq_to_diag[col_seq_ids]
tp_groups <- seq_to_tp[col_seq_ids]

cat("Matched samples:", sum(!is.na(diag_groups)), "/", ncol(expr), "\n")
cat("UC samples:", sum(diag_groups == "UC", na.rm = TRUE), "\n")
cat("CD samples:", sum(diag_groups == "CD", na.rm = TRUE), "\n")
cat("T1 samples:", sum(tp_groups == "T1", na.rm = TRUE), "\n")
cat("T2 samples:", sum(tp_groups == "T2", na.rm = TRUE), "\n")

# ---- 5. Run DEG: UC vs CD ----
cat("\n=== Running DEG: UC vs CD ===\n")
design_uc_cd <- model.matrix(~ 0 + factor(diag_groups))
colnames(design_uc_cd) <- c("CD", "UC")
fit_uc_cd <- lmFit(expr, design_uc_cd)
contrast_uc_cd <- makeContrasts(UC - CD, levels = design_uc_cd)
fit2_uc_cd <- contrasts.fit(fit_uc_cd, contrast_uc_cd)
fit2_uc_cd <- eBayes(fit2_uc_cd)

result_uc_cd <- topTable(fit2_uc_cd, number = Inf, sort.by = "P")
cat("DEG results (UC vs CD):", nrow(result_uc_cd), "miRNAs\n")
cat("Significant (P < 0.05):", sum(result_uc_cd$P.Value < 0.05), "\n")
cat("Top 10:\n")
print(head(result_uc_cd, 10))

# ---- 6. Run DEG: T1 vs T2 ----
cat("\n=== Running DEG: T1 vs T2 ===\n")
design_t1_t2 <- model.matrix(~ 0 + factor(tp_groups))
colnames(design_t1_t2) <- c("T1", "T2")
fit_t1_t2 <- lmFit(expr, design_t1_t2)
contrast_t1_t2 <- makeContrasts(T2 - T1, levels = design_t1_t2)
fit2_t1_t2 <- contrasts.fit(fit_t1_t2, contrast_t1_t2)
fit2_t1_t2 <- eBayes(fit2_t1_t2)

result_t1_t2 <- topTable(fit2_t1_t2, number = Inf, sort.by = "P")
cat("DEG results (T1 vs T2):", nrow(result_t1_t2), "miRNAs\n")
cat("Significant (P < 0.05):", sum(result_t1_t2$P.Value < 0.05), "\n")
cat("Top 10:\n")
print(head(result_t1_t2, 10))

# ---- 7. Save results for deg_data.json update ----
# Format to match existing deg_data.json structure
format_deg <- function(result, comparison) {
  genes <- data.frame(
    gene = rownames(result),
    logFC = round(result$logFC, 4),
    AveExpr = round(result$AveExpr, 4),
    t = round(result$t, 4),
    P.Value = round(result$P.Value, 4),
    adj.P.Val = round(result$adj.P.Val, 4),
    stringsAsFactors = FALSE
  )
  # Add Change column
  genes$Change <- ifelse(genes$adj.P.Val < 0.05 & genes$logFC > 0, "Up",
                         ifelse(genes$adj.P.Val < 0.05 & genes$logFC < 0, "Down", "NS"))
  # Add negLogP for volcano plot
  genes$negLogP <- round(-log10(genes$P.Value), 4)

  list(
    comparison = comparison,
    total_genes = nrow(genes),
    is_real_data = TRUE,
    id_type = "miRNA",
    genes = genes,
    mapping_method = "transposed_and_reanalyzed",
    mapping_stats = paste0("Original matrix was transposed (samples->miRNAs), DEG re-run with limma. ",
                           "UC=", sum(diag_groups == "UC", na.rm = TRUE),
                           ", CD=", sum(diag_groups == "CD", na.rm = TRUE))
  )
}

deg_uc_cd <- format_deg(result_uc_cd, "diagnosis__UC_vs_diagnosis__CD")
deg_t1_t2 <- format_deg(result_t1_t2, "T1_vs_T2")

# Save as RDS for later use
saveRDS(list(uc_vs_cd = deg_uc_cd, t1_vs_t2 = deg_t1_t2),
        "C:/Users/admin/WorkBuddy/2026-07-28-03-01-45/GSE237994_corrected_deg.rds")

# Also save as JSON for inspection
cat("\n=== Saving results ===\n")
write(toJSON(deg_uc_cd, auto_unbox = TRUE, pretty = TRUE),
      "C:/Users/admin/WorkBuddy/2026-07-28-03-01-45/GSE237994_deg_uc_vs_cd.json")
write(toJSON(deg_t1_t2, auto_unbox = TRUE, pretty = TRUE),
      "C:/Users/admin/WorkBuddy/2026-07-28-03-01-45/GSE237994_deg_t1_vs_t2.json")

cat("Done! Results saved.\n")
cat("UC vs CD: ", deg_uc_cd$total_genes, "miRNAs,",
    sum(deg_uc_cd$genes$Change == "Up"), "up,",
    sum(deg_uc_cd$genes$Change == "Down"), "down\n")
cat("T1 vs T2: ", deg_t1_t2$total_genes, "miRNAs,",
    sum(deg_t1_t2$genes$Change == "Up"), "up,",
    sum(deg_t1_t2$genes$Change == "Down"), "down\n")
