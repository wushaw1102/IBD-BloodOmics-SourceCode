# Process new datasets (GSE110186, GSE119600, GSE155303, GSE184877)
library(GEOquery); library(writexl); library(readxl); library(dplyr); library(tibble); library(limma)
library(ggplot2); library(ggrepel); library(pheatmap)
BASE <- "C:/7.22_GEO_IBD"
NEW <- file.path(BASE, "new")

process_deg <- function(gse_id, exp_mat, si, group_cols) {
  deg_dir <- file.path(BASE, gse_id, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
  plot_dir <- file.path(BASE, gse_id, "DEG_plots"); dir.create(plot_dir, showWarnings=FALSE)
  n <- min(ncol(exp_mat), nrow(si))
  for(col in group_cols) {
    vals <- as.character(si[[col]]); uv <- unique(vals); uv <- uv[!is.na(uv) & uv!="" & uv!="NA"]
    if(length(uv) < 2) next
    cat(sprintf("  %s (%d)\n", col, length(uv)))
    for(i in 1:min(length(uv)-1, 5)) {
      for(j in (i+1):min(length(uv), i+5)) {
        grp1 <- uv[i]; grp2 <- uv[j]
        idx1 <- which(vals == grp1); idx2 <- which(vals == grp2)
        if(length(idx1)<2 || length(idx2)<2) next
        common <- colnames(exp_mat)[1:min(n, length(idx1)+length(idx2))]
        if(length(common) < 4) next
        g_sub <- factor(c(rep(grp1, length(idx1)), rep(grp2, length(idx2)))[1:length(common)], levels=c(grp1, grp2))
        e_sub <- exp_mat[, common, drop=FALSE]
        comp_name <- paste0(gsub("[^a-zA-Z0-9]", "_", substr(grp1,1,20)), "_vs_", gsub("[^a-zA-Z0-9]", "_", substr(grp2,1,20)))
        tryCatch({
          design <- model.matrix(~g_sub); fit <- lmFit(e_sub, design) %>% eBayes()
          deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
          deg$FC <- 2^deg$logFC; deg$change <- "NS"
          deg$change[deg$P.Value<0.05 & deg$logFC>log2(1.5)] <- "Up"
          deg$change[deg$P.Value<0.05 & deg$logFC< -log2(1.5)] <- "Down"
          nu <- sum(deg$change=="Up",na.rm=TRUE); nd <- sum(deg$change=="Down",na.rm=TRUE)
          cat(sprintf("    %s: Up=%d Down=%d\n", comp_name, nu, nd))
          write_xlsx(deg, file.path(deg_dir, paste0(gse_id, "_", comp_name, "_DEG.xlsx")))
          if(nu+nd > 0) {
            top_up <- deg %>% filter(change=="Up") %>% arrange(P.Value) %>% slice_head(n=10)
            top_down <- deg %>% filter(change=="Down") %>% arrange(P.Value) %>% slice_head(n=10)
            label_genes <- bind_rows(top_up, top_down)
            xmax <- max(abs(deg$logFC),na.rm=TRUE)*1.1
            p <- ggplot(deg, aes(x=logFC, y=-log10(P.Value), color=change)) +
              geom_point(alpha=0.4, size=1.5) +
              scale_color_manual(values=c("Down"="#42B1DA","NS"="grey75","Up"="#DD7077")) +
              geom_vline(xintercept=c(-log2(1.5),log2(1.5)), linetype="dashed", alpha=0.5) +
              geom_hline(yintercept=-log10(0.05), linetype="dashed", alpha=0.5) +
              geom_text_repel(data=label_genes, aes(label=gene), size=2.5, max.overlaps=15) +
              xlim(-xmax, xmax) + labs(x="log2(FC)", y="-log10(P)", title=paste0(gse_id,": ",comp_name), subtitle=paste0("Up:",nu," Down:",nd)) +
              theme_bw() + theme(plot.title=element_text(face="bold",size=10), legend.position="none")
            ggsave(file.path(plot_dir, paste0(comp_name, "_volcano.png")), p, width=8, height=6, dpi=150)
            if(nu+nd > 10) {
              sig_genes <- intersect(deg$gene[deg$change!="NS"][1:min(100,nu+nd)], rownames(e_sub))
              if(length(sig_genes) >= 5) {
                mat <- e_sub[sig_genes, , drop=FALSE] - rowMeans(e_sub[sig_genes, , drop=FALSE])
                ac <- data.frame(Group=g_sub, row.names=colnames(mat))
                pheatmap(mat, scale="none", cluster_cols=TRUE, show_rownames=FALSE, annotation_col=ac,
                        main=paste0(gse_id,": ",comp_name," (",nrow(mat)," genes)"),
                        filename=file.path(plot_dir, paste0(comp_name, "_heatmap.png")), width=8, height=6, dpi=150)
              }
            }
          }
        }, error=function(e) cat(sprintf("    Error: %s\n", e$message)))
      }
    }
  }
  # PCA
  if(ncol(exp_mat) >= 5 && nrow(exp_mat) >= 100) {
    gene_vars <- apply(exp_mat, 1, var, na.rm=TRUE)
    top_genes <- head(order(gene_vars, decreasing=TRUE), 2000)
    pca <- prcomp(t(exp_mat[top_genes, 1:n]), scale.=TRUE, center=TRUE)
    pca_df <- as.data.frame(pca$x)
    best_group <- NULL; best_n <- 0; best_name <- "Group"
    for(gc in group_cols) {
      grp <- as.character(si[[gc]][1:n]); nu <- length(unique(grp[!is.na(grp) & grp!="" & grp!="NA"]))
      if(nu >= 2 && nu <= 10 && nu > best_n) { best_group <- grp; best_n <- nu; best_name <- gc }
    }
    pca_df$Group <- if(!is.null(best_group)) best_group else "All"
    pve1 <- round(100*summary(pca)$importance[2,1],1); pve2 <- round(100*summary(pca)$importance[2,2],1)
    p <- ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) + geom_point(alpha=0.7, size=2.5) +
      labs(x=paste0("PC1 (",pve1,"%)"), y=paste0("PC2 (",pve2,"%)"), title=paste0(gse_id," PCA (",best_name,")")) +
      theme_bw() + theme(plot.title=element_text(face="bold",size=10))
    if(!is.null(best_group) && best_n >= 2) p <- p + stat_ellipse(level=0.95, linewidth=0.5)
    ggsave(file.path(plot_dir, "PCA.png"), p, width=8, height=6, dpi=150)
    cat(sprintf("  PCA: %s (%d groups)\n", best_name, best_n))
  }
}

# ============ GSE110186: NOD2 PBMC CD (GPL23159) ============
cat("=== GSE110186: NOD2 PBMC CD ===\n")
dir <- file.path(NEW, "GSE110186"); out_dir <- file.path(BASE, "GSE110186"); dir.create(out_dir, showWarnings=FALSE)
tryCatch({
  eset <- getGEO(filename=file.path(dir, "GSE110186_series_matrix.txt.gz"), getGPL=FALSE)
  exp <- exprs(eset); cat(sprintf("Expression: %d x %d\n", nrow(exp), ncol(exp)))
  if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
  # Use same GPL23159 mapping
  map <- read.table("C:/7.22_GEO_IBD/GPL/gpl23159_map.txt", header=FALSE, sep="\t", stringsAsFactors=FALSE)
  colnames(map) <- c("probe","symbol")
  symbols <- map$symbol[match(rownames(exp), map$probe)]
  mapped <- sum(!is.na(symbols)); cat(sprintf("Mapped: %d/%d\n", mapped, nrow(exp)))
  if(mapped > 100) {
    exp_df <- as.data.frame(exp) %>% rownames_to_column("Gene")
    exp_df[[1]] <- symbols; exp_df <- exp_df[!is.na(exp_df[[1]]) & exp_df[[1]]!="" & exp_df[[1]]!="NA", ]
    if(any(duplicated(exp_df[[1]]))) {
      exp_df <- exp_df %>% group_by(Gene) %>% summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>% as.data.frame()
    }
    write_xlsx(exp_df, file.path(out_dir, "GSE110186_expression_genesymbol.xlsx"))
    cat(sprintf("Saved: %d genes\n", nrow(exp_df)))
  }
  pd <- pData(eset); si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
  for(col in colnames(pd)) { vals <- as.character(pd[[col]]); if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) si[[col]] <- vals }
  for(col in grep("characteristics", colnames(pd), value=TRUE)) { vals <- as.character(pd[[col]]); parts <- strsplit(vals[1], ": ")[[1]]; if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) } }
  for(col in c("description", "source_name_ch1", "title")) { if(col %in% colnames(pd)) { uv <- unique(as.character(pd[[col]])); if(length(uv) <= 30 && length(uv) >= 2) si[[col]] <- as.character(pd[[col]]) } }
  write_xlsx(si, file.path(out_dir, "GSE110186_sample_info.xlsx")); cat("Sample info saved\n")
  exp_mat <- as.matrix(exp_df[, -1]); rownames(exp_mat) <- as.character(exp_df[[1]])
  group_cols <- c(); for(col in colnames(si)) { uv <- unique(si[[col]]); if(length(uv) >= 2 && length(uv) <= 20) group_cols <- c(group_cols, col) }
  if(length(group_cols) > 0) process_deg("GSE110186", exp_mat, si, group_cols)
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# ============ GSE119600: Blood transcriptome (GPL10558) ============
cat("\n=== GSE119600: Blood transcriptome ===\n")
dir <- file.path(NEW, "GSE119600"); out_dir <- file.path(BASE, "GSE119600"); dir.create(out_dir, showWarnings=FALSE)
tryCatch({
  eset <- getGEO(filename=file.path(dir, "GSE119600_series_matrix.txt.gz"), getGPL=FALSE)
  exp <- exprs(eset); cat(sprintf("Expression: %d x %d\n", nrow(exp), ncol(exp)))
  if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
  # Map using GPL10558 (Illumina HT-12) - use the built annotation
  annot <- read.table("C:/7.22_GEO_IBD/GPL/GPL10558.txt", header=TRUE, sep="\t", quote="", comment.char="#", stringsAsFactors=FALSE, fill=TRUE)
  symbols <- annot$Symbol[match(rownames(exp), annot$ID)]
  mapped <- sum(!is.na(symbols) & symbols!=""); cat(sprintf("Mapped: %d/%d\n", mapped, nrow(exp)))
  if(mapped > 100) {
    exp_df <- as.data.frame(exp) %>% rownames_to_column("Gene")
    exp_df[[1]] <- symbols; exp_df <- exp_df[!is.na(exp_df[[1]]) & exp_df[[1]]!="" & exp_df[[1]]!="NA", ]
    if(any(duplicated(exp_df[[1]]))) {
      exp_df <- exp_df %>% group_by(Gene) %>% summarise(across(where(is.numeric), sum, na.rm=TRUE), .groups="drop") %>% as.data.frame()
    }
    write_xlsx(exp_df, file.path(out_dir, "GSE119600_expression_genesymbol.xlsx"))
    cat(sprintf("Saved: %d genes\n", nrow(exp_df)))
  }
  pd <- pData(eset); si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
  for(col in colnames(pd)) { vals <- as.character(pd[[col]]); if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) si[[col]] <- vals }
  for(col in grep("characteristics", colnames(pd), value=TRUE)) { vals <- as.character(pd[[col]]); parts <- strsplit(vals[1], ": ")[[1]]; if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) } }
  for(col in c("description", "source_name_ch1", "title")) { if(col %in% colnames(pd)) { uv <- unique(as.character(pd[[col]])); if(length(uv) <= 30 && length(uv) >= 2) si[[col]] <- as.character(pd[[col]]) } }
  write_xlsx(si, file.path(out_dir, "GSE119600_sample_info.xlsx")); cat("Sample info saved\n")
  exp_mat <- as.matrix(exp_df[, -1]); rownames(exp_mat) <- as.character(exp_df[[1]])
  group_cols <- c(); for(col in colnames(si)) { uv <- unique(si[[col]]); if(length(uv) >= 2 && length(uv) <= 20) group_cols <- c(group_cols, col) }
  if(length(group_cols) > 0) process_deg("GSE119600", exp_mat, si, group_cols)
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# ============ GSE155303: Mouse UC model ============
cat("\n=== GSE155303: Mouse UC model ===\n")
dir <- file.path(NEW, "GSE155303"); out_dir <- file.path(BASE, "GSE155303"); dir.create(out_dir, showWarnings=FALSE)
tryCatch({
  eset <- getGEO(filename=file.path(dir, "GSE155303_series_matrix.txt.gz"), getGPL=FALSE)
  exp <- exprs(eset); cat(sprintf("Expression: %d x %d\n", nrow(exp), ncol(exp)))
  if(nrow(exp) > 0) {
    if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
    write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(out_dir, "GSE155303_expression_matrix.xlsx"))
    pd <- pData(eset); si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
    for(col in colnames(pd)) { vals <- as.character(pd[[col]]); if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) si[[col]] <- vals }
    for(col in grep("characteristics", colnames(pd), value=TRUE)) { vals <- as.character(pd[[col]]); parts <- strsplit(vals[1], ": ")[[1]]; if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) } }
    write_xlsx(si, file.path(out_dir, "GSE155303_sample_info.xlsx")); cat("Saved\n")
  }
}, error=function(e) cat(sprintf("Error: %s\n", e$message)))

# ============ GSE184877: iRHOM2 deficiency ============
cat("\n=== GSE184877: iRHOM2 deficiency ===\n")
dir <- file.path(NEW, "GSE184877"); out_dir <- file.path(BASE, "GSE184877"); dir.create(out_dir, showWarnings=FALSE)
for(sm_file in list.files(dir, pattern="series_matrix.txt.gz$", full.names=TRUE)) {
  tryCatch({
    eset <- getGEO(filename=sm_file, getGPL=FALSE)
    exp <- exprs(eset); cat(sprintf("  %s: %d x %d\n", basename(sm_file), nrow(exp), ncol(exp)))
    if(nrow(exp) > 0) {
      if(max(exp,na.rm=TRUE)>100) exp <- log2(exp+1)
      base_name <- gsub("\\.txt\\.gz$", "", basename(sm_file))
      write_xlsx(as.data.frame(exp) %>% rownames_to_column("ProbeID"), file.path(out_dir, paste0(base_name, "_expression.xlsx")))
      pd <- pData(eset); si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
      for(col in colnames(pd)) { vals <- as.character(pd[[col]]); if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) si[[col]] <- vals }
      for(col in grep("characteristics", colnames(pd), value=TRUE)) { vals <- as.character(pd[[col]]); parts <- strsplit(vals[1], ": ")[[1]]; if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) } }
      write_xlsx(si, file.path(out_dir, paste0(base_name, "_sample_info.xlsx")))
      cat("  Saved\n")
    }
  }, error=function(e) cat(sprintf("  Error: %s\n", e$message)))
}

cat("\nAll done!\n")