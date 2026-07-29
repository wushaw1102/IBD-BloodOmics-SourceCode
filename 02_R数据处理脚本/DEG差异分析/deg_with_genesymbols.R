# Re-run DEG using gene symbol expression matrices + generate plots
library(readxl); library(writexl); library(limma); library(dplyr); library(tibble)
library(ggplot2); library(ggrepel); library(pheatmap)
BASE <- "C:/7.22_GEO_IBD"

# Find all datasets with _genesymbol.xlsx files
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本|GPL|new", dirs)]

for(d in dirs) {
  gse_id <- basename(d)
  gs_files <- list.files(d, pattern="genesymbol\\.xlsx$", full.names=TRUE)
  if(length(gs_files) == 0) next

  cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
  cat(sprintf("=== %s ===\n", gse_id))

  for(gs_file in gs_files) {
    # Load gene symbol expression matrix
    data <- read_excel(gs_file)
    num_cols <- sapply(data, is.numeric)
    if(sum(num_cols) < 3) { cat("  Not enough numeric columns\n"); next }

    exp_mat <- as.matrix(data[, num_cols])
    rownames(exp_mat) <- as.character(data[[1]])
    cat(sprintf("  Expression: %d genes x %d samples\n", nrow(exp_mat), ncol(exp_mat)))

    # Get sample info - try to load from series_matrix or sample_info
    si <- NULL
    sm_files <- list.files(d, pattern="series_matrix.txt.gz$", full.names=TRUE)
    if(length(sm_files) > 0) {
      tryCatch({
        eset <- getGEO(filename=sm_files[1], getGPL=FALSE)
        pd <- pData(eset)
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
      }, error=function(e) NULL)
    }

    if(is.null(si)) {
      # Try to infer groups from sample names
      sample_names <- colnames(exp_mat)
      inferred <- unique(gsub("[0-9].*$", "", sample_names))
      if(length(inferred) >= 2 && length(inferred) <= 10) {
        si <- data.frame(SampleID=sample_names, Group=gsub("[0-9].*$", "", sample_names), row.names=sample_names)
      } else {
        cat("  No sample info available\n")
        next
      }
    }

    # Find group columns
    group_cols <- c()
    for(col in colnames(si)) {
      uv <- unique(si[[col]])
      if(length(uv) >= 2 && length(uv) <= 20) {
        group_cols <- c(group_cols, col)
      }
    }
    if(length(group_cols) == 0) { cat("  No group columns\n"); next }

    # Run DEG for each group column
    deg_dir <- file.path(d, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
    plot_dir <- file.path(d, "DEG_plots"); dir.create(plot_dir, showWarnings=FALSE)
    deg_count <- 0

    for(col in group_cols) {
      vals <- as.character(si[[col]])
      uv <- unique(vals); uv <- uv[!is.na(uv) & uv != "" & uv != "NA"]
      if(length(uv) < 2) next

      cat(sprintf("  Groups: %s (%d levels)\n", col, length(uv)))

      # Pairwise comparisons
      for(i in 1:min(length(uv)-1, 5)) {
        for(j in (i+1):min(length(uv), i+5)) {
          grp1 <- uv[i]; grp2 <- uv[j]
          idx1 <- which(vals == grp1); idx2 <- which(vals == grp2)
          if(length(idx1) < 2 || length(idx2) < 2) next

          sample_names <- rownames(si)[c(idx1, idx2)]
          common <- intersect(sample_names, colnames(exp_mat))
          if(length(common) < 4) next

          # Create groups
          g_sub <- factor(ifelse(common %in% rownames(si)[idx1], grp1, grp2), levels=c(grp1, grp2))
          e_sub <- exp_mat[, common, drop=FALSE]

          comp_name <- paste0(gsub("[^a-zA-Z0-9]", "_", substr(grp1,1,20)), "_vs_", gsub("[^a-zA-Z0-9]", "_", substr(grp2,1,20)))
          deg_file <- file.path(deg_dir, paste0(gse_id, "_", comp_name, "_DEG.xlsx"))

          # Run limma
          tryCatch({
            design <- model.matrix(~g_sub)
            fit <- lmFit(e_sub, design) %>% eBayes()
            deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
            deg$FC <- 2^deg$logFC
            deg$change <- "NS"
            deg$change[deg$P.Value < 0.05 & deg$logFC > log2(1.5)] <- "Up"
            deg$change[deg$P.Value < 0.05 & deg$logFC < -log2(1.5)] <- "Down"
            nu <- sum(deg$change=="Up", na.rm=TRUE)
            nd <- sum(deg$change=="Down", na.rm=TRUE)
            cat(sprintf("    %s: Up=%d Down=%d\n", comp_name, nu, nd))

            # Save DEG
            write_xlsx(deg, deg_file)
            deg_count <- deg_count + 1

            # === Volcano Plot ===
            if(nu+nd > 0) {
              # Top genes for labeling
              top_up <- deg %>% filter(change=="Up") %>% arrange(P.Value) %>% slice_head(n=10)
              top_down <- deg %>% filter(change=="Down") %>% arrange(P.Value) %>% slice_head(n=10)
              label_genes <- bind_rows(top_up, top_down)

              xmax <- max(abs(deg$logFC), na.rm=TRUE) * 1.1
              ymax <- max(-log10(deg$P.Value), na.rm=TRUE) * 1.1

              p <- ggplot(deg, aes(x=logFC, y=-log10(P.Value), color=change)) +
                geom_point(alpha=0.4, size=1.5) +
                scale_color_manual(values=c("Down"="#42B1DA", "NS"="grey75", "Up"="#DD7077")) +
                geom_vline(xintercept=c(-log2(1.5), log2(1.5)), linetype="dashed", alpha=0.5) +
                geom_hline(yintercept=-log10(0.05), linetype="dashed", alpha=0.5) +
                geom_text_repel(data=label_genes, aes(label=gene), size=2.5, max.overlaps=15) +
                xlim(-xmax, xmax) + ylim(0, ymax) +
                labs(x="log2(Fold Change)", y="-log10(P-value)",
                     title=paste0(gse_id, ": ", comp_name),
                     subtitle=paste0("Up:", nu, "  Down:", nd)) +
                theme_bw() + theme(plot.title=element_text(face="bold", size=10),
                                  legend.position="none")

              ggsave(file.path(plot_dir, paste0(comp_name, "_volcano.png")), p, width=8, height=6, dpi=150)
              cat(sprintf("      Volcano saved\n"))
            }

            # === Heatmap for top DEGs ===
            if(nu+nd > 10 && nu+nd <= 500) {
              sig_genes <- deg$gene[deg$change != "NS"]
              if(length(sig_genes) > 100) sig_genes <- sig_genes[1:100]
              sig_genes <- intersect(sig_genes, rownames(e_sub))

              if(length(sig_genes) >= 5) {
                mat <- e_sub[sig_genes, , drop=FALSE]
                mat <- mat - rowMeans(mat)  # Center
                annotation_col <- data.frame(Group=g_sub, row.names=common)

                pheatmap(mat, scale="none", cluster_cols=TRUE, show_rownames=FALSE,
                        annotation_col=annotation_col,
                        main=paste0(gse_id, ": ", comp_name, " (", length(sig_genes), " genes)"),
                        filename=file.path(plot_dir, paste0(comp_name, "_heatmap.png")),
                        width=8, height=6, dpi=150)
                cat(sprintf("      Heatmap saved\n"))
              }
            }
          }, error=function(e) cat(sprintf("    Error: %s\n", e$message)))
        }
      }
    }

    # === PCA Plot ===
    if(ncol(exp_mat) >= 5 && nrow(exp_mat) >= 100) {
      # Use top variable genes
      gene_vars <- apply(exp_mat, 1, var, na.rm=TRUE)
      top_genes <- head(order(gene_vars, decreasing=TRUE), 2000)
      pca_data <- exp_mat[top_genes, ]
      pca_data <- pca_data[complete.cases(pca_data), ]

      if(nrow(pca_data) >= 100) {
        pca <- prcomp(t(scale(t(pca_data))), scale.=FALSE)
        pca_df <- as.data.frame(pca$x)
        pca_df$Sample <- rownames(pca_df)

        pve1 <- round(100 * summary(pca)$importance[2,1], 1)
        pve2 <- round(100 * summary(pca)$importance[2,2], 1)

        # Try to add group colors
        if(!is.null(si) && length(group_cols) > 0) {
          for(gc in group_cols) {
            pca_df$Group <- si[[gc]][match(rownames(pca_df), rownames(si))]
            if(length(unique(pca_df$Group)) >= 2 && length(unique(pca_df$Group)) <= 10) break
          }
        }
        if(!"Group" %in% colnames(pca_df) || length(unique(pca_df$Group)) > 10) {
          pca_df$Group <- "All"
        }

        p <- ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
          geom_point(alpha=0.7, size=2.5) +
          stat_ellipse(level=0.95, linewidth=0.5) +
          labs(x=paste0("PC1 (", pve1, "%)"), y=paste0("PC2 (", pve2, "%)"),
               title=paste0(gse_id, " PCA")) +
          theme_bw() + theme(plot.title=element_text(face="bold"))

        ggsave(file.path(plot_dir, "PCA.png"), p, width=8, height=6, dpi=150)
        cat(sprintf("  PCA saved\n"))
      }
    }
  }
}

cat(sprintf("\n%s\n", paste(rep("=", 60), collapse="")))
cat("All DEG analysis with gene symbols complete!\n")