# Fix missing datasets and PCA plots
library(readxl); library(writexl); library(limma); library(dplyr); library(tibble)
library(ggplot2); library(ggrepel); library(pheatmap); library(GEOquery)
BASE <- "C:/7.22_GEO_IBD"

# Process missing datasets
missing <- c("GSE161031", "GSE171770", "GSE186507", "GSE191328", "GSE83381")

for(gse_id in missing) {
  cat(sprintf("\n=== %s ===\n", gse_id))
  dir <- file.path(BASE, gse_id)
  gs_files <- list.files(dir, pattern="genesymbol\\.xlsx$", full.names=TRUE)
  if(length(gs_files) == 0) { cat("  No genesymbol file\n"); next }

  for(gs_file in gs_files) {
    data <- read_excel(gs_file)
    num_cols <- sapply(data, is.numeric)
    if(sum(num_cols) < 3) { cat("  Not enough numeric columns\n"); next }

    exp_mat <- as.matrix(data[, num_cols])
    rownames(exp_mat) <- as.character(data[[1]])
    cat(sprintf("  Expression: %d x %d\n", nrow(exp_mat), ncol(exp_mat)))

    # Get sample info from GEO
    si <- NULL
    tryCatch({
      sm_files <- list.files(dir, pattern="series_matrix.txt.gz$", full.names=TRUE)
      if(length(sm_files) > 0) {
        eset <- getGEO(filename=sm_files[1], getGPL=FALSE)
      } else {
        g <- getGEO(gse_id, getGPL=FALSE)
        if(is.list(g)) g <- g[[1]]
        eset <- g
      }
      pd <- pData(eset)
      si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
      for(col in colnames(pd)) {
        vals <- as.character(pd[[col]])
        if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) si[[col]] <- vals
      }
      for(col in grep("characteristics", colnames(pd), value=TRUE)) {
        vals <- as.character(pd[[col]])
        parts <- strsplit(vals[1], ": ")[[1]]
        if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
      }
      for(col in c("description", "source_name_ch1", "title")) {
        if(col %in% colnames(pd)) {
          uv <- unique(as.character(pd[[col]]))
          if(length(uv) <= 30 && length(uv) >= 2) si[[col]] <- as.character(pd[[col]])
        }
      }
    }, error=function(e) {
      # Try local sample_info
      si_files <- list.files(dir, pattern="sample_info.*\\.xlsx$", full.names=TRUE)
      if(length(si_files) > 0) {
        si <<- read_excel(si_files[1])
        if(ncol(si) >= 2) si <<- as.data.frame(si)
      }
    })

    if(is.null(si) || ncol(si) < 2) {
      cat("  No sample info\n")
      # Infer from column names
      sn <- colnames(exp_mat)
      inferred <- unique(gsub("[0-9_].*$", "", sn))
      if(length(inferred) >= 2 && length(inferred) <= 10) {
        si <- data.frame(SampleID=sn, Group=gsub("[0-9_].*$", "", sn), row.names=sn)
      } else { next }
    }

    # Find group columns
    group_cols <- c()
    for(col in colnames(si)) {
      uv <- unique(si[[col]])
      if(length(uv) >= 2 && length(uv) <= 20) group_cols <- c(group_cols, col)
    }
    if(length(group_cols) == 0) { cat("  No group columns\n"); next }

    # Match samples between expression matrix and sample info
    common_samples <- intersect(colnames(exp_mat), rownames(si))
    if(length(common_samples) == 0) {
      # Try positional matching
      cat("  No matching sample names, using positional matching\n")
      common_samples <- colnames(exp_mat)[1:min(ncol(exp_mat), nrow(si))]
    }
    cat(sprintf("  Matched samples: %d\n", length(common_samples)))

    deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
    plot_dir <- file.path(dir, "DEG_plots"); dir.create(plot_dir, showWarnings=FALSE)
    deg_count <- 0

    for(col in group_cols) {
      vals <- as.character(si[[col]])
      uv <- unique(vals); uv <- uv[!is.na(uv) & uv != "" & uv != "NA"]
      if(length(uv) < 2) next
      cat(sprintf("  Groups: %s (%d levels)\n", col, length(uv)))

      for(i in 1:min(length(uv)-1, 5)) {
        for(j in (i+1):min(length(uv), i+5)) {
          grp1 <- uv[i]; grp2 <- uv[j]
          idx1 <- which(vals == grp1); idx2 <- which(vals == grp2)
          if(length(idx1) < 2 || length(idx2) < 2) next

          sample_names <- rownames(si)[c(idx1, idx2)]
          common <- intersect(sample_names, common_samples)
          if(length(common) < 4) {
            common <- common_samples[1:min(length(idx1)+length(idx2), length(common_samples))]
            if(length(common) < 4) next
            g_sub <- factor(c(rep(grp1, length(idx1)), rep(grp2, length(idx2)))[1:length(common)], levels=c(grp1, grp2))
          } else {
            g_sub <- factor(ifelse(common %in% rownames(si)[idx1], grp1, grp2), levels=c(grp1, grp2))
          }
          e_sub <- exp_mat[, common, drop=FALSE]

          comp_name <- paste0(gsub("[^a-zA-Z0-9]", "_", substr(grp1,1,20)), "_vs_", gsub("[^a-zA-Z0-9]", "_", substr(grp2,1,20)))
          deg_file <- file.path(deg_dir, paste0(gse_id, "_", comp_name, "_DEG.xlsx"))

          tryCatch({
            design <- model.matrix(~g_sub)
            fit <- lmFit(e_sub, design) %>% eBayes()
            deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("gene")
            deg$FC <- 2^deg$logFC
            deg$change <- "NS"
            deg$change[deg$P.Value < 0.05 & deg$logFC > log2(1.5)] <- "Up"
            deg$change[deg$P.Value < 0.05 & deg$logFC < -log2(1.5)] <- "Down"
            nu <- sum(deg$change=="Up", na.rm=TRUE); nd <- sum(deg$change=="Down", na.rm=TRUE)
            cat(sprintf("    %s: Up=%d Down=%d\n", comp_name, nu, nd))

            write_xlsx(deg, deg_file); deg_count <- deg_count + 1

            # Volcano
            if(nu+nd > 0) {
              top_up <- deg %>% filter(change=="Up") %>% arrange(P.Value) %>% slice_head(n=10)
              top_down <- deg %>% filter(change=="Down") %>% arrange(P.Value) %>% slice_head(n=10)
              label_genes <- bind_rows(top_up, top_down)
              xmax <- max(abs(deg$logFC), na.rm=TRUE) * 1.1
              p <- ggplot(deg, aes(x=logFC, y=-log10(P.Value), color=change)) +
                geom_point(alpha=0.4, size=1.5) +
                scale_color_manual(values=c("Down"="#42B1DA", "NS"="grey75", "Up"="#DD7077")) +
                geom_vline(xintercept=c(-log2(1.5), log2(1.5)), linetype="dashed", alpha=0.5) +
                geom_hline(yintercept=-log10(0.05), linetype="dashed", alpha=0.5) +
                geom_text_repel(data=label_genes, aes(label=gene), size=2.5, max.overlaps=15) +
                xlim(-xmax, xmax) +
                labs(x="log2(FC)", y="-log10(P)", title=paste0(gse_id, ": ", comp_name), subtitle=paste0("Up:", nu, " Down:", nd)) +
                theme_bw() + theme(plot.title=element_text(face="bold", size=10), legend.position="none")
              ggsave(file.path(plot_dir, paste0(comp_name, "_volcano.png")), p, width=8, height=6, dpi=150)
            }
            # Heatmap
            if(nu+nd > 10) {
              sig_genes <- deg$gene[deg$change != "NS"]
              if(length(sig_genes) > 100) sig_genes <- sig_genes[1:100]
              sig_genes <- intersect(sig_genes, rownames(e_sub))
              if(length(sig_genes) >= 5) {
                mat <- e_sub[sig_genes, , drop=FALSE]
                mat <- mat - rowMeans(mat)
                ac <- data.frame(Group=g_sub, row.names=colnames(mat))
                pheatmap(mat, scale="none", cluster_cols=TRUE, show_rownames=FALSE, annotation_col=ac,
                        main=paste0(gse_id, ": ", comp_name, " (", nrow(mat), " genes)"),
                        filename=file.path(plot_dir, paste0(comp_name, "_heatmap.png")), width=8, height=6, dpi=150)
              }
            }
          }, error=function(e) cat(sprintf("    Error: %s\n", e$message)))
        }
      }
    }
    cat(sprintf("  Total DEG: %d\n", deg_count))
  }
}

# Now fix PCA for ALL datasets - ensure proper group coloring
cat("\n\n=== Fixing PCA plots for all datasets ===\n")
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本|GPL|new", dirs)]

for(d in dirs) {
  gse_id <- basename(d)
  gs_files <- list.files(d, pattern="genesymbol\\.xlsx$", full.names=TRUE)
  if(length(gs_files) == 0) next

  cat(sprintf("  %s\n", gse_id))

  for(gs_file in gs_files) {
    data <- read_excel(gs_file)
    num_cols <- sapply(data, is.numeric)
    if(sum(num_cols) < 3) next
    exp_mat <- as.matrix(data[, num_cols])
    rownames(exp_mat) <- as.character(data[[1]])
    if(ncol(exp_mat) < 5 || nrow(exp_mat) < 100) next

    # Get sample info
    si <- NULL
    tryCatch({
      sm_files <- list.files(d, pattern="series_matrix.txt.gz$", full.names=TRUE)
      if(length(sm_files) > 0) {
        eset <- getGEO(filename=sm_files[1], getGPL=FALSE)
      } else {
        g <- getGEO(gse_id, getGPL=FALSE)
        if(is.list(g)) g <- g[[1]]
        eset <- g
      }
      pd <- pData(eset)
      si <- data.frame(SampleID=rownames(pd), row.names=rownames(pd))
      for(col in colnames(pd)) {
        vals <- as.character(pd[[col]])
        if(length(unique(vals)) <= 30 && length(unique(vals)) >= 2) si[[col]] <- vals
      }
      for(col in grep("characteristics", colnames(pd), value=TRUE)) {
        vals <- as.character(pd[[col]])
        parts <- strsplit(vals[1], ": ")[[1]]
        if(length(parts)==2) { key <- gsub("[^a-zA-Z0-9]", "_", parts[1]); si[[key]] <- sapply(strsplit(vals, ": "), "[", 2) }
      }
      for(col in c("description", "source_name_ch1", "title")) {
        if(col %in% colnames(pd)) {
          uv <- unique(as.character(pd[[col]]))
          if(length(uv) <= 30 && length(uv) >= 2) si[[col]] <- as.character(pd[[col]])
        }
      }
    }, error=function(e) {
      si_files <- list.files(d, pattern="sample_info.*\\.xlsx$", full.names=TRUE)
      if(length(si_files) > 0) { si <<- read_excel(si_files[1]); if(ncol(si) >= 2) si <<- as.data.frame(si) }
    })

    if(is.null(si) || ncol(si) < 2) {
      sn <- colnames(exp_mat)
      inferred <- unique(gsub("[0-9_].*$", "", sn))
      if(length(inferred) >= 2 && length(inferred) <= 10) {
        si <- data.frame(SampleID=sn, Group=gsub("[0-9_].*$", "", sn), row.names=sn)
      } else { next }
    }

    # Find group columns
    group_cols <- c()
    for(col in colnames(si)) {
      uv <- unique(si[[col]])
      if(length(uv) >= 2 && length(uv) <= 20) group_cols <- c(group_cols, col)
    }
    if(length(group_cols) == 0) next

    # PCA
    plot_dir <- file.path(d, "DEG_plots"); dir.create(plot_dir, showWarnings=FALSE)
    gene_vars <- apply(exp_mat, 1, var, na.rm=TRUE)
    top_genes <- head(order(gene_vars, decreasing=TRUE), 2000)
    top_genes <- top_genes[!is.na(top_genes)]
    if(length(top_genes) >= 100) {
      pca_data <- exp_mat[top_genes, ]
      pca_data <- pca_data[complete.cases(pca_data), ]
      if(nrow(pca_data) >= 100) {
        pca <- prcomp(t(scale(t(pca_data))), scale.=FALSE)
        pca_df <- as.data.frame(pca$x)

        # Find best group column with most reasonable grouping
        best_group <- NULL
        best_n <- 0
        for(gc in group_cols) {
          grp <- si[[gc]][match(rownames(pca_df), rownames(si))]
          n_unique <- length(unique(na.omit(grp)))
          if(n_unique >= 2 && n_unique <= 10 && n_unique > best_n) {
            best_group <- grp
            best_n <- n_unique
            best_name <- gc
          }
        }

        if(!is.null(best_group)) {
          pca_df$Group <- best_group
          cat(sprintf("    PCA group: %s (%d levels)\n", best_name, best_n))
        } else {
          pca_df$Group <- "All"
          cat("    PCA: No suitable group found, using 'All'\n")
        }

        pve1 <- round(100 * summary(pca)$importance[2,1], 1)
        pve2 <- round(100 * summary(pca)$importance[2,2], 1)

        p <- ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
          geom_point(alpha=0.7, size=2.5) +
          labs(x=paste0("PC1 (", pve1, "%)"), y=paste0("PC2 (", pve2, "%)"), title=paste0(gse_id, " PCA (colored by ", best_name, ")")) +
          theme_bw() + theme(plot.title=element_text(face="bold", size=10))

        # Only add ellipse if group has enough samples
        if(!is.null(best_group) && best_n >= 2) {
          p <- p + stat_ellipse(level=0.95, linewidth=0.5)
        }

        ggsave(file.path(plot_dir, "PCA.png"), p, width=8, height=6, dpi=150)
        cat(sprintf("    PCA saved\n"))
      }
    }
  }
}

cat("\nAll done!\n")