library(readxl); library(ggplot2); library(GEOquery); library(dplyr)
BASE <- "C:/7.22_GEO_IBD"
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

    # Limit to 5000 most variable genes for speed
    gene_vars <- apply(exp_mat, 1, var, na.rm=TRUE)
    top_n <- min(5000, nrow(exp_mat))
    top_genes <- head(order(gene_vars, decreasing=TRUE), top_n)
    pca_data <- exp_mat[top_genes, ]
    pca_data <- pca_data[complete.cases(pca_data), ]
    if(nrow(pca_data) < 100) next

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
      if(length(inferred) >= 2 && length(inferred) <= 10)
        si <- data.frame(SampleID=sn, Group=gsub("[0-9_].*$", "", sn), row.names=sn)
      else next
    }

    # Use positional matching for PCA grouping
    n <- min(ncol(pca_data), nrow(si))
    pca_samples <- colnames(pca_data)[1:n]

    group_cols <- c()
    for(col in colnames(si)) {
      uv <- unique(si[[col]])
      if(length(uv) >= 2 && length(uv) <= 20) group_cols <- c(group_cols, col)
    }
    if(length(group_cols) == 0) next

    # PCA on samples (samples in rows, genes in columns)
    pca <- prcomp(t(pca_data[, 1:n, drop=FALSE]), scale.=TRUE, center=TRUE)
    pca_df <- as.data.frame(pca$x)

    best_group <- NULL; best_n_val <- 0; best_name <- "Group"
    for(gc in group_cols) {
      grp <- as.character(si[[gc]][1:n])
      n_unique <- length(unique(grp[!is.na(grp) & grp != "" & grp != "NA"]))
      if(n_unique >= 2 && n_unique <= 10 && n_unique > best_n_val) {
        best_group <- grp; best_n_val <- n_unique; best_name <- gc
      }
    }
    if(!is.null(best_group)) pca_df$Group <- best_group
    else { pca_df$Group <- "All"; best_name <- "no_group"; best_n_val <- 1 }

    pve1 <- round(100 * summary(pca)$importance[2,1], 1)
    pve2 <- round(100 * summary(pca)$importance[2,2], 1)

    p <- ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
      geom_point(alpha=0.7, size=2.5) +
      labs(x=paste0("PC1 (", pve1, "%)"), y=paste0("PC2 (", pve2, "%)"),
           title=paste0(gse_id, " PCA (", best_name, ")")) +
      theme_bw() + theme(plot.title=element_text(face="bold", size=10))
    if(!is.null(best_group) && best_n_val >= 2) p <- p + stat_ellipse(level=0.95, linewidth=0.5)

    plot_dir <- file.path(d, "DEG_plots"); dir.create(plot_dir, showWarnings=FALSE)
    ggsave(file.path(plot_dir, "PCA.png"), p, width=8, height=6, dpi=150)
    cat(sprintf("    PCA: %s (%d groups)\n", best_name, best_n_val))
  }
}
cat("Done!\n")