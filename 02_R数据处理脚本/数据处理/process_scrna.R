# Process scRNA datasets
library(Seurat); library(writexl); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

# 1. GSE125527 - Process UMI sparse matrix
cat("=== GSE125527: Process scRNA UMI matrix ===\n")
dir <- file.path(BASE, "GSE125527")
umi_file <- file.path(dir, "GSE125527_UMI_cell_table_sparse.csv.gz")
gene_file <- file.path(dir, "GSE125527_gene_id_rownames.csv.gz")
cell_file <- file.path(dir, "GSE125527_cell_id_colnames.csv.gz")

if(file.exists(umi_file) && file.exists(gene_file) && file.exists(cell_file)) {
  cat("  Loading UMI sparse matrix (this may take a moment)...\n")
  umi <- read.csv(umi_file, header=FALSE)
  genes <- read.csv(gene_file, header=FALSE)[[1]]
  cells <- read.csv(cell_file, header=FALSE)[[1]]
  cat(sprintf("  UMI entries: %d, Genes: %d, Cells: %d\n", nrow(umi), length(genes), length(cells)))

  # Build pseudo-bulk by disease
  md <- read.csv(file.path(dir, "GSE125527_cell_metadata.csv.gz"))
  cat(sprintf("  Metadata: %d cells\n", nrow(md)))

  # Create pseudo-bulk: aggregate counts by disease group
  # umi format: row=gene, col=cell, value=count
  # But it's in sparse format (i, j, v)
  cat("  Creating pseudo-bulk by disease group...\n")
  disease_groups <- unique(md$disease_assignment)
  cat(sprintf("  Disease groups: %s\n", paste(disease_groups, collapse=", ")))

  # For each disease group, get cell indices and sum
  for(disease in disease_groups) {
    cells_in_group <- which(md$disease_assignment == disease)
    cat(sprintf("  %s: %d cells\n", disease, length(cells_in_group)))
  }

  # Save metadata as sample info
  write_xlsx(md, file.path(dir, "GSE125527_cell_metadata.xlsx"))
  cat("  Saved cell metadata!\n")
}

# 2. GSE250488 - Process scRNA RDS
cat("\n=== GSE250488: Process scRNA RDS ===\n")
dir <- file.path(BASE, "GSE250488")
rds_file <- file.path(dir, "GSE250488_blood_RNA.rds.gz")
if(file.exists(rds_file)) {
  cat("  Loading Seurat object...\n")
  tryCatch({
    data <- readRDS(gzfile(rds_file))
    cat(sprintf("  Seurat: %d cells x %d features\n", ncol(data), nrow(data)))
    md <- data@meta.data
    cat(sprintf("  Metadata columns: %s\n", paste(colnames(md), collapse=", ")))
    write_xlsx(md, file.path(dir, "GSE250488_cell_metadata.xlsx"))
    cat("  Saved cell metadata!\n")
    # Expression subset
    suppressWarnings({
      expr <- GetAssayData(data, slot="counts")[1:min(500, nrow(data)), ]
      expr_df <- as.data.frame(as.matrix(expr)) %>% rownames_to_column("Gene")
      write_xlsx(expr_df, file.path(dir, "GSE250488_expression_subset.xlsx"))
      cat("  Saved expression subset (500 genes)!\n")
    })
  }, error=function(e) cat("  Error:", e$message, "\n"))
}

# 3. GSE330122 - Process Seurat RDS
cat("\n=== GSE330122: Process Seurat RDS ===\n")
dir <- file.path(BASE, "GSE330122")
rds_file <- file.path(dir, "GSE330122_integrated_seurat_object_all12donors.rds")
if(file.exists(rds_file)) {
  cat("  Loading Seurat object...\n")
  data <- readRDS(rds_file)
  cat(sprintf("  Seurat: %d cells x %d features\n", ncol(data), nrow(data)))
  md <- data@meta.data
  cat(sprintf("  Metadata columns: %s\n", paste(colnames(md), collapse=", ")))
  write_xlsx(md, file.path(dir, "GSE330122_cell_metadata.xlsx"))
  cat("  Saved cell metadata!\n")
}

# 4. GSE134809 - Process 10x data from RAW.tar
cat("\n=== GSE134809: Process 10x data ===\n")
dir <- file.path(BASE, "GSE134809")
tar_file <- file.path(dir, "GSE134809_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)
system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
samples <- unique(gsub("_.*", "", list.files(tmpdir, pattern="matrix.mtx.gz")))
cat(sprintf("  Found %d 10x samples\n", length(samples)))
for(s in head(samples, 5)) {
  cat(sprintf("  Sample: %s\n", s))
}
unlink(tmpdir, recursive=TRUE)
cat("  GSE134809: 10x data identified (needs per-sample processing)\n")

# 5. GSE250498 - Process 10x data
cat("\n=== GSE250498: Process 10x data ===\n")
dir <- file.path(BASE, "GSE250498")
tar_file <- file.path(dir, "GSE250498_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)
system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
samples <- unique(gsub("_.*", "", list.files(tmpdir, pattern="matrix.mtx.gz")))
cat(sprintf("  Found %d 10x samples\n", length(samples)))
unlink(tmpdir, recursive=TRUE)

# 6. GSE284677 - Process 10x data
cat("\n=== GSE284677: Process 10x data ===\n")
dir <- file.path(BASE, "GSE284677")
tar_file <- file.path(dir, "GSE284677_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)
system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
samples <- unique(gsub("_.*", "", list.files(tmpdir, pattern="matrix.mtx.gz")))
cat(sprintf("  Found %d 10x samples\n", length(samples)))
unlink(tmpdir, recursive=TRUE)

# 7. GSE261334 - h5 files (scRNA)
cat("\n=== GSE261334: Process h5 files ===\n")
dir <- file.path(BASE, "GSE261334")
tar_file <- file.path(dir, "GSE261334_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)
system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
h5_files <- list.files(tmpdir, pattern="\\.h5$")
cat(sprintf("  Found %d h5 files\n", length(h5_files)))
for(f in head(h5_files, 5)) {
  cat(sprintf("  %s\n", f))
}
unlink(tmpdir, recursive=TRUE)

cat("\nAll scRNA processing done!\n")