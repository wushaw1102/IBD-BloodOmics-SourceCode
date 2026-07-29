# Process RAW.tar datasets - extract expression matrices
library(writexl); library(dplyr); library(tidyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"

# ============ GSE143507: TPM files ============
cat("=== GSE143507: TPM (bulk RNA-seq) ===\n")
dir <- file.path(BASE, "GSE143507")
tar_file <- file.path(dir, "GSE143507_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
tpm_files <- list.files(tmpdir, pattern="TPM.txt.gz$", full.names=TRUE)
cat(sprintf("  Found %d TPM files\n", length(tpm_files)))

# Process each file and merge by Gene_name
all_data <- list()
for(f in tpm_files) {
  sample_name <- gsub("_TPM.*|.txt.gz", "", basename(f))
  d <- read.table(f, header=TRUE, stringsAsFactors=FALSE, sep="\t")
  if(ncol(d) >= 3) {
    # Aggregate by Gene_name (remove duplicates)
    d_agg <- aggregate(TPM ~ Gene_name, data=d, sum)
    all_data[[sample_name]] <- d_agg
    cat(".")
  }
}
cat("\n")

# Build matrix from list
all_genes <- unique(unlist(lapply(all_data, function(x) x$Gene_name)))
cat(sprintf("  Total unique genes: %d\n", length(all_genes)))
cat(sprintf("  Total samples: %d\n", length(all_data)))

# Create expression matrix
expr_matrix <- data.frame(Gene_name = all_genes, stringsAsFactors=FALSE)
for(sname in names(all_data)) {
  expr_matrix[[sname]] <- all_data[[sname]]$TPM[match(all_genes, all_data[[sname]]$Gene_name)]
}
expr_matrix[is.na(expr_matrix)] <- 0
cat(sprintf("  Expression matrix: %d x %d\n", nrow(expr_matrix), ncol(expr_matrix)-1))

write_xlsx(expr_matrix, file.path(dir, "GSE143507_TPM_expression.xlsx"))
cat("  Saved TPM expression!\n")

si <- data.frame(SampleID=names(all_data), stringsAsFactors=FALSE)
write_xlsx(si, file.path(dir, "GSE143507_sample_info.xlsx"))

unlink(tmpdir, recursive=TRUE)
cat("  GSE143507 done!\n")

# ============ GSE169569: miRNA ============
cat("\n=== GSE169569: miRNA ===\n")
dir <- file.path(BASE, "GSE169569")
tar_file <- file.path(dir, "GSE169569_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
mir_files <- list.files(tmpdir, pattern="mirna.txt.gz$", full.names=TRUE)
cat(sprintf("  Found %d miRNA files\n", length(mir_files)))

all_mir <- list()
for(f in mir_files) {
  sample_name <- gsub("\\.mirna.*", "", basename(f))
  d <- read.table(f, header=TRUE, stringsAsFactors=FALSE, sep="\t")
  mir_agg <- aggregate(freq ~ mir, data=d, sum)
  all_mir[[sample_name]] <- mir_agg
  cat(".")
}
cat("\n")

all_mirs <- unique(unlist(lapply(all_mir, function(x) x$mir)))
mir_matrix <- data.frame(miRNA = all_mirs, stringsAsFactors=FALSE)
for(sname in names(all_mir)) {
  mir_matrix[[sname]] <- all_mir[[sname]]$freq[match(all_mirs, all_mir[[sname]]$mir)]
}
mir_matrix[is.na(mir_matrix)] <- 0
cat(sprintf("  miRNA matrix: %d x %d\n", nrow(mir_matrix), ncol(mir_matrix)-1))

write_xlsx(mir_matrix, file.path(dir, "GSE169569_miRNA_expression.xlsx"))
si <- data.frame(SampleID=names(all_mir), stringsAsFactors=FALSE)
write_xlsx(si, file.path(dir, "GSE169569_sample_info.xlsx"))
unlink(tmpdir, recursive=TRUE)
cat("  GSE169569 done!\n")

# ============ GSE169570: miRNA ============
cat("\n=== GSE169570: miRNA ===\n")
dir <- file.path(BASE, "GSE169570")
tar_file <- file.path(dir, "GSE169570_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
mir_files <- list.files(tmpdir, pattern="mirna.txt.gz$", full.names=TRUE)
cat(sprintf("  Found %d miRNA files\n", length(mir_files)))

all_mir <- list()
for(f in mir_files) {
  sample_name <- gsub("\\.mirna.*", "", basename(f))
  d <- read.table(f, header=TRUE, stringsAsFactors=FALSE, sep="\t")
  mir_agg <- aggregate(freq ~ mir, data=d, sum)
  all_mir[[sample_name]] <- mir_agg
  cat(".")
}
cat("\n")

all_mirs <- unique(unlist(lapply(all_mir, function(x) x$mir)))
mir_matrix <- data.frame(miRNA = all_mirs, stringsAsFactors=FALSE)
for(sname in names(all_mir)) {
  mir_matrix[[sname]] <- all_mir[[sname]]$freq[match(all_mirs, all_mir[[sname]]$mir)]
}
mir_matrix[is.na(mir_matrix)] <- 0
cat(sprintf("  miRNA matrix: %d x %d\n", nrow(mir_matrix), ncol(mir_matrix)-1))

write_xlsx(mir_matrix, file.path(dir, "GSE169570_miRNA_expression.xlsx"))
si <- data.frame(SampleID=names(all_mir), stringsAsFactors=FALSE)
write_xlsx(si, file.path(dir, "GSE169570_sample_info.xlsx"))
unlink(tmpdir, recursive=TRUE)
cat("  GSE169570 done!\n")

# ============ GSE191328: featureCounts ============
cat("\n=== GSE191328: featureCounts (RNA-seq) ===\n")
dir <- file.path(BASE, "GSE191328")
tar_file <- file.path(dir, "GSE191328_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)
fc_files <- list.files(tmpdir, pattern="featureCounts.txt.gz$", full.names=TRUE)
cat(sprintf("  Found %d featureCounts files\n", length(fc_files)))

all_fc <- list()
for(f in fc_files) {
  sample_name <- gsub("_Aligned.*", "", basename(f))
  d <- read.table(f, header=TRUE, stringsAsFactors=FALSE, skip=1)
  count_col <- ncol(d)
  all_fc[[sample_name]] <- d[, c(1, count_col)]
  colnames(all_fc[[sample_name]]) <- c("Geneid", sample_name)
  cat(".")
}
cat("\n")

all_genes <- unique(unlist(lapply(all_fc, function(x) x$Geneid)))
fc_matrix <- data.frame(Geneid = all_genes, stringsAsFactors=FALSE)
for(sname in names(all_fc)) {
  fc_matrix[[sname]] <- all_fc[[sname]][[sname]][match(all_genes, all_fc[[sname]]$Geneid)]
}
fc_matrix[is.na(fc_matrix)] <- 0
cat(sprintf("  Counts matrix: %d x %d\n", nrow(fc_matrix), ncol(fc_matrix)-1))

write_xlsx(fc_matrix, file.path(dir, "GSE191328_raw_counts.xlsx"))
si <- data.frame(SampleID=names(all_fc), stringsAsFactors=FALSE)
write_xlsx(si, file.path(dir, "GSE191328_sample_info.xlsx"))
unlink(tmpdir, recursive=TRUE)
cat("  GSE191328 done!\n")

# ============ GSE83381: counts + FPKM ============
cat("\n=== GSE83381: counts + FPKM ===\n")
dir <- file.path(BASE, "GSE83381")
tar_file <- file.path(dir, "GSE83381_RAW.tar")
tmpdir <- file.path(dir, "tmp_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)

# Counts
count_files <- list.files(tmpdir, pattern="ready.counts.txt.gz$", full.names=TRUE)
cat(sprintf("  Found %d count files\n", length(count_files)))

all_counts <- list()
for(f in count_files) {
  sample_name <- gsub("-ready\\.counts.*", "", basename(f))
  d <- read.table(f, header=FALSE, stringsAsFactors=FALSE, sep="\t")
  all_counts[[sample_name]] <- d
  colnames(all_counts[[sample_name]]) <- c("Geneid", sample_name)
  cat(".")
}
cat("\n")

all_genes <- unique(unlist(lapply(all_counts, function(x) x$Geneid)))
count_matrix <- data.frame(Geneid = all_genes, stringsAsFactors=FALSE)
for(sname in names(all_counts)) {
  count_matrix[[sname]] <- all_counts[[sname]][[sname]][match(all_genes, all_counts[[sname]]$Geneid)]
}
count_matrix[is.na(count_matrix)] <- 0
cat(sprintf("  Counts matrix: %d x %d\n", nrow(count_matrix), ncol(count_matrix)-1))

write_xlsx(count_matrix, file.path(dir, "GSE83381_raw_counts.xlsx"))

# FPKM
fpkm_files <- list.files(tmpdir, pattern="fpkm.txt.gz$", full.names=TRUE)
cat(sprintf("  Found %d FPKM files\n", length(fpkm_files)))

all_fpkm <- list()
for(f in fpkm_files) {
  sample_name <- gsub("\\.fpkm.*", "", basename(f))
  d <- read.table(f, header=FALSE, stringsAsFactors=FALSE, sep="\t")
  all_fpkm[[sample_name]] <- d
  colnames(all_fpkm[[sample_name]]) <- c("Geneid", sample_name)
  cat(".")
}
cat("\n")

fpkm_matrix <- data.frame(Geneid = all_genes, stringsAsFactors=FALSE)
for(sname in names(all_fpkm)) {
  fpkm_matrix[[sname]] <- all_fpkm[[sname]][[sname]][match(all_genes, all_fpkm[[sname]]$Geneid)]
}
fpkm_matrix[is.na(fpkm_matrix)] <- 0
cat(sprintf("  FPKM matrix: %d x %d\n", nrow(fpkm_matrix), ncol(fpkm_matrix)-1))

write_xlsx(fpkm_matrix, file.path(dir, "GSE83381_FPKM_expression.xlsx"))

si <- data.frame(SampleID=names(all_counts), stringsAsFactors=FALSE)
write_xlsx(si, file.path(dir, "GSE83381_sample_info.xlsx"))
unlink(tmpdir, recursive=TRUE)
cat("  GSE83381 done!\n")

cat("\nAll RAW.tar extraction complete!\n")