# Process GSE191297 - Methylation EPIC IDAT data
library(minfi); library(GEOquery); library(writexl); library(limma); library(dplyr); library(tibble)
BASE <- "C:/7.22_GEO_IBD"
dir <- file.path(BASE, "GSE191297")
tar_file <- file.path(dir, "GSE191297_RAW.tar")
tmpdir <- file.path(dir, "idat_extract")
dir.create(tmpdir, showWarnings=FALSE, recursive=TRUE)

cat("=== GSE191297: Methylation EPIC ===\n")

# 1. Extract IDAT files
cat("Extracting IDAT files...\n")
system(sprintf("tar xf \"%s\" -C \"%s\"", tar_file, tmpdir), ignore.stderr=TRUE)

# List IDAT files
idat_files <- list.files(tmpdir, pattern="\\.idat\\.gz$")
cat(sprintf("  Found %d IDAT files (%d pairs)\n", length(idat_files), length(idat_files)/2))

# Need to decompress IDAT files for minfi
cat("Decompressing IDAT files...\n")
for(f in idat_files) {
  system(sprintf("gunzip -f \"%s/%s\"", tmpdir, f), ignore.stderr=TRUE)
}

# 2. Read with minfi
cat("Reading IDAT files with minfi...\n")
idat_files_raw <- list.files(tmpdir, pattern="\\.idat$")
cat(sprintf("  Decompressed: %d files\n", length(idat_files_raw)))

# Get sample sheet
targets <- data.frame(
  Basename = gsub("_(Grn|Red)\\.idat$", "", file.path(tmpdir, idat_files_raw[grep("Grn", idat_files_raw)])),
  stringsAsFactors=FALSE
)
cat(sprintf("  Samples: %d\n", nrow(targets)))

# Read with minfi
cat("  Reading methylation data (this may take a while)...\n")
rgSet <- read.metharray.exp(targets=targets, force=TRUE)
cat(sprintf("  RGChannelSet: %d probes x %d samples\n", nrow(rgSet), ncol(rgSet)))

# Preprocess with preprocessQuantile (noob-like, faster)
cat("  Preprocessing...\n)
msSet <- preprocessQuantile(rgSet)
cat(sprintf("  MethylSet: %d probes x %d samples\n", nrow(msSet), ncol(msSet)))

# Get beta values
beta <- getBeta(msSet)
cat(sprintf("  Beta values: %d x %d\n", nrow(beta), ncol(beta)))

# Save beta matrix
write_xlsx(as.data.frame(beta) %>% rownames_to_column("ProbeID"),
           file.path(dir, "GSE191297_methylation_beta.xlsx"))
cat("  Saved beta values!\n")

# 3. Download GEO metadata
cat("Downloading GEO metadata...\n")
tryCatch({
  g <- getGEO("GSE191297", getGPL=FALSE)
  if(is.list(g)) g <- g[[1]]
  pd <- pData(g)
  si <- data.frame(SampleID=rownames(pd), Title=as.character(pd$title), stringsAsFactors=FALSE)
  for(col in grep("characteristics", colnames(pd), value=TRUE)) {
    vals <- as.character(pd[[col]])
    parts <- strsplit(vals[1], ": ")[[1]]
    if(length(parts)==2) {
      key <- gsub("[^a-zA-Z0-9]", "_", parts[1])
      si[[key]] <- sapply(strsplit(vals, ": "), "[", 2)
    }
  }
  write_xlsx(si, file.path(dir, "GSE191297_sample_info.xlsx"))
  cat("  Saved sample info!\n")

  # Print groups
  cat("  Groups:\n")
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) >= 2 && length(uv) <= 20) {
      cat(sprintf("    %s: %s\n", col, paste(uv, collapse=", ")))
    }
  }

  # 4. Run differential methylation analysis
  cat("  Running differential methylation...\n")
  group_cols <- c()
  for(col in colnames(si)) {
    uv <- unique(si[[col]])
    if(length(uv) >= 2 && length(uv) <= 20) {
      group_cols <- c(group_cols, col)
    }
  }

  deg_dir <- file.path(dir, "DEG_results"); dir.create(deg_dir, showWarnings=FALSE)
  deg_count <- 0

  for(col in group_cols) {
    vals <- as.character(si[[col]])
    uv <- unique(vals)
    uv <- uv[!is.na(uv) & uv != "" & uv != "NA"]
    if(length(uv) < 2) next

    # Match samples
    common <- intersect(colnames(beta), rownames(si))
    cat(sprintf("  Matched samples: %d\n", length(common)))

    if(length(common) < 4) {
      # Try positional matching
      cat("  Few matched samples, trying positional...\n")
      common <- colnames(beta)[1:min(ncol(beta), nrow(si))]
    }

    for(i in 1:min(length(uv)-1, 5)) {
      for(j in (i+1):min(length(uv), i+5)) {
        grp1 <- uv[i]; grp2 <- uv[j]
        idx1 <- which(vals == grp1); idx2 <- which(vals == grp2)
        if(length(idx1) < 2 || length(idx2) < 2) next

        # Match by position
        sample_names <- rownames(si)[c(idx1, idx2)]
        matched <- intersect(sample_names, common)
        if(length(matched) < 4) {
          matched <- common[1:min(length(common), length(idx1)+length(idx2))]
          if(length(matched) < 4) next
          g_sub <- factor(c(rep(grp1, length(idx1)), rep(grp2, length(idx2)))[1:length(matched)],
                         levels=c(grp1, grp2))
        } else {
          g_sub <- factor(ifelse(matched %in% rownames(si)[idx1], grp1, grp2), levels=c(grp1, grp2))
        }

        cat(sprintf("    %s vs %s: %d vs %d\n", grp1, grp2, sum(g_sub==grp1), sum(g_sub==grp2)))
        e_sub <- beta[, matched, drop=FALSE]

        tryCatch({
          design <- model.matrix(~g_sub)
          fit <- lmFit(e_sub, design) %>% eBayes()
          deg <- topTable(fit, coef=2, number=Inf) %>% rownames_to_column("probe")
          deg$diff <- deg$logFC  # beta difference
          deg$change <- "NS"
          deg$change[deg$P.Value<0.05 & abs(deg$logFC)>0.1] <- ifelse(deg$logFC[deg$P.Value<0.05 & abs(deg$logFC)>0.1] > 0, "Hyper", "Hypo")
          nu <- sum(deg$change=="Hyper", na.rm=TRUE)
          nd <- sum(deg$change=="Hypo", na.rm=TRUE)
          cat(sprintf("      Hyper=%d Hypo=%d\n", nu, nd))

          comp_name <- paste0(gsub("[^a-zA-Z0-9]", "_", grp1), "_vs_", gsub("[^a-zA-Z0-9]", "_", grp2))
          write_xlsx(deg, file.path(deg_dir, paste0("GSE191297_", comp_name, "_DMR.xlsx")))
          deg_count <- deg_count + 1
        }, error=function(e) cat(sprintf("      Error: %s\n", e$message)))
      }
    }
  }
  cat(sprintf("  Total DMR files: %d\n", deg_count))
}, error=function(e) cat("  GEO error:", e$message, "\n"))

# Cleanup
unlink(tmpdir, recursive=TRUE)
cat("\nGSE191297 processing complete!\n")