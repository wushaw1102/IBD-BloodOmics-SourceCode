library(readxl)
BASE <- "C:/7.22_GEO_IBD"
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本", dirs)]

for(d in dirs) {
  id <- basename(d)
  expr_files <- list.files(d, pattern="expression.*\\.xlsx$", full.names=TRUE)
  expr_files <- expr_files[!grepl("and_sample", expr_files)]
  if(length(expr_files) == 0) next

  f <- expr_files[1]
  tryCatch({
    d <- read_excel(f)
    first_col <- colnames(d)[1]
    first_vals <- as.character(head(d[[1]], 5))
    # Detect ID type
    id_type <- "unknown"
    if(grepl("^ENSG", first_vals[1])) id_type <- "Ensembl_ID"
    else if(grepl("^[0-9]+$", first_vals[1])) id_type <- "Numeric_ID"
    else if(grepl("^[A-Z0-9]+_", first_vals[1])) id_type <- "Probe_ID"
    else if(grepl("^[A-Z][a-z0-9]+$", first_vals[1])) id_type <- "Gene_Symbol"
    else if(grepl("^hsa-", first_vals[1])) id_type <- "miRNA"
    else if(grepl("^GSM", first_vals[1])) id_type <- "GSM_ID"
    else if(grepl("^ILMN", first_vals[1])) id_type <- "Illumina_Probe"
    else if(grepl("^A_", first_vals[1])) id_type <- "Agilent_Probe"
    else if(grepl("^[0-9]+_", first_vals[1])) id_type <- "Probe_ID"
    else if(grepl("^[A-Z][A-Z][A-Z][0-9]", first_vals[1])) id_type <- "Affy_Probe"
    else id_type <- first_col

    cat(sprintf("%s: %s | col=%s | samples=%d | e.g. %s\n",
        id, id_type, first_col, ncol(d)-1, paste(first_vals[1:3], collapse=", ")))
  }, error=function(e) {
    cat(sprintf("%s: ERROR - %s\n", id, e$message))
  })
}