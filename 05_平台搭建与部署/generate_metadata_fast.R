# Fast metadata generation - only checks file system
library(jsonlite)
BASE <- "C:/7.22_GEO_IBD"
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本|GPL|new|搭建", dirs)]

metadata <- list()
dataset_types <- list(
  GSE87648="Methylation", GSE87640="Methylation", GSE112611="Methylation",
  GSE191297="Methylation", GSE32148="Methylation", GSE32149="Methylation",
  GSE81961="Methylation", GSE155302="miRNA", GSE169569="miRNA",
  GSE169570="miRNA", GSE237994="miRNA",
  GSE125527="scRNA", GSE134809="scRNA", GSE163314="scRNA",
  GSE189185="scRNA", GSE250488="scRNA", GSE250498="scRNA",
  GSE261334="scRNA", GSE284677="scRNA", GSE298194="scRNA",
  GSE330122="scRNA", GSE319270="VDJ", GSE90102="SNP",
  GSE79094="SNP"
)

for(d in dirs) {
  gse_id <- basename(d)
  dt <- dataset_types[[gse_id]]
  if(is.null(dt)) dt <- "Transcriptome"

  is_methylation <- dt == "Methylation"
  is_scrna <- dt == "scRNA"
  is_mirna <- dt == "miRNA"

  si_files <- list.files(d, pattern="sample_info", ignore.case=TRUE)
  has_sample_info <- length(si_files) > 0

  expr_files <- list.files(d, pattern="expression", ignore.case=TRUE)
  has_expression <- length(expr_files) > 0

  gs_expr <- grep("genesymbol", expr_files, value=TRUE, ignore.case=TRUE)
  if(length(gs_expr) > 0) expr_files <- gs_expr

  has_genesymbol_expr <- length(gs_expr) > 0
  has_deg <- dir.exists(file.path(d, "DEG_results")) && length(list.files(file.path(d, "DEG_results"))) > 0
  has_plots <- dir.exists(file.path(d, "DEG_plots")) && length(list.files(file.path(d, "DEG_plots"))) > 0

  sample_file <- if(length(si_files)>0) si_files[1] else ""
  expr_file <- if(length(expr_files)>0) expr_files[1] else ""

  sample_rows <- 0
  if(sample_file != "") {
    f <- file.path(d, sample_file)
    if(grepl("\\.csv$", sample_file)) {
      sample_rows <- as.integer(system(sprintf("findstr /R /N \"^\" \"%s\" | find /C /V \"\"", f), intern=TRUE, ignore.stderr=TRUE))
    } else {
      sample_rows <- as.integer(system(sprintf("python3 -c \"import openpyxl; wb=openpyxl.load_workbook('%s',read_only=True); print(wb.active.max_row-1)\"", f), intern=TRUE, ignore.stderr=TRUE))
    }
    if(is.na(sample_rows) || length(sample_rows)==0) sample_rows <- 0
  }

  expr_rows <- 0; expr_cols <- 0; expr_size <- 0
  if(expr_file != "") {
    expr_size <- file.info(file.path(d, expr_file))$size
  }

  deg_count <- if(has_deg) length(list.files(file.path(d, "DEG_results"), pattern="\\.xlsx$")) else 0
  plot_count <- if(has_plots) length(list.files(file.path(d, "DEG_plots"), pattern="\\.png$")) else 0

  entry <- list(
    gse=gse_id, dataset_type=dt,
    is_methylation=is_methylation, is_scrna=is_scrna, is_mirna=is_mirna,
    has_sample_info=has_sample_info, has_expression=has_expression,
    has_deg=has_deg, has_genesymbol_expr=has_genesymbol_expr, has_plots=has_plots,
    sample_file=sample_file, expr_file=expr_file,
    sample_rows=sample_rows, expr_rows=expr_rows, expr_cols=expr_cols,
    deg_count=deg_count, plot_count=plot_count,
    sample_size_bytes=if(sample_file!="") file.info(file.path(d,sample_file))$size else 0,
    expr_size_bytes=expr_size,
    geo_url=paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", gse_id)
  )
  metadata[[length(metadata)+1]] <- entry
  cat(sprintf("  %s: %s\n", gse_id, dt))
}

write_json(metadata, file.path(BASE, "搭建在线平台", "metadata_index.json"), pretty=TRUE, auto_unbox=TRUE)
cat(sprintf("\nDone! %d datasets\n", length(metadata)))