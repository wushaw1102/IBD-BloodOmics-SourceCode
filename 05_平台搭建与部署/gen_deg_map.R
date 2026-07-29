library(jsonlite)
BASE <- "C:/7.22_GEO_IBD"
dirs <- list.dirs(BASE, recursive=FALSE)
dirs <- dirs[!grepl("脚本|GPL|new|搭建", dirs)]
deg_mapping <- list()
for(d in dirs) {
  gse_id <- basename(d)
  deg_dir <- file.path(d, "DEG_results")
  if(!dir.exists(deg_dir)) next
  deg_files <- list.files(deg_dir, pattern="\\.xlsx$")
  if(length(deg_files) == 0) next
  comparisons <- list()
  for(f in deg_files) {
    comp <- gsub(paste0("^", gse_id, "_|_DEG\\.xlsx$"), "", f)
    comp <- gsub("\\.xlsx$", "", comp)
    comparisons[[length(comparisons)+1]] <- comp
  }
  if(length(comparisons) > 0) deg_mapping[[gse_id]] <- comparisons
}
write_json(deg_mapping, file.path(BASE, "搭建在线平台", "deg_comparison_mapping.json"), pretty=TRUE, auto_unbox=TRUE)
cat(sprintf("Done! %d datasets\n", length(deg_mapping)))