library(readxl);library(writexl);library(dplyr)
f <- "C:/7.22_GEO_IBD/GSE122618/GSE122618_JManyeDE_report.xlsx"
sheets <- excel_sheets(f)
cat("Sheets:", sheets, "\n")
for(s in sheets) {
  d <- read_excel(f, sheet=s)
  cat(sprintf("  %s: %d x %d\n", s, nrow(d), ncol(d)))
  fn <- paste0("C:/7.22_GEO_IBD/GSE122618/GSE122618_", s, ".xlsx")
  write_xlsx(d, fn)
  cat(sprintf("    -> Saved\n"))
}
cat("Done\n")