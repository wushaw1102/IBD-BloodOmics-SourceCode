library(readxl)
library(jsonlite)

# Check GSE125527 tissue_assignment values
cat("=== GSE125527 tissue_assignment values ===\n")
df <- read_excel("C:/7.22_GEO_IBD/GSE125527/GSE125527_sample_info.xlsx")
print(table(df$tissue_assignment))
cat("\nFirst 10 rows:\n")
print(head(df[, c("cell_id","patient_assignment","tissue_assignment","disease_assignment","celltype")], 10))

# Check GSE250488 - has blood_RNA file
cat("\n=== GSE250488 files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE250488/"))

# Check GSE298194 files
cat("\n=== GSE298194 files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE298194/"))

# Check GSE330122 cell metadata more carefully
cat("\n=== GSE330122 disease/subtype values ===\n")
df2 <- read_excel("C:/7.22_GEO_IBD/GSE330122/GSE330122_cell_metadata.xlsx")
print(table(df2$disease))
print(table(df2$subtype))
cat("\nColumns:", paste(colnames(df2), collapse=", "), "\n")

# Check GSE319270 (VDJ) files
cat("\n=== GSE319270 (VDJ) files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE319270/"))

# Check GSE90102 (SNP) series matrix
cat("\n=== GSE90102 (SNP) files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE90102/"))

# Check GSE87640 methylation - already has cell_type=monocytes (blood)
cat("\n=== GSE87640 cell_type values ===\n")
df3 <- read.csv("C:/7.22_GEO_IBD/GSE87640/GSE87640_methylation_sample_info.csv")
print(table(df3$cell_type))
print(table(df3$simplified_diagnosis))

# Check GSE112611 methylation
cat("\n=== GSE112611 sample info ===\n")
df4 <- read.csv("C:/7.22_GEO_IBD/GSE112611/GSE112611_sample_info.csv")
cat("Columns:", paste(colnames(df4), collapse=", "), "\n")
print(head(df4, 5))
cat("\ndiagnosis values:\n")
print(table(df4$diagnosis))

# Check GSE87648 methylation - has expression_and_sample_info but seems to be just expression matrix
cat("\n=== GSE87648 files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE87648/"))

# Check GSE191297 methylation
cat("\n=== GSE191297 files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE191297/"))

# Check GSE32148 methylation
cat("\n=== GSE32148 files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE32148/"))

# Check GSE81961 methylation
cat("\n=== GSE81961 files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE81961/"))

# Check miRNA datasets
cat("\n=== GSE169569 (miRNA) diagnosis values ===\n")
df5 <- read_excel("C:/7.22_GEO_IBD/GSE169569/GSE169569_sample_info.xlsx")
cat("Columns:", paste(colnames(df5), collapse=", "), "\n")
print(table(df5$diagnosis))

cat("\n=== GSE169570 (miRNA) ===\n")
df6 <- read_excel("C:/7.22_GEO_IBD/GSE169570/GSE169570_sample_info.xlsx")
cat("Columns:", paste(colnames(df6), collapse=", "), "\n")
print(head(df6, 5))

cat("\n=== GSE237994 (miRNA) files ===\n")
print(list.files("C:/7.22_GEO_IBD/GSE237994/"))
