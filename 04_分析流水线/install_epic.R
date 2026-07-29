options(timeout=600)
if(!require("IlluminaHumanMethylationEPICmanifest", quietly=TRUE)) {
  BiocManager::install("IlluminaHumanMethylationEPICmanifest", ask=FALSE, update=FALSE, quiet=TRUE)
}
cat("Installed:", require("IlluminaHumanMethylationEPICmanifest", quietly=TRUE), "\n")