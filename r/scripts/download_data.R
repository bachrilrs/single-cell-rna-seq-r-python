dir.create("data/cache", recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("SeuratData", quietly = TRUE)) {
  stop("SeuratData is missing; run bash scripts/setup.sh first.")
}
if (!"pbmc3k" %in% SeuratData::InstalledData()$Dataset) {
  SeuratData::InstallData("pbmc3k")
}
pbmc <- SeuratData::LoadData("pbmc3k")
saveRDS(pbmc, "data/cache/pbmc3k.rds")
cat("PBMC3K cached at data/cache/pbmc3k.rds\n")
