if (!requireNamespace("SeuratData", quietly = TRUE)) {
  stop("SeuratData is missing; run bash scripts/setup.sh first.")
}
datasets <- c("pbmc3k", "ifnb")
installed <- SeuratData::InstalledData()$Dataset
for (dataset in datasets) {
  if (!dataset %in% installed) {
    message("Downloading SeuratData dataset: ", dataset)
    SeuratData::InstallData(dataset)
  } else {
    message("Dataset already installed: ", dataset)
  }
}
invisible(lapply(datasets, SeuratData::LoadData))
message("PBMC3K and IFNB datasets are installed and loadable.")
