if (getRversion() < "4.4.0") {
  stop("R 4.4 or newer is required for this Seurat v5 workflow.")
}

cran_packages <- c("Seurat", "ggplot2", "patchwork", "dplyr", "remotes", "harmony", "BiocManager")
missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}
if (!requireNamespace("SeuratData", quietly = TRUE)) {
  remotes::install_github("satijalab/seurat-data")
}
bioc_packages <- c("DESeq2", "metap")
missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) {
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
}
invisible(lapply(c("Seurat", "SeuratData", "ggplot2", "patchwork", "dplyr", "harmony", "DESeq2", "metap"),
                 function(pkg) packageVersion(pkg)))
