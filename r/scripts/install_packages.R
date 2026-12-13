required <- c("Seurat", "ggplot2", "patchwork", "dplyr", "remotes")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
if (!requireNamespace("SeuratData", quietly = TRUE)) {
  remotes::install_github("satijalab/seurat-data")
}
invisible(lapply(c("Seurat", "SeuratData", "ggplot2", "patchwork", "dplyr"),
                 function(pkg) packageVersion(pkg)))
