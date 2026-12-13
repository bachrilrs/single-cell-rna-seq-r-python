#!/usr/bin/env Rscript
set.seed(42)

# Curated executable analysis extracted from the academic PBMC3K practical.
dossier_fig <- "results/figures"
dir.create(dossier_fig, showWarnings = FALSE)
sauver <- function(plot, nom, width = 8, height = 6) {
  chemin <- file.path(dossier_fig, paste0(nom, ".png"))
  ggsave(chemin, plot = plot, width = width , height = height, dpi = 120)
  cat("  -> figure sauvegardée :", chemin, "\n")
}
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratData)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})
if (!"pbmc3k" %in% InstalledData()$Dataset) InstallData("pbmc3k")
pbmc <- LoadData("pbmc3k")
pbmc <- UpdateSeuratObject(pbmc)   # bring an older object up to Seurat v5
pbmc
dim(pbmc)                 # genes x cells
head(pbmc[[]])            # per-cell metadata (nCount_RNA, nFeature_RNA, ...)
Layers(pbmc)              # "counts" = raw UMIs
counts <- LayerData(pbmc, assay = "RNA", layer = "counts")
class(counts)             # a sparse matrix: only non-zero values are stored
counts[c("CD3E", "MS4A1", "LYZ", "PPBP"), 1:8]
n_total <- prod(as.numeric(dim(counts)))
n_non_zeros <- Matrix::nnzero(counts)
frac_zero <- 1 - ( n_non_zeros / n_total )
cat("Non-zero entries:", n_non_zeros, "out of", n_total, "\n")
cat("Fraction of zeros:", round(100 * frac_zero, 2), "%\n")
format(object.size(counts), units = "MB")               # sparse
format(object.size(as.matrix(counts)), units = "MB") # dense
cat("Q1 -", ncol(pbmc), "cellules,", nrow(pbmc), "gènes,",
    round(100 * frac_zero, 1), "% de zéros\n")
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
summary(pbmc$percent.mt)
p_vlcn <- VlnPlot(pbmc,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        ncol = 3,pt.size = 0.1)
sauver(p_vlcn ,'01_qc_violin', width = 12, height = 5 )
qc <- pbmc[[]]
p1 <- ggplot(qc, aes(nCount_RNA))   + geom_density(fill = "grey80") + scale_x_log10() + theme_classic()
p2 <- ggplot(qc, aes(nFeature_RNA)) + geom_density(fill = "grey80") + scale_x_log10() + theme_classic()
p3 <- ggplot(qc, aes(percent.mt))   + geom_density(fill = "grey80") + theme_classic()
p <- p1 | p2 | p3
sauver(p ,'qc', width = 12, height = 5 )
s1 <- FeatureScatter(pbmc, "nCount_RNA", "percent.mt") + NoLegend()
s2 <- FeatureScatter(pbmc, "nCount_RNA", "nFeature_RNA") + NoLegend()
feature_scatter_fig = s1 | s2
sauver(feature_scatter_fig, 'feature_scatter_fig', width = 12, height = 5 )
qc_joint_ggplot = ggplot(qc, aes(nCount_RNA, nFeature_RNA, colour = percent.mt)) +
  geom_point(size = 0.6) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_gradient(low = "grey85", high = "black") +
  theme_classic()
print(qc_joint_ggplot)   # affiche la figure (print() nécessaire avec source())
ggsave("results/figures/qc_joint_before_QC.png", plot = qc_joint_ggplot ,
       width = 7, height = 5, dpi = 300)
is_outlier <- function(x, nmads = 3, log = TRUE, type = c("both", "lower", "higher")) {
  type <- match.arg(type)
  if (log) x <- log1p(x)
  med <- median(x); dev <- mad(x)
  low  <- x < med - nmads * dev
  high <- x > med + nmads * dev
  switch(type, both = low | high, lower = low, higher = high)
}
qc$out_counts   <- is_outlier(qc$nCount_RNA,   nmads = 3)
qc$out_features <- is_outlier(qc$nFeature_RNA, nmads = 3)
qc$out_mt       <- is_outlier(qc$percent.mt,   nmads = 3, log = FALSE, type = "higher")
colSums(qc[, c("out_counts", "out_features", "out_mt")])
mt <- pbmc$percent.mt
median(mt) + 3 * mad(mt)        # seuil "data-driven"
sum(mt >= 5 & mt < 10)
min_features <- 200    # en dessous : gouttes vides / cellules cassées
max_features <- 2500   # au-dessus : doublets probables
max_mt       <- 10      # au-dessus : cellules abîmées (PBMC : souvent < 5-10 %)
n_before <- ncol(pbmc)
c(low_features  = sum(pbmc$nFeature_RNA <= min_features),
  high_features = sum(pbmc$nFeature_RNA >= max_features),
  high_mt       = sum(pbmc$percent.mt   >= max_mt))
pbmc <- subset(pbmc, subset = nFeature_RNA > min_features &
                               nFeature_RNA < max_features &
                               percent.mt   < max_mt)
n_after   <- ncol(pbmc)
n_removed <- n_before - n_after
cat("Cells before QC:", n_before, "\n")
cat("Cells after QC: ", n_after, "\n")
cat("Removed:        ", n_removed, "(", round(100 * n_removed / n_before, 1), "% )\n")
fig_filtered = ggplot(pbmc[[]], aes(nCount_RNA, nFeature_RNA, colour = percent.mt)) +
  geom_point(size = 0.6) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_gradient(low = "grey85", high = "black") +
  theme_classic() + ggtitle("After QC")
print(fig_filtered)
sauver(fig_filtered, 'fig_filtered', width = 12, height = 5 )
cat('filtres choisis min_features', min_features,
'max_features', max_features,
'max_mt', max_mt,'\n')
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 1e4)
Layers(pbmc)     # a new "data" layer now holds normalized values
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(pbmc), 10)
top10
LabelPoints(plot = VariableFeaturePlot(pbmc), points = top10, repel = TRUE)
print(top10[1:3])
pbmc <- ScaleData(pbmc)
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc), npcs = 50, verbose = FALSE)
print(pbmc[["pca"]], dims = 1:3, nfeatures = 6)
p_loadings <- VizDimLoadings(pbmc, dims = 1:2, reduction = "pca")
print(p_loadings)
ggsave("results/figures/pca_loadings_PC1_PC2.png", plot = p_loadings,
       width = 8, height = 4, dpi = 300)
p_pca <- DimPlot(pbmc, reduction = "pca") + NoLegend()
print(p_pca)
ggsave("results/figures/pca_PC1_PC2.png", plot = p_pca,
       width = 6, height = 4.5, dpi = 300)
DimHeatmap(pbmc, dims = 1:9, cells = 500, balanced = TRUE)
png("results/figures/pca_heatmap_PC1-9.png", width = 9, height = 8, units = "in", res = 300)
DimHeatmap(pbmc, dims = 1:9, cells = 500, balanced = TRUE)
dev.off()
p_elbow <- ElbowPlot(pbmc, ndims = 50)
print(p_elbow)
ggsave("results/figures/elbow_plot.png", plot = p_elbow,
       width = 6, height = 4, dpi = 300)
pc_sd    <- Stdev(pbmc, reduction = "pca")
pc_var   <- pc_sd^2
var_expl <- pc_var / sum(pc_var)        # fraction par PC (parmi les 50 PC)
cum_expl <- cumsum(var_expl)
round(100 * head(var_expl, 10), 2)        # % expliqué par PC 1 à 10
round(100 * cum_expl[c(10, 20, 30)], 1)   # % cumulé pour 10, 20, 30 PC
var_df <- data.frame(PC = seq_along(var_expl), each = var_expl, cumulative = cum_expl)
p_var = ggplot(var_df, aes(PC)) +
  geom_col(aes(y = each), fill = "grey70") +
  geom_line(aes(y = cumulative), colour = "#0E6F73") +
  geom_point(aes(y = cumulative), colour = "#0E6F73", size = 1) +
  geom_vline(xintercept = c(10, 20, 30), linetype = "dashed", colour = "grey40") +
  labs(y = "Fraction of variance (among 50 PCs)") +
  theme_classic()
sauver(p_var, "12_pca_variance_explained", width = 7, height = 4.5)
pbmc <- CellCycleScoring(pbmc,
                         s.features   = cc.genes.updated.2019$s.genes,
                         g2m.features = cc.genes.updated.2019$g2m.genes)
table(pbmc$Phase)
dimplot <- DimPlot(pbmc, reduction = "pca", group.by = "Phase")
print(dimplot)
sauver(DimPlot(pbmc, reduction = "pca", group.by = "Phase"),
       "13_pca_cell_cycle", width = 7, height = 5)
sauver(DimHeatmap(pbmc, dims = 10:18, cells = 500, balanced = TRUE),
            "10b_pca_heatmap_PC10-18", width = 9, height = 10)
cat("Q5 - variance cumulée des 10 premiers PC :", round(100 * cum_expl[10], 1), "%\n")
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.5, cluster.name = "clusters_pc10_res0.5")
table(pbmc$clusters_pc10_res0.5)
pbmc <- RunUMAP(pbmc, dims = 1:10)
DimPlot(pbmc, reduction = "umap", group.by = "clusters_pc10_res0.5", label = TRUE) + NoLegend()
print(table(pbmc$clusters_pc10_res0.5))
pbmc <- RunUMAP(pbmc, dims = 1:10)
sauver(DimPlot(pbmc, reduction = "umap", group.by = "clusters_pc10_res0.5", label = TRUE) + NoLegend(),
       "14_umap_clusters_pc10_res0.5", width = 6, height = 5)
feature_plot <- FeaturePlot(pbmc, features = c("CD3E", "MS4A1", "CD14", "FCGR3A", "GNLY", "PPBP"), ncol = 3)
print(feature_plot)
sauver(feature_plot,
       "15_umap_marker_genes", width = 12, height = 8)
pbmc <- FindClusters(pbmc, resolution = 1.0, cluster.name = "clusters_pc10_res1")
print(table(res0.5 = pbmc$clusters_pc10_res0.5, res1 = pbmc$clusters_pc10_res1))
pbmc <- FindNeighbors(pbmc, dims = 1:30)
pbmc <- FindClusters(pbmc, resolution = 0.5, cluster.name = "clusters_pc30_res0.5")
print(table(pc10 = pbmc$clusters_pc10_res0.5, pc30 = pbmc$clusters_pc30_res0.5))
n_clusters <- sapply(pbmc[[c("clusters_pc10_res0.5", "clusters_pc10_res1",
                             "clusters_pc30_res0.5")]],
                     function(x) length(unique(x)))
print(n_clusters)
pbmc <- FindNeighbors(pbmc, dims = 1:10)
Idents(pbmc) <- "clusters_pc10_res0.5"
DimPlot(pbmc, group.by = c("clusters_pc10_res0.5", "clusters_pc10_res1", "clusters_pc30_res0.5"),
        label = TRUE) & NoLegend()
sauver(
DimPlot(pbmc, group.by = c("clusters_pc10_res0.5", "clusters_pc10_res1", "clusters_pc30_res0.5"),
        label = TRUE) & NoLegend()
       ,"14_umap_clusters_pc10_res0.5", width = 6, height = 5)
if ("seurat_annotations" %in% colnames(pbmc[[]])) {
  print(table(cluster = pbmc$clusters_pc10_res0.5, annotation = pbmc$seurat_annotations))
  DimPlot(pbmc, group.by = "clusters_pc10_res0.5", label = TRUE) + NoLegend() |
    DimPlot(pbmc, group.by = "seurat_annotations", label = TRUE, repel = TRUE) + NoLegend()
}
cat("Q6 - nombre de clusters :\n")
print(n_clusters)   # Number of clusters in the robustness comparison.
if ("seurat_annotations" %in% colnames(pbmc[[]])) {
  tab <- table(cluster = pbmc$clusters_pc10_res0.5,
               annotation = pbmc$seurat_annotations)
  correspondance <- data.frame(
    cluster    = rownames(tab),
    type       = colnames(tab)[apply(tab, 1, which.max)],
    pct_majo   = round(100 * apply(tab, 1, max) / rowSums(tab), 1),
    n_cellules = as.vector(rowSums(tab))
  )
  print(correspondance)
}
saveRDS(pbmc, file = "pbmc_day1.rds")
print(n_after)
sessionInfo()
