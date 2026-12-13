# IFNB-stimulated PBMC single-cell RNA-seq analysis
# Master's-level Bioinformatics coursework. The script retains the selected
# analysis workflow and excludes course prompts and handout text.
# Run from the repository's r/ directory after scripts/download_data.sh.

set.seed(42)
options(future.globals.maxSize = 4 * 1024^3)

library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)

dossier_fig <- file.path("results", "figures", "ifnb")
dir.create(dossier_fig, recursive = TRUE, showWarnings = FALSE)

if (!"ifnb" %in% InstalledData()$Dataset) InstallData("ifnb")
ifnb <- LoadData("ifnb")
ifnb <- UpdateSeuratObject(ifnb)

table(ifnb$stim)
ifnb[["percent.mt"]] <- PercentageFeatureSet(ifnb, pattern = "^MT-")
VlnPlot(ifnb, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        group.by = "stim", pt.size = 0, ncol = 3)

ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$stim)
Layers(ifnb)

run_pipeline <- function(data,
                         n_pcs = 30,
                         resolution = 0.8,
                         n_hvg = 2000,
                         save_fig = TRUE,
                         dossier = dossier_fig) {

    tag <- paste0("pc", n_pcs, "_res", resolution)
    cat("=== Pipeline :", tag, "===\n")
    dir.create(dossier, recursive = TRUE, showWarnings = FALSE)

    # 1. Prepare the Seurat object
    obj <- UpdateSeuratObject(data)

    # 2. Calculate quality-control metrics
    obj[["percent.mt"]] <- PercentageFeatureSet(
                                                obj, pattern = "^MT-"
    )

    # The source IFNB object is already quality-filtered by its authors.

    # 3. Normalize and select variable genes
    obj <- NormalizeData(obj, verbose = FALSE)

    obj <- FindVariableFeatures(
                                obj,
                                selection.method = "vst",
                                nfeatures = n_hvg,
                                verbose = FALSE
    )

    # 4. Scale and run PCA
    obj <- ScaleData(obj, verbose = FALSE)
    obj <- RunPCA(obj, npcs = max(50, n_pcs), verbose = FALSE)

    # 5. Cluster without integration
    obj <- FindNeighbors(
                         obj,
                         reduction = "pca",
                         dims = 1:n_pcs,
                         verbose = FALSE
    )

    obj <- FindClusters(
                        obj,
                        resolution = resolution,
                        cluster.name = "unintegrated_clusters",
                        verbose = FALSE
    )

    # 6. Visualize the unintegrated embedding
    obj <- RunUMAP(
                   obj,
                   reduction = "pca",
                   dims = 1:n_pcs,
                   reduction.name = "umap.unintegrated",
                   verbose = FALSE
    )

    # 7. Save the exploratory cluster plot
    p_umap <- DimPlot(
                      obj,
                      reduction = "umap.unintegrated",
                      group.by = "unintegrated_clusters",
                      label = TRUE
                      ) + NoLegend() + ggtitle(tag)

    print(p_umap)

    if (save_fig) {
        ggsave(
               file.path(dossier, paste0("pipeline_umap_", tag, ".png")),
               plot = p_umap,
               width = 6,
               height = 5,
               dpi = 150
        )
    }

    invisible(obj)
}

ifnb <- run_pipeline(data=ifnb)

p_unint <- DimPlot(ifnb, reduction = "umap.unintegrated", group.by = c("stim", "unintegrated_clusters"),
        label = TRUE) & NoLegend()
print(p_unint)

mixing_score <- function(clusters, condition, level = "STIM") {
    global <- mean(condition == level)
    per_cluster <- tapply(condition == level, clusters, mean)
    sizes <- table(clusters)[names(per_cluster)]
    sum(abs(per_cluster - global) * sizes) / sum(sizes)   # weighted by cluster size
}
mixing_score(ifnb$unintegrated_clusters, ifnb$stim)
round(prop.table(table(ifnb$unintegrated_clusters, ifnb$stim), 1), 2)

print(p_unint)

prop_stim <- prop.table(table(ifnb$unintegrated_clusters, ifnb$stim), 1)[, "STIM"]
polarises <- names(prop_stim)[prop_stim > 0.8 | prop_stim < 0.2]
polarises

ifnb <- IntegrateLayers(object = ifnb, method = CCAIntegration,
                        orig.reduction = "pca", new.reduction = "integrated.cca",
                        verbose = FALSE)
ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:30)
ifnb <- FindClusters(ifnb, resolution = 1, cluster.name = "cca_clusters")
ifnb <- RunUMAP(ifnb, reduction = "integrated.cca", dims = 1:30, reduction.name = "umap.cca")

DimPlot(ifnb, reduction = "umap.cca", group.by = c("stim", "cca_clusters"), label = TRUE) & NoLegend()

ifnb <- IntegrateLayers(
                        object = ifnb,
                        method = HarmonyIntegration,
                        orig.reduction = "pca",
                        new.reduction = "harmony",
                        verbose = FALSE
)

# Build a graph from the Harmony embedding.
ifnb <- FindNeighbors(
                      ifnb,
                      reduction = "harmony",
                      dims = 1:30
)

# Clustering à résolution 1
ifnb <- FindClusters(
                     ifnb,
                     resolution = 1,
                     cluster.name = "harmony_clusters"
)

# UMAP basé sur Harmony
ifnb <- RunUMAP(
                ifnb,
                reduction = "harmony",
                dims = 1:30,
                reduction.name = "umap.harmony"
)

mix <- c(unintegrated = mixing_score(ifnb$unintegrated_clusters, ifnb$stim),
         CCA          = mixing_score(ifnb$cca_clusters,          ifnb$stim),
         Harmony      = mixing_score(ifnb$harmony_clusters,      ifnb$stim))
round(mix, 2)

(DimPlot(ifnb, reduction = "umap.unintegrated", group.by = "stim") + ggtitle("Unintegrated")) |
    (DimPlot(ifnb, reduction = "umap.cca",          group.by = "stim") + ggtitle("CCA")) |
    (DimPlot(ifnb, reduction = "umap.harmony",      group.by = "stim") + ggtitle("Harmony"))

purete <- function(clusters) {
    tab <- table(clusters, ifnb$seurat_annotations)
    par_cluster <- apply(tab, 1, max) / rowSums(tab)
    c(globale = round(100 * sum(apply(tab, 1, max)) / sum(tab), 1),
      minimale = round(100 * min(par_cluster), 1))
}
pur <- rbind(CCA = purete(ifnb$cca_clusters), Harmony = purete(ifnb$harmony_clusters))
pur

((DimPlot(ifnb, reduction = "umap.cca",     group.by = "stim") + ggtitle("CCA — condition")) |
 (DimPlot(ifnb, reduction = "umap.harmony", group.by = "stim") + ggtitle("Harmony — condition"))) /
((DimPlot(ifnb, reduction = "umap.cca",     group.by = "seurat_annotations", label = TRUE, repel = TRUE) +
      NoLegend() + ggtitle("CCA — types publiés")) |
 (DimPlot(ifnb, reduction = "umap.harmony", group.by = "seurat_annotations", label = TRUE, repel = TRUE) +
      NoLegend() + ggtitle("Harmony — types publiés")))

ifnb <- JoinLayers(ifnb)
Idents(ifnb) <- "cca_clusters"

canonical <- c("CD3D", "IL7R", "CCR7", "CD8A",     # T cells
               "GNLY", "NKG7",                     # NK
               "MS4A1", "CD79A",                   # B cells
               "CD14", "LYZ", "FCGR3A", "MS4A7",   # monocytes
               "FCER1A", "IL3RA",                  # DC / pDC
               "PPBP", "HBB")                      # platelets / erythrocytes
p_dot <- DotPlot(ifnb, features = canonical) + RotatedAxis()
print(p_dot)

dir.create(dossier_fig, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(dossier_fig, "dotplot_canonical_markers_cca.png"), plot = p_dot,
       width = 12, height = 7, dpi = 300, bg = "white")

ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])
cd14_moy     <- tapply(FetchData(ifnb, vars = "CD14")[, 1], Idents(ifnb), mean)
cd14_cluster <- names(which.max(cd14_moy))
cat("Cluster CD14 Mono :", cd14_cluster, "\n")
cons_mono <- FindConservedMarkers(ifnb, ident.1 = cd14_cluster, grouping.var = "stim",
                                  verbose = FALSE)
head(cons_mono, 10)

Idents(ifnb) <- "cca_clusters"

new_ids <- c("0"  = "CD14 Mono",    "1"  = "CD4 Naive T", "2"  = "CD4 Memory T",
             "3"  = "CD14 Mono",    "4"  = "CD14 Mono",   "5"  = "CD16 Mono",
             "6"  = "B",            "7"  = "CD8 T",       "8"  = "CD4 Naive T",
             "9"  = "NK",           "10" = "T activated", "11" = "DC",
             "12" = "B Activated",  "13" = "Mk",          "14" = "pDC",
             "15" = "Mk",           "16" = "Eryth",       "17" = "pDC",
             "18" = "Eryth")

ifnb <- RenameIdents(ifnb, new_ids)
ifnb$my_annotation <- Idents(ifnb)
table(ifnb$my_annotation, ifnb$stim)

round(prop.table(table(mine = ifnb$my_annotation, published = ifnb$seurat_annotations), 1), 2)

p_annot <- DimPlot(ifnb, reduction = "umap.cca", group.by = "my_annotation", label = TRUE, repel = TRUE) + NoLegend() |
    DimPlot(ifnb, reduction = "umap.cca", group.by = "seurat_annotations", label = TRUE, repel = TRUE) + NoLegend()
print(p_annot)
ggsave(file.path(dossier_fig, "04_umap_my_annotation_vs_published.png"), plot = p_annot,
       width = 13, height = 5.5, dpi = 150, bg = "white")
accord_global <- round(100 * mean(as.character(ifnb$my_annotation) ==
                                  as.character(ifnb$seurat_annotations)), 1)
accord_type <- tapply(as.character(ifnb$my_annotation) == as.character(ifnb$seurat_annotations),
                      ifnb$seurat_annotations, mean)
accord_type <- sort(round(100 * accord_type, 1))
accord_global
accord_type

p_dot / p_annot

marqueurs_mono_connus <- c("CD14", "LYZ", "S100A8", "S100A9", "S100A12", "FCN1", "CST3",
                           "VCAN", "CTSS", "TYROBP", "FCER1G", "LGALS2")
top_cons <- head(rownames(cons_mono), 10)
top_cons
intersect(top_cons, marqueurs_mono_connus)

FeaturePlot(ifnb, features = c("ISG15", "IFIT1", "IFI6"), reduction = "umap.cca",
            split.by = "stim", max.cutoff = 3)

isg <- c("ISG15", "IFIT1", "IFIT3", "IFI6", "MX1", "OAS1", "IFITM3")
ifnb <- AddModuleScore(ifnb, features = list(isg), name = "ISG_score")
VlnPlot(ifnb, features = "ISG_score1", group.by = "seurat_annotations", split.by = "stim", pt.size = 0) +
    RotatedAxis()

read_donors <- function(f) {
    local <- file.path("data", "raw", "ifnb", f)
    if (!file.exists(local)) {
        stop("Missing donor assignment file: ", local, ". Run bash scripts/download_data.sh first.")
    }
    read.table(local, header = TRUE, stringsAsFactors = FALSE)
}
ctrl_ids <- read_donors("ye1.ctrl.8.10.sm.best")
stim_ids <- read_donors("ye2.stim.8.10.sm.best")
info <- rbind(ctrl_ids, stim_ids)
info$BARCODE <- gsub(pattern = "\\-", replacement = "\\.", info$BARCODE)   # match Seurat cell names
info <- info[grep(pattern = "SNG", x = info$BEST), ]                       # keep confident singlets
info <- info[!duplicated(info$BARCODE) & !duplicated(info$BARCODE, fromLast = TRUE), ]
rownames(info) <- info$BARCODE
info <- info[, "BEST", drop = FALSE]
names(info) <- "donor_id"

ifnb <- AddMetaData(ifnb, metadata = info)
ifnb$donor_id[is.na(ifnb$donor_id)] <- "unknown"
ifnb <- subset(ifnb, subset = donor_id != "unknown")
table(ifnb$donor_id, ifnb$stim)

pseudo <- AggregateExpression(ifnb, assays = "RNA", return.seurat = TRUE,
                              group.by = c("stim", "donor_id", "seurat_annotations"))
pseudo$celltype.stim <- paste(pseudo$seurat_annotations, pseudo$stim, sep = "_")
Idents(pseudo) <- "celltype.stim"
pseudo
head(pseudo[[]])

bulk_mono <- FindMarkers(pseudo, ident.1 = "CD14 Mono_STIM", ident.2 = "CD14 Mono_CTRL",
                         test.use = "DESeq2")
head(bulk_mono, 15)

bulk_mono$gene <- rownames(bulk_mono)
bulk_mono$significant <- bulk_mono$p_val_adj < 0.05 & abs(bulk_mono$avg_log2FC) > 1
p_volcano <- ggplot(bulk_mono, aes(avg_log2FC, -log10(p_val_adj), colour = significant)) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    geom_point(size = 0.8) +
    geom_text(data = head(bulk_mono[order(bulk_mono$p_val_adj), ], 12),
              aes(label = gene), size = 3, vjust = -0.6, colour = "black") +
    scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#A4471A")) +
    labs(title = "CD14 monocytes: STIM vs CTRL (pseudobulk, DESeq2)",
         x = "log2 fold change", y = "-log10 adjusted p-value") +
    theme_classic()
print(p_volcano)

ifnb$celltype.stim <- paste(ifnb$seurat_annotations, ifnb$stim, sep = "_")
Idents(ifnb) <- "celltype.stim"

cell_mono <- FindMarkers(ifnb, ident.1 = "CD14 Mono_STIM", ident.2 = "CD14 Mono_CTRL",
                         verbose = FALSE)   # Default Wilcoxon test.

de_cell <- rownames(cell_mono)[!is.na(cell_mono$p_val_adj) & cell_mono$p_val_adj < 0.05]
de_bulk <- rownames(bulk_mono)[!is.na(bulk_mono$p_val_adj) & bulk_mono$p_val_adj < 0.05]
de_shared <- intersect(de_cell, de_bulk)

de_compare <- c(cell_level = length(de_cell),
                pseudobulk = length(de_bulk),
                shared     = length(de_shared))
de_compare

# Fraction of pseudobulk-significant genes also found by the cell-level test.
round(100 * length(de_shared) / length(de_bulk), 1)

Idents(ifnb) <- "my_annotation"   # Restore the manual cell-type identities.

celltypes <- sort(unique(as.character(pseudo$seurat_annotations)))
n_de <- lapply(celltypes, function(ct) {
                   res <- tryCatch(
                                   FindMarkers(pseudo, ident.1 = paste0(ct, "_STIM"), ident.2 = paste0(ct, "_CTRL"),
                                               test.use = "DESeq2", verbose = FALSE),
                                   error = function(e) NULL)
                   data.frame(celltype = ct,
                              n_DE = if (is.null(res)) NA else sum(res$p_val_adj < 0.05 & abs(res$avg_log2FC) > 1, na.rm = TRUE))
         })
n_de <- bind_rows(n_de) |> arrange(desc(n_DE))
n_de

ggplot(n_de, aes(reorder(celltype, n_DE), n_DE)) +
    geom_col(fill = "#0E6F73") + coord_flip() +
    labs(x = NULL, y = "DE genes (adj. p < 0.05, |log2FC| > 1)") + theme_classic()

(ggplot(n_de, aes(reorder(celltype, n_DE), n_DE)) +
    geom_col(fill = "#0E6F73") + coord_flip() +
    labs(x = NULL, y = "DE genes (adj. p < 0.05, |log2FC| > 1)") + theme_classic()) |
  p_volcano

dir.create(file.path("data", "cache"), recursive = TRUE, showWarnings = FALSE)
saveRDS(ifnb, file = file.path("data", "cache", "ifnb_day2.rds"))

p_rendu <- DimPlot(ifnb, reduction = "umap.cca", group.by = "my_annotation",
                   label = TRUE, repel = TRUE) + NoLegend() +
    ggtitle("ifnb — CCA integration, my annotation")
print(p_rendu)
ggsave(file.path(dossier_fig, "07_rendu_umap_annotated.png"), plot = p_rendu,
       width = 7, height = 5.5, dpi = 300, bg = "white")

print(p_volcano)
ggsave(file.path(dossier_fig, "05_volcano_cd14_mono_pseudobulk.png"), plot = p_volcano,
       width = 7, height = 5.5, dpi = 150, bg = "white")

# The source practical's optional composition and SCTransform extensions are not
# part of this selected workflow.
