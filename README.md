# Single-Cell RNA-seq Analysis in Python and R

Master's-level coursework analyses of public PBMC3K and IFNB single-cell RNA-seq data: a Scanpy workflow in Python, a Seurat PBMC3K workflow, and a separate Seurat IFNB workflow. These analyses have distinct datasets, objectives and parameters; they are not claimed to be exact replications of one another.

## Scientific objective

Explore quality control, normalization, dimensionality reduction, graph-based clustering, visualization and marker-based interpretation of PBMC3K peripheral blood mononuclear cells.

## Workflows

| Workflow | Methods | Entry point |
|---|---|---|
| Python / Scanpy | QC, normalization, highly variable genes, PCA, neighborhood graph, Leiden clustering, UMAP, Wilcoxon marker ranking, reference-label comparison and exploratory clustering evaluation | [`python/notebooks/pbmc3k_analysis.ipynb`](python/notebooks/pbmc3k_analysis.ipynb) |
| R / Seurat / PBMC3K | QC, LogNormalize, variable-feature selection, scaling, PCA, graph construction, clustering and UMAP | [`r/scripts/pbmc3k_analysis.R`](r/scripts/pbmc3k_analysis.R) |
| R / Seurat / IFNB | CCA and Harmony integration, cluster annotation, marker analysis and donor-aware pseudobulk differential expression | [`r/scripts/ifnb_analysis.R`](r/scripts/ifnb_analysis.R) |

## Data

No raw or processed dataset objects are committed. The Python loader retrieves PBMC3K through Scanpy; the R workflows retrieve PBMC3K and IFNB through SeuratData. IFNB donor assignments are fetched from the original authors' public repository at a pinned commit and verified by SHA-256. See the [Python data notes](python/data/README.md) and [R data notes](r/data/README.md) for sources and reuse notes.

## Installation and use

The Python and R environments are independent. Install and run each workflow from its own directory.

### Python

Requirements: Python 3.13 and `uv`.

```bash
cd python
bash scripts/setup.sh
bash scripts/download_data.sh
bash scripts/run.sh
# Run IFNB separately; this integration and pseudobulk workflow can take longer.
bash scripts/run_ifnb.sh
```

### R

Requirements: R 4.4 or newer and `Rscript`.

```bash
cd r
bash scripts/setup.sh
bash scripts/download_data.sh
bash scripts/run.sh
```

## Selected figures

### Scanpy

![PBMC3K quality-control distributions](python/results/figures/01_qc_violin.png)

![Scanpy UMAP cell-type annotation](python/results/figures/20_umap_annotation.png)

![Scanpy marker-gene dot plot](python/results/figures/19_dotplot_marqueurs.png)

### Seurat

![Seurat PBMC3K quality control](r/results/figures/pbmc3k_qc.png)

![Seurat PBMC3K UMAP clusters](r/results/figures/pbmc3k_umap_clusters.png)

### Seurat / IFNB

![IFNB cell-type annotation compared with published labels](r/results/figures/ifnb/04_umap_my_annotation_vs_published.png)

![IFNB donor-aware pseudobulk differential expression in CD14 monocytes](r/results/figures/ifnb/05_volcano_cd14_mono_pseudobulk.png)

![IFNB annotated integrated UMAP](r/results/figures/ifnb/07_rendu_umap_annotated.png)

## Recorded results and limitations

The saved Scanpy notebook outputs report 2,700 input cells, 2,638 cells after quality-control filtering and 2,000 highly variable genes. The rendered IFNB coursework report records 95.7% agreement between the manual cluster annotation and the dataset's reference labels, and 792 pseudobulk differentially expressed genes in CD14 monocytes using adjusted p-value < 0.05 and |log2 fold change| > 1. These are historical coursework outputs, not results regenerated in this repository copy. Cluster labels are exploratory and do not constitute independent biological validation. The selected figures are retained from the original analyses.

The two tools have distinct defaults, parameters and results. The repository does not present them as a benchmark or claim that their cluster assignments are identical. R package versions are not pinned. The IFNB donor assignment source repository declares no license, so its files are downloaded locally and are not redistributed.

## Academic context and contribution

This is Master's-level academic coursework. The analysis code is my own work; course handouts and rendered teaching materials are excluded. It is not professional experience or a claim of independent biological discovery.

## Reproducibility status

Python dependencies are pinned in `python/uv.lock`. R packages are installed by `r/scripts/install_packages.R` and are not pinned with `renv`. The candidate confirms the original installations and smoke tests succeeded. The workflows were not re-executed in this staging copy; saved notebook outputs and figures are retained as generated in the original analyses.
