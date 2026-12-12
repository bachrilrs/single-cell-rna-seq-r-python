# Single-Cell RNA-seq Analysis with Scanpy and Seurat

Coursework workflows for single-cell RNA-seq analysis in Python and R. The repository is organized to keep the PBMC3K workflows in Scanpy and Seurat separate, with the IFNB practical maintained as a distinct R analysis.

## Project scope

The Python notebook analyses the PBMC3K peripheral-blood mononuclear-cell dataset and explores whether quality control, dimensionality reduction, clustering and marker analysis recover interpretable cell populations. The R coursework contains a PBMC3K Seurat practical and a separate IFNB practical. These datasets and analyses are not interchangeable, and this repository does not treat the R and Python workflows as an exact replication.

This is an academic coursework portfolio project, not a claim of independent biological discovery.

## Workflows

### Python — Scanpy / PBMC3K

The notebook implements quality control, normalization, highly variable gene selection, PCA, neighbour graph construction, Leiden clustering, UMAP visualization, Wilcoxon marker testing and comparison with reference labels. It also explores silhouette scores and neighbourhood purity.

### R — Seurat / PBMC3K

The PBMC3K practical covers quality control, normalization, variable-feature selection, PCA, clustering and UMAP. The final reproducible entry point and package versions remain to be prepared.

### R — IFNB practical

The IFNB exercise is kept separate from PBMC3K. Its exact analysis steps, authorship and conclusions need review before any result is highlighted.

## Results currently supported by the Python notebook

- The notebook starts with 2,700 cells and 32,738 genes.
- After the recorded QC and filtering steps, 2,638 cells remain; the gene-detection filter retains 13,714 genes.
- The analysis selects 2,000 highly variable genes.
- The reference-label comparison reports no cells without an annotation.

These are dataset and notebook outputs, not performance or biological-impact claims. The R analyses have saved figures, but this draft does not state numerical R results because a consolidated result table has not been verified.

## Methods and tools

- **Python:** Scanpy, AnnData, NumPy, pandas, SciPy, scikit-learn, igraph, leidenalg, matplotlib and seaborn.
- **R:** Seurat, SeuratData, ggplot2, patchwork and dplyr are present in the coursework scripts. Package installation in a setup script is not treated as proof that every listed package was used in the final analysis.
- **Analysis:** cell-level quality control, normalization, variable-gene selection, PCA, graph-based clustering, UMAP, marker testing and reference-label comparison.

## Proposed repository layout

```text
.
├── README.md
├── python/
│   └── pbmc3k/
├── r/
│   ├── pbmc3k/
│   └── ifnb/
├── figures/
├── docs/
│   ├── data-provenance.md
│   └── methods-and-attribution.md
└── tests/
```

This layout is proposed; it does not describe a completed reorganization of the academic source files.

## Reproducibility plan

- Record the exact PBMC3K and IFNB data sources, versions and terms of use; do not redistribute source data unless permitted.
- Keep Python and R environments independent and pin tested package versions (`uv.lock` and `renv.lock`, respectively).
- Document random seeds and analysis parameters.
- Add small tests for QC helpers and input metadata, plus smoke checks for the analysis entry points.
- Regenerate only selected figures from a clean environment and document which outputs are expected.

## Attribution and permissions to confirm

- Confirm which notebook and R practical components are original work versus instructor-provided or group material.
- Add exact citations for the public PBMC3K and IFNB data and record applicable reuse terms.
- Confirm whether teaching scaffolding, rendered reports and figures may be redistributed.
- Add a license only after confirming the right to license all included original code and materials.

## Portfolio status

Academic coursework is complete. Public-release preparation is pending contribution review, documentation, environment pinning and dataset/teaching-material rights checks.
