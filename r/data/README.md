# Data sources

No expression matrices or donor files are committed. `bash scripts/download_data.sh` installs the public `pbmc3k` and `ifnb` datasets through [SeuratData](https://github.com/satijalab/seurat-data), then retrieves the donor-assignment files required for the IFNB pseudobulk workflow.

The IFNB dataset represents interferon-β-stimulated and control PBMCs described by Kang et al. (2018), [“Integrating single-cell transcriptomic data across different conditions, technologies, and species”](https://doi.org/10.1038/nbt.4096). The SeuratData dataset manifest lists `ifnb` as a dataset of 13,999 cells.

The donor assignments are downloaded from the authors' [`demuxlet_paper_code`](https://github.com/yelabucsf/demuxlet_paper_code) repository at commit `ec493d3a4fdb78a1141588c196358dfab1030935`. SHA-256 checksums are embedded in `scripts/download_data.sh`. The upstream repository does not declare a license; these files are not redistributed here. Review upstream reuse terms before using or redistributing those files.

Downloaded SeuratData packages and donor files remain local and are excluded by `.gitignore`.
