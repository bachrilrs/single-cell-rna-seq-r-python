# Data

No dataset is included in this repository. Run `bash scripts/download_data.sh` to fetch the public PBMC3K example dataset using Scanpy's official dataset loader. The data are cached under `data/raw/` and ignored by Git.

Source documentation: [Scanpy `pbmc3k` dataset](https://scanpy.readthedocs.io/en/stable/generated/scanpy.datasets.pbmc3k.html). Scanpy documents the data as 3,000 PBMCs from a healthy donor, freely available from 10x Genomics; the loader downloads and caches the H5AD file.
