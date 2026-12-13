from pathlib import Path

import scanpy as sc


repo_root = Path(__file__).resolve().parents[1]
sc.settings.datasetdir = str(repo_root / "data" / "raw")
adata = sc.datasets.pbmc3k()
print(f"PBMC3K downloaded and cached under {sc.settings.datasetdir}; shape={adata.shape}")
