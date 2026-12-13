import os
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import median_abs_deviation
from IPython.display import Markdown as md, display
import igraph as ig
from sklearn.metrics import silhouette_samples
from sklearn.neighbors import NearestNeighbors


dossier_fig = "results/figures"
os.makedirs(dossier_fig, exist_ok=True)

def sauver(nom, fig=None, dpi=120):
    """Save the current figure as a PNG file."""
    fig = fig or plt.gcf()
    chemin = os.path.join(dossier_fig, f"{nom}.png")
    fig.savefig(chemin, dpi=dpi, bbox_inches="tight")
    print(f"  -> figure sauvegardée : {chemin}")


def write_md(text):
    """Display text as Markdown in a notebook."""
    display(md(f"""
<div style="font-size: 16px;">
{text}
</div>
"""))

def dim_heatmap(adata, pcs, n_cells=500, n_genes=30, nom=None):
    """Plot cells and genes with the most positive and negative PCA scores/loadings.

    Select balanced groups from each end of the score and loading distributions,
    similar to Seurat's DimHeatmap and Scanpy's PCA loading plots.
    """
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X
    scores, load = adata.obsm["X_pca"], adata.varm["PCs"]
    nrow = int(np.ceil(len(pcs) / 3))
    fig, axes = plt.subplots(nrow, 3, figsize=(9, 2.8 * nrow))
    for ax, pc in zip(axes.flat, pcs):
        i = pc - 1
        o_c = np.argsort(scores[:, i])
        cells = np.r_[o_c[:n_cells // 2], o_c[-(n_cells // 2):]]
        o_g = np.argsort(load[:, i])
        genes = np.r_[o_g[-(n_genes // 2):][::-1], o_g[:n_genes // 2]]
        ax.imshow(X[np.ix_(cells, genes)].T, aspect="auto",
                  cmap="RdBu_r", vmin=-2.5, vmax=2.5)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(adata.var_names[genes], fontsize=5)
        ax.set_xticks([]); ax.set_title(f"PC{pc}", fontsize=9); ax.grid(False)
    for ax in list(axes.flat)[len(pcs):]:
        ax.axis("off")
    plt.tight_layout()
    if nom:
        sauver(nom, fig, dpi=300)
    plt.show()

def is_outlier(x, nmads=3, log=True, type="both"):
    x = np.log1p(x) if log else np.asarray(x)
    med = np.median(x)
    dev = median_abs_deviation(x, scale="normal")   # = mad() de R
    low, high = x < med - nmads * dev, x > med + nmads * dev
    return {"both": low | high, "lower": low, "higher": high}[type]

def qc_joint(obs, titre=None, nom=None):
    fig, ax = plt.subplots(figsize=(7, 5))
    sca = ax.scatter(obs["total_counts"], obs["n_genes_by_counts"],
                     c=obs["pct_counts_mt"], cmap="Greys", s=3, vmin=0)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylabel("n_genes_by_counts (nFeature_RNA)")
    ax.set_xlabel("total_counts (nCount_RNA)")
    ax.grid(False)
    fig.colorbar(sca, label="pct_counts_mt")
    if titre:
        ax.set_title(titre)
    if nom:
        sauver(nom, fig, dpi=300)
    plt.show()

def highest_expressed_genes(adata, n_top=20):
    """Return the top genes by mean normalized expression as a DataFrame."""
    pct = sc.pp.normalize_total(adata, target_sum=100, inplace=False)["X"]  # % des counts par cellule
    moyenne = np.asarray(pct.mean(axis=0)).ravel()
    idx = np.argsort(moyenne)[::-1][:n_top]
    return pd.DataFrame({
        "gene": adata.var_names[idx],
        "pct_moyen": moyenne[idx].round(2),
    }).set_index("gene")



def compute_neighborhood_purity(coords, labels, k=15):
    nn = NearestNeighbors(n_neighbors=k + 1).fit(coords)
    indices = nn.kneighbors(coords, return_distance=False)[:, 1:]
    neighbor_labels = labels[indices]
    return np.mean(neighbor_labels == labels[:, np.newaxis], axis=1)
