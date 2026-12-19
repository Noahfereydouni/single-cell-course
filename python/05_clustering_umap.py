# %% [markdown]
# # Lesson 5. Neighbour graph, clustering and UMAP
#
# **Goal:** group similar cells and draw a 2D map of the data.
#
# 1. Build a **k nearest neighbour graph** in PCA space: each cell is linked to the 15 cells most similar to it.
# 2. Run **Leiden clustering** on that graph. The `resolution` parameter decides how fine the clusters are.
# 3. Compute a **UMAP** from the same graph, only to look at the data. Distances on a UMAP are not exact,
#    so do not read too much into how far apart two islands sit.


# %% [markdown]
# **Running this in Google Colab?** Run the next cell first. It downloads the course, installs Scanpy and prepares the data, which takes a few minutes the first time. On your own computer it does nothing, so you can skip it.

# %%
import sys
if "google.colab" in sys.modules:
    import os, subprocess
    if not os.path.exists("/content/single-cell-course"):
        subprocess.run(["git", "clone", "-q", "--depth", "1",
                        "https://github.com/Noahfereydouni/single-cell-course",
                        "/content/single-cell-course"], check=True)
    subprocess.run([sys.executable, "-m", "pip", "install", "-q",
                    "scanpy", "leidenalg", "python-igraph"], check=True)
    os.chdir("/content/single-cell-course/python")
    subprocess.run([sys.executable, "../scripts/colab_setup.py", "5"], check=True)

# %%
from pathlib import Path
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import matplotlib.pyplot as plt

OUT = Path("../data/processed")
adata = sc.read_h5ad(OUT / "04_pca.h5ad")

# %%
sc.pp.neighbors(adata, n_pcs=15, n_neighbors=15, random_state=0)
sc.tl.umap(adata, random_state=0)

# %% [markdown]
# ## 5.1 The resolution question
# There is no single right number of clusters. We try three resolutions and compare.

# %%
for res in [0.3, 0.5, 1.0]:
    sc.tl.leiden(adata, resolution=res, key_added=f"leiden_{res}",
                 flavor="igraph", n_iterations=2, random_state=0)
    print(f"resolution {res}: {adata.obs[f'leiden_{res}'].nunique()} clusters")

sc.pl.umap(adata, color=["leiden_0.3", "leiden_0.5", "leiden_1.0"], legend_loc="on data", ncols=3)

# %% [markdown]
# At 1.0 the large T cell and NK groups split into several pieces that may or may not be different
# biology. At 0.5 the clusters line up with the main PBMC types, so we carry 0.5 forward. The right
# answer depends on the question: a study of T cell states would push the resolution up.

# %%
sc.pl.umap(adata, color=["CD3E", "MS4A1", "LYZ", "NKG7", "FCGR3A", "PPBP"], ncols=3, cmap="viridis")

# %%
adata.obs["cluster"] = adata.obs["leiden_0.5"]
adata.write_h5ad(OUT / "05_clustered.h5ad")

# %% [markdown]
# ## Exercises
# 1. Change `n_neighbors` to 5 and to 50. How do the UMAP and the clusters change?
# 2. Use 30 PCs instead of 15. Do the clusters at resolution 0.5 change?
# 3. Make a table with `pd.crosstab` of the 0.5 against the 1.0 clusters. Which clusters split?
