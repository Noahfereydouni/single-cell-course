# %% [markdown]
# # Lesson 4. Variable genes and PCA
#
# **Goal:** reduce 16,000 genes to a few dozen numbers per cell that keep the biology.
#
# Most genes either are not expressed or vary only by noise. We pick the **highly variable genes**
# (genes that vary more than expected for their mean), scale them, and run **PCA**. Each principal
# component is a weighted sum of genes that captures one axis of variation, and the first few
# components usually separate the major cell types.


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
    subprocess.run([sys.executable, "../scripts/colab_setup.py", "4"], check=True)

# %%
from pathlib import Path
import numpy as np
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import matplotlib.pyplot as plt

OUT = Path("../data/processed")
adata = sc.read_h5ad(OUT / "03_normalised.h5ad")

# %% [markdown]
# ## 4.1 Highly variable genes

# %%
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
sc.pl.highly_variable_genes(adata)
print("top variable genes:", adata.var.sort_values("dispersions_norm", ascending=False).index[:15].tolist())

# %% [markdown]
# ## 4.2 Scale and run PCA
# We freeze the full log normalised matrix in `adata.raw` (used later for plotting and marker genes),
# then keep only the variable genes and scale each to mean 0 and variance 1, clipped at 10.

# %%
adata.raw = adata
adata = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50, random_state=0)

# %% [markdown]
# ## 4.3 How many components?
# The elbow plot shows variance explained per component. After the first handful the curve flattens:
# later components mostly hold noise. We take 15, a common and safe choice for PBMCs.

# %%
sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)
vr = adata.uns["pca"]["variance_ratio"]
print("variance explained by PCs 1 to 15: %.1f %%" % (100 * vr[:15].sum()))

# %% [markdown]
# ## 4.4 What do the first components mean?
# The genes with the largest loadings tell us what each axis separates.

# %%
sc.pl.pca_loadings(adata, components="1,2,3")
sc.pl.pca(adata, color=["LYZ", "CD3E", "MS4A1", "NKG7"], ncols=4)

# %%
adata.write_h5ad(OUT / "04_pca.h5ad")

# %% [markdown]
# ## Exercises
# 1. Run PCA with 500 and with 4,000 variable genes. Do the first three components change?
# 2. Colour the PCA by `total_counts`. Is any of the first components driven by depth?
# 3. Explain in your own words why we scale genes before PCA.
