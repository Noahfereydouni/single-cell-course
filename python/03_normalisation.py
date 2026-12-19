# %% [markdown]
# # Lesson 3. Normalisation
#
# **Goal:** make cells comparable even though they were sequenced to different depths.
#
# Two cells of the same type can differ several fold in total UMIs only because one droplet captured
# more RNA. If we compared raw counts, depth would dominate everything. The standard fix:
# 1. scale each cell to the same total (here 10,000 UMIs),
# 2. take `log(1 + x)`, which tames the few very high values and makes differences roughly fold changes.
#
# We keep the raw counts in a layer, because some methods (differential expression tools based on
# counts, scVI, SCTransform) want the counts, not the log values.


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
    subprocess.run([sys.executable, "../scripts/colab_setup.py", "3"], check=True)

# %%
from pathlib import Path
import numpy as np
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import matplotlib.pyplot as plt

OUT = Path("../data/processed")
adata = sc.read_h5ad(OUT / "02_qc.h5ad")
adata.layers["counts"] = adata.X.copy()

# %% [markdown]
# ## 3.1 Before: depth differs a lot between cells

# %%
depth = np.asarray(adata.X.sum(axis=1)).ravel()
print("total UMIs per cell, 5th to 95th percentile: %d to %d" % tuple(np.percentile(depth, [5, 95])))

# %% [markdown]
# ## 3.2 Normalise and log transform

# %%
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# %% [markdown]
# ## 3.3 After: a housekeeping gene before and after
# `ACTB` is expressed in nearly every cell. Before normalisation it tracks depth; after, much less.

# %%
g = "ACTB"
raw = np.asarray(adata[:, g].layers["counts"].todense()).ravel()
norm = np.asarray(adata[:, g].X.todense()).ravel()
fig, axes = plt.subplots(1, 2, figsize=(9, 3.5))
axes[0].scatter(depth, raw, s=2, alpha=0.3)
axes[0].set_xlabel("Total UMIs per cell"); axes[0].set_ylabel(f"{g} raw UMIs")
axes[1].scatter(depth, norm, s=2, alpha=0.3)
axes[1].set_xlabel("Total UMIs per cell"); axes[1].set_ylabel(f"{g} log normalised")
print("correlation with depth, raw: %.2f, normalised: %.2f" % (np.corrcoef(depth, raw)[0, 1], np.corrcoef(depth, norm)[0, 1]))
plt.tight_layout(); plt.show()

# %%
adata.write_h5ad(OUT / "03_normalised.h5ad")

# %% [markdown]
# ## Exercises
# 1. Repeat 3.3 for a gene that is only on in some cells, such as `LYZ`. What changes?
# 2. Try `target_sum=None` (scale to the median depth). Does anything downstream change much?
# 3. Read about Pearson residuals (`sc.experimental.pp.normalize_pearson_residuals`) and SCTransform in R. When would you choose them?
