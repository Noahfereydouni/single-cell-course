# %% [markdown]
# # Lesson 1. Loading the data and keeping the human cells
#
# **Goal:** read a 10x count table into an `AnnData` object and understand what is in it.
#
# The data come from the CITE-seq paper by Stoeckius et al. (Nature Methods 2017, GEO GSE100866).
# Human peripheral blood mononuclear cells (PBMCs) were run on the 10x Chromium together with a
# small spike of mouse cells. Spiking in another species is a common trick to estimate how often two
# cells end up in one droplet. For us it means the first job is to find the human cells.
#
# Run `python scripts/download_data.py` from the repository root before starting.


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
    subprocess.run([sys.executable, "../scripts/colab_setup.py", "1"], check=True)

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import matplotlib.pyplot as plt

DATA = Path("../data")
OUT = DATA / "processed"
OUT.mkdir(parents=True, exist_ok=True)
sc.settings.verbosity = 1

# %% [markdown]
# ## 1.1 Read the count table
# The file is a plain CSV: one row per gene, one column per cell barcode, values are UMI counts.
# Gene names carry a species prefix, `HUMAN_` or `MOUSE_`.

# %%
counts = pd.read_csv(DATA / "GSE100866_PBMC_vs_flow_10X-RNA_umi.csv.gz", index_col=0)
print("genes x barcodes:", counts.shape)
print(counts.index[:3].tolist(), counts.index[-3:].tolist())

# %% [markdown]
# ## 1.2 How human is each barcode?
# For every barcode we compute the fraction of its UMIs that fall on human genes.
# A pure human cell sits near 1, a pure mouse cell near 0, and a human plus mouse doublet in between.

# %%
is_human_gene = counts.index.str.startswith("HUMAN_")
total = counts.sum(axis=0)
human_frac = counts[is_human_gene].sum(axis=0) / total

fig, ax = plt.subplots(figsize=(5, 3))
ax.hist(human_frac, bins=50, color="#4C72B0")
ax.axvline(0.9, color="#C44E52", ls="--", lw=1)
ax.set_xlabel("Fraction of UMIs on human genes")
ax.set_ylabel("Barcodes")
ax.set_title("Most barcodes are clearly human or clearly mouse")
plt.tight_layout(); plt.show()

print(pd.cut(human_frac, [0, 0.1, 0.9, 1.0001], labels=["mouse", "mixed", "human"]).value_counts())

# %% [markdown]
# We keep barcodes with more than 90 % human UMIs and drop the mouse genes.
# The few mixed barcodes are likely doublets, so they go too.

# %%
human_cells = human_frac.index[human_frac > 0.9]
hum = counts.loc[is_human_gene, human_cells]
hum.index = hum.index.str.replace("HUMAN_", "", regex=False)
del counts  # the full table with mouse genes is large, free the memory

# %% [markdown]
# ## 1.3 Build the AnnData object
# `AnnData` stores cells as rows and genes as columns. Counts are mostly zeros, so we keep them as a
# sparse matrix, which saves a lot of memory.

# %%
adata = sc.AnnData(
    X=sp.csr_matrix(hum.T.values.astype(np.float32)),
    obs=pd.DataFrame(index=hum.columns),
    var=pd.DataFrame(index=hum.index),
)
adata.obs["human_fraction"] = human_frac[adata.obs_names].values
print(adata)
print("share of zeros in the matrix: %.1f %%" % (100 * (1 - adata.X.nnz / np.prod(adata.shape))))

# %%
adata.write_h5ad(OUT / "01_loaded.h5ad")

# %% [markdown]
# ## Exercises
# 1. How many barcodes would you keep with a cut of 0.95 instead of 0.9? Does it matter here?
# 2. Make the same histogram with a log scaled y axis. Where do the mixed barcodes show up?
# 3. Why is a sparse matrix a good choice for single-cell counts? Compare the memory of `adata.X` with `adata.X.toarray()`.
