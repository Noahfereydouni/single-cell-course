# %% [markdown]
# # Lesson 2. Quality control
#
# **Goal:** remove barcodes that are not good single cells.
#
# Three numbers per cell do most of the work:
# * **number of genes detected**: very low means an empty or broken droplet, very high can mean two cells in one droplet;
# * **total UMIs**: goes together with genes detected;
# * **percent mitochondrial UMIs**: a damaged cell loses cytoplasmic RNA but keeps the mitochondria, so the share of `MT-` genes goes up.
#
# There is no universal cut-off. Look at the distributions first, then decide.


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
    subprocess.run([sys.executable, "../scripts/colab_setup.py", "2"], check=True)

# %%
from pathlib import Path
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import matplotlib.pyplot as plt

OUT = Path("../data/processed")
adata = sc.read_h5ad(OUT / "01_loaded.h5ad")

adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
print("mitochondrial genes found:", int(adata.var["mt"].sum()))
adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt"]].describe(percentiles=[0.01, 0.5, 0.99]).round(1)

# %% [markdown]
# ## 2.1 Look at the distributions

# %%
sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"], jitter=0.4, multi_panel=True)

# %%
fig, axes = plt.subplots(1, 2, figsize=(9, 3.5))
sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt", ax=axes[0], show=False)
sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", ax=axes[1], show=False)
plt.tight_layout(); plt.show()

# %% [markdown]
# Notes on this data set:
# * The depositors already removed barcodes below about 480 genes, so there is no long tail of empty droplets here. In your own raw data there will be.
# * Mitochondrial share is low overall (median around 3.5 %), as expected for PBMCs.
# * A small group of cells has far more genes than the rest. These are doublet candidates.
#
# ## 2.2 Choose thresholds and filter
# We keep cells with 500 to 2,500 genes and under 10 % mitochondrial UMIs, and genes seen in at least 3 cells.

# %%
MIN_GENES, MAX_GENES, MAX_MT = 500, 2500, 10
keep = (
    (adata.obs.n_genes_by_counts >= MIN_GENES)
    & (adata.obs.n_genes_by_counts <= MAX_GENES)
    & (adata.obs.pct_counts_mt < MAX_MT)
)
print(f"cells kept: {keep.sum()} of {adata.n_obs}")
adata = adata[keep].copy()
sc.pp.filter_genes(adata, min_cells=3)
print(adata.shape)

# %%
adata.write_h5ad(OUT / "02_qc.h5ad")

# %% [markdown]
# ## Exercises
# 1. Plot `pct_counts_mt` against `n_genes_by_counts`. Do the cells with high mitochondrial share have few genes?
# 2. A fixed upper cut on genes is a crude doublet filter. Read about `scrublet` (`sc.pp.scrublet`) and run it. How many cells does it flag, and do they overlap with the cells above 2,500 genes?
# 3. Ribosomal genes (`RPS`, `RPL`) are often checked too. Add them as a QC variable and look at their distribution.
