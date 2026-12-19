# %% [markdown]
# # Lesson 6. Marker genes and cell type annotation
#
# **Goal:** give each cluster a name you can defend.
#
# The workflow:
# 1. find genes that are higher in each cluster than in all others (marker genes);
# 2. compare them with known markers from the literature;
# 3. write down the label and the evidence;
# 4. check the labels against an independent measurement. Here we are lucky: the same cells have surface protein counts (CITE-seq), so we can check our RNA based labels with protein.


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
    subprocess.run([sys.executable, "../scripts/colab_setup.py", "6"], check=True)

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import matplotlib.pyplot as plt

DATA = Path("../data")
OUT = DATA / "processed"
adata = sc.read_h5ad(OUT / "05_clustered.h5ad")

# %% [markdown]
# ## 6.1 Marker genes per cluster
# A Wilcoxon rank sum test of each cluster against the rest, on the log normalised data in `adata.raw`.

# %%
sc.tl.rank_genes_groups(adata, "cluster", method="wilcoxon", use_raw=True)
pd.DataFrame(adata.uns["rank_genes_groups"]["names"]).head(8).T

# %% [markdown]
# ## 6.2 Known PBMC markers

# %%
known = {
    "T cells": ["CD3D", "IL7R"],
    "naive": ["CCR7", "SELL"],
    "CD8": ["CD8A", "CD8B", "GZMK"],
    "NK": ["GNLY", "NKG7", "GZMB"],
    "B": ["MS4A1", "CD79A"],
    "plasma": ["MZB1", "IGJ"],
    "CD14 mono": ["CD14", "LYZ", "S100A8"],
    "FCGR3A mono": ["FCGR3A", "MS4A7"],
    "DC": ["FCER1A", "CLEC10A", "LILRA4"],
}
sc.pl.dotplot(adata, known, groupby="cluster", use_raw=True, standard_scale="var")

# %% [markdown]
# ## 6.3 Write the labels down, with the evidence
# Cluster numbers can come out in a different order on another computer or package version.
# If yours differ, look at the dot plot and edit this table to match.
#
# | cluster | label | evidence |
# |---|---|---|
# | 0 | Plasma cells | MZB1, IGJ, TNFRSF17; only about 10 cells |
# | 1 | B cells | MS4A1, CD79A, HLA class II |
# | 2 | FCGR3A+ monocytes | FCGR3A, MS4A7, LST1 |
# | 3 | NK cells | GNLY, NKG7, GZMB, no CD3D |
# | 4 | Dendritic cells | FCER1A, CLEC10A, some LILRA4 (pDC) |
# | 5 | CD4 T memory | CD3D, IL7R, S100A4, low CCR7 |
# | 6 | CD4 T naive | CD3D, CCR7, SELL |
# | 7 | CD14+ monocytes | LYZ, S100A8, S100A9, CD14 |
# | 8 | CD8 T effector memory | CD3D, CCL5, GZMK, CD8A |
# | 9 | CD8 T naive | CD8B, CCR7, SELL |

# %%
labels = {
    "0": "Plasma cells", "1": "B cells", "2": "FCGR3A+ monocytes", "3": "NK cells",
    "4": "Dendritic cells", "5": "CD4 T memory", "6": "CD4 T naive",
    "7": "CD14+ monocytes", "8": "CD8 T effector memory", "9": "CD8 T naive",
}
adata.obs["cell_type"] = adata.obs["cluster"].map(labels).astype("category")
print(adata.obs["cell_type"].value_counts())
sc.pl.umap(adata, color="cell_type", legend_loc="on data", legend_fontsize=7, title="PBMC cell types")

# %% [markdown]
# ## 6.4 Check the labels with surface protein
# The ADT table has antibody counts for 10 surface proteins on the same barcodes. We log transform
# them and plot the protein that each label predicts. If the RNA labels are right, CD3 protein should
# be high on T cells, CD19 on B cells, CD14 on CD14+ monocytes, and so on.

# %%
adt = pd.read_csv(DATA / "GSE100866_PBMC_vs_flow_10X-ADT_umi.csv.gz", index_col=0)
adt = np.log1p(adt[adata.obs_names].T)
for p in ["CD3", "CD8", "CD19", "CD14", "CD16"]:
    adata.obs[f"protein_{p}"] = adt[p].values
sc.pl.violin(adata, ["protein_CD3", "protein_CD19", "protein_CD14"], groupby="cell_type", rotation=90, stripplot=False)

# %%
adata.obs.groupby("cell_type", observed=True)[[c for c in adata.obs if c.startswith("protein_")]].median().round(1)

# %%
adata.write_h5ad(OUT / "06_annotated.h5ad")

# %% [markdown]
# ## Exercises
# 1. Which cluster has the highest CD16 protein? Does that agree with the RNA label?
# 2. Try automatic annotation with a reference, for example CellTypist. Where does it agree with the table above?
# 3. Cluster 4 holds both conventional and plasmacytoid dendritic cells. Subcluster it with `sc.tl.leiden(..., restrict_to=("cluster", ["4"]))` and look at `LILRA4`.
