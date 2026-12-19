# %% [markdown]
# # Lesson 7. Differential expression between two cell types
#
# **Goal:** find genes that differ between CD14+ and FCGR3A+ monocytes, and know the limits of the test.
#
# A Wilcoxon test that treats each cell as a sample is fine for **finding markers** and describing cell
# types within one sample. It is **not** a valid test for comparing conditions (for example patients
# against controls), because cells from one donor are not independent. For that, sum the counts per
# donor and cell type (pseudobulk) and use DESeq2 or edgeR with donors as replicates. This data set has
# a single donor, so we stay with the descriptive comparison.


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
    subprocess.run([sys.executable, "../scripts/colab_setup.py", "7"], check=True)

# %%
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import matplotlib.pyplot as plt

OUT = Path("../data/processed")
adata = sc.read_h5ad(OUT / "06_annotated.h5ad")

A, B = "CD14+ monocytes", "FCGR3A+ monocytes"
print(adata.obs["cell_type"].value_counts()[[A, B]])

# %%
sc.tl.rank_genes_groups(adata, "cell_type", groups=[A], reference=B, method="wilcoxon", use_raw=True)
de = sc.get.rank_genes_groups_df(adata, group=A).set_index("names", drop=False)

# share of cells in each group where the gene is detected
raw = adata.raw.to_adata()
for name, grp in [("pct_A", A), ("pct_B", B)]:
    X = raw[adata.obs.cell_type == grp].X
    de[name] = pd.Series(np.asarray((X > 0).mean(axis=0)).ravel(), index=raw.var_names)[de.index].values

# keep genes detected in at least 10 % of cells in either group; for genes that are almost absent in
# one group the fold change is meaningless (it can reach +/- 25), the same idea as min.pct in Seurat
de = de[(de.pct_A >= 0.1) | (de.pct_B >= 0.1)].copy()
print("genes tested after the detection filter:", len(de))
de["minus_log10_padj"] = -np.log10(de["pvals_adj"].clip(lower=1e-300))
sig = de[(de.pvals_adj < 0.05) & (de.logfoldchanges.abs() > 1)]
print(f"genes with adjusted p < 0.05 and |log2 fold change| > 1: {len(sig)}")
print("higher in", A, ":", sig.sort_values("logfoldchanges", ascending=False).names[:10].tolist())
print("higher in", B, ":", sig.sort_values("logfoldchanges").names[:10].tolist())

# %% [markdown]
# ## 7.1 Volcano plot

# %%
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(de.logfoldchanges, de.minus_log10_padj, s=3, c="#B0B0B0")
ax.scatter(sig.logfoldchanges, sig.minus_log10_padj, s=4, c="#4C72B0")
# label the 5 most significant genes on each side, spreading the labels so they do not collide
for side in (1, -1):
    df = sig[np.sign(sig.logfoldchanges) == side].nlargest(5, "minus_log10_padj")
    last_y = None
    for _, r in df.iterrows():
        y = r.minus_log10_padj if last_y is None else min(r.minus_log10_padj, last_y - 7)
        last_y = y
        ax.annotate(r.names, (r.logfoldchanges, r.minus_log10_padj), xytext=(r.logfoldchanges + side * 1.5, y),
                    ha="left" if side > 0 else "right", va="center", fontsize=7,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="#6B6B6B"))
ax.set_xlim(de.logfoldchanges.min() - 3, de.logfoldchanges.max() + 3)
ax.set_xlabel(f"log2 fold change ({A} vs {B})")
ax.set_ylabel("-log10 adjusted p")
ax.set_title("CD14+ vs FCGR3A+ monocytes")
plt.tight_layout(); plt.show()

# %%
sc.pl.violin(adata[adata.obs.cell_type.isin([A, B])], ["CD14", "S100A8", "FCGR3A", "CDKN1C"],
             groupby="cell_type", use_raw=True, rotation=20)

# %%
de.to_csv(OUT / "07_de_cd14_vs_fcgr3a_monocytes.csv", index=False)

# %% [markdown]
# ## Exercises
# 1. Compare CD4 T naive with CD4 T memory. Which genes come up, and do they make sense?
# 2. Take the top 50 genes higher in CD14+ monocytes and run an enrichment analysis (for example with `gseapy.enrichr`).
# 3. Why would 300 cells against 1,200 cells give tiny p values for almost any small difference? What does that say about relying on p values alone?
