# Single-cell RNA-seq: a hands-on course in Python and R

A free, practical course on single-cell RNA-seq analysis. It takes one public 10x Genomics data set from the raw count table to annotated cell types and differential expression, in seven short lessons. An introduction, Lesson 0, explains how such a table is made in the lab. Lessons 1 to 7 exist twice, once in Python with Scanpy and once in R with Seurat, so you can follow the language you use at work or compare the two side by side.

I wrote it for students and researchers who know some biology and some coding but have not analysed single-cell data before. Each lesson explains why a step is done, not only how, and ends with exercises.

![UMAP of PBMC cell types](figures/umap_cell_types.png)

## Before you start

You do not need any experience with single-cell data. It helps to have:

* **Biology:** an idea of what a gene, a cell type and gene expression are.
* **Coding:** basic R or Python. If you can run a script, open a table and make a simple plot, you can follow the lessons. Every step is explained.
* **A computer:** a normal laptop is enough. The data set is small (about 10 MB).

If you cannot install anything yet, you can still read every lesson on GitHub with its outputs and come back to run it later.

## The lessons

| | Topic | Python (Scanpy) | R (Seurat) | Run in your browser |
|---|---|---|---|---|
| 0 | From living cell to count table: what happens in the lab | [read](lab/00_from_cell_to_counts.md) · [فارسی](lab/00_from_cell_to_counts.fa.md) | same page | nothing to run |
| 1 | Loading the data and keeping the human cells | [notebook](python/01_loading.ipynb) | [lesson](r/01_loading.md) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Noahfereydouni/single-cell-course/blob/main/python/01_loading.ipynb) |
| 2 | Quality control | [notebook](python/02_qc.ipynb) | [lesson](r/02_qc.md) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Noahfereydouni/single-cell-course/blob/main/python/02_qc.ipynb) |
| 3 | Normalisation | [notebook](python/03_normalisation.ipynb) | [lesson](r/03_normalisation.md) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Noahfereydouni/single-cell-course/blob/main/python/03_normalisation.ipynb) |
| 4 | Variable genes and PCA | [notebook](python/04_hvg_pca.ipynb) | [lesson](r/04_hvg_pca.md) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Noahfereydouni/single-cell-course/blob/main/python/04_hvg_pca.ipynb) |
| 5 | Neighbour graph, clustering and UMAP | [notebook](python/05_clustering_umap.ipynb) | [lesson](r/05_clustering_umap.md) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Noahfereydouni/single-cell-course/blob/main/python/05_clustering_umap.ipynb) |
| 6 | Marker genes and cell type annotation, checked with surface protein | [notebook](python/06_markers_annotation.ipynb) | [lesson](r/06_markers_annotation.md) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Noahfereydouni/single-cell-course/blob/main/python/06_markers_annotation.ipynb) |
| 7 | Differential expression and its limits | [notebook](python/07_differential_expression.ipynb) | [lesson](r/07_differential_expression.md) | [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Noahfereydouni/single-cell-course/blob/main/python/07_differential_expression.ipynb) |

**No installation needed:** the Colab buttons open a Python lesson in Google Colab, free with a Google account. Run the first code cell and it sets everything up, so you can start with any lesson.

All notebooks and lessons are saved with their outputs, so you can read them on GitHub without running anything. The `.py` files next to the notebooks are the same lessons as plain scripts, and the `.Rmd` files are the R sources of the rendered `.md` pages.

## The data

Human peripheral blood mononuclear cells (PBMCs) from the CITE-seq paper by Stoeckius et al., *Nature Methods* 14, 865 (2017), GEO accession [GSE100866](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100866), sample "PBMC_vs_flow". About 8,000 barcodes were sequenced on the 10x Chromium together with a small spike of mouse cells, which gives us a real first problem to solve in Lesson 1. The same cells also have counts for 10 surface proteins, which Lesson 6 uses to check the RNA based cell type labels.

The data are not stored in this repository. Download them (about 10 MB) with

```bash
python scripts/download_data.py
```

## Running it yourself

The easiest way is the Colab buttons in the table above. To run the course on your own computer:

**Python**

```bash
conda env create -f environment.yml
conda activate sc-course
cd python
jupyter lab
```

**R** (R 4.3 or newer)

```r
install.packages(c("Seurat", "data.table", "ggplot2", "patchwork", "rmarkdown", "presto"))
```

Then open the `.Rmd` files in `r/` in RStudio and knit them, or run them chunk by chunk. Run the lessons in order: each one saves its result in `data/processed/` for the next.

## Notes

* Scanpy and Seurat make slightly different default choices (Leiden against Louvain clustering, different variable gene methods), so cluster numbers and exact counts differ between the two versions. The biology does not.
* The cell type labels in Lesson 6 are written down with the evidence for each, and checked against protein. If your cluster numbers come out in a different order, the lesson shows how to fix the label table.
* Lesson 7 compares cells within one donor. It explains why that is fine for describing cell types but not for comparing patients and controls, where pseudobulk methods with donors as replicates are the right tool.

## About

Made by Noah Fereydouni, PhD in biology, with more than 15 years of research in academia and biotech, including single-cell and spatial genomics at Karolinska Institutet, and five years of application support and training in biotech. Questions and suggestions are welcome as GitHub issues.

[Personal site](https://noahfereydouni.github.io) · [GitHub](https://github.com/Noahfereydouni) · [ORCID](https://orcid.org/0000-0002-1786-4337)

## How to cite

If you use the course in teaching or research, please cite it as:

Fereydouni N. Single-cell RNA-seq: a hands-on course in Python and R. GitHub (2026). https://github.com/Noahfereydouni/single-cell-course

## License

Code and text: MIT. The data belong to their authors and are available from GEO under NCBI's terms.
