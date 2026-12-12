Lesson 1. Loading the data and keeping the human cells
================

**Goal:** read a 10x count table into a Seurat object and understand
what is in it.

The data come from the CITE-seq paper by Stoeckius et al. (Nature
Methods 2017, GEO GSE100866). Human PBMCs were run on the 10x Chromium
together with a small spike of mouse cells, a common trick to estimate
how often two cells share a droplet. So the first job is to find the
human cells.

Run `python scripts/download_data.py` from the repository root before
starting.

``` r
library(Seurat)
library(Matrix)
library(data.table)
library(ggplot2)

data_dir <- "../data"
out_dir <- file.path(data_dir, "processed")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
```

## 1.1 Read the count table

One row per gene, one column per barcode, values are UMI counts. Gene
names carry a `HUMAN_` or `MOUSE_` prefix.

``` r
dt <- fread(file.path(data_dir, "GSE100866_PBMC_vs_flow_10X-RNA_umi.csv.gz"))
genes <- dt[[1]]
counts <- as(as.matrix(dt[, -1]), "CsparseMatrix")
rownames(counts) <- genes
rm(dt); invisible(gc())
dim(counts)
```

    ## [1] 29929  7985

## 1.2 How human is each barcode?

``` r
is_human <- startsWith(rownames(counts), "HUMAN_")
human_frac <- colSums(counts[is_human, ]) / colSums(counts)

ggplot(data.frame(f = human_frac), aes(f)) +
  geom_histogram(bins = 50, fill = "#4C72B0") +
  geom_vline(xintercept = 0.9, linetype = "dashed", colour = "#C44E52") +
  labs(x = "Fraction of UMIs on human genes", y = "Barcodes",
       title = "Most barcodes are clearly human or clearly mouse") +
  theme_classic()
```

![](01_loading_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
table(cut(human_frac, c(0, 0.1, 0.9, 1.0001), labels = c("mouse", "mixed", "human")))
```

    ## 
    ## mouse mixed human 
    ##   311     7  7667

We keep barcodes with more than 90 % human UMIs and drop the mouse
genes.

``` r
hum <- counts[is_human, human_frac > 0.9]
rownames(hum) <- sub("^HUMAN_", "", rownames(hum))
rm(counts); invisible(gc())
```

## 1.3 Build the Seurat object

``` r
pbmc <- CreateSeuratObject(counts = hum, project = "PBMC")
pbmc$human_fraction <- human_frac[colnames(pbmc)]
pbmc
```

    ## An object of class Seurat 
    ## 17014 features across 7667 samples within 1 assay 
    ## Active assay: RNA (17014 features, 0 variable features)
    ##  1 layer present: counts

``` r
cat(sprintf("share of zeros in the matrix: %.1f %%\n", 100 * (1 - nnzero(hum) / prod(dim(hum)))))
```

    ## share of zeros in the matrix: 95.2 %

``` r
saveRDS(pbmc, file.path(out_dir, "r01_loaded.rds"))
```

## Exercises

1.  How many barcodes would you keep with a cut of 0.95 instead of 0.9?
2.  Make the histogram with a log scaled y axis. Where do the mixed
    barcodes show up?
3.  Compare `object.size(hum)` with `object.size(as.matrix(hum))`. Why
    are sparse matrices used for single-cell data?
