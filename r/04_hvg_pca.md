Lesson 4. Variable genes and PCA
================

**Goal:** reduce 16,000 genes to a few dozen numbers per cell that keep
the biology. We pick the 2,000 genes that vary more than expected for
their mean, scale them and run PCA.

``` r
library(Seurat)
library(ggplot2)
out_dir <- "../data/processed"
pbmc <- readRDS(file.path(out_dir, "r03_normalised.rds"))
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
top <- head(VariableFeatures(pbmc), 15)
LabelPoints(VariableFeaturePlot(pbmc), points = top, repel = TRUE, xnudge = 0, ynudge = 0)
```

![](04_hvg_pca_files/figure-gfm/unnamed-chunk-1-1.png)<!-- -->

## Scale and run PCA

``` r
pbmc <- ScaleData(pbmc)
pbmc <- RunPCA(pbmc, npcs = 50, verbose = FALSE, seed.use = 0)
```

## How many components?

The elbow flattens after the first handful of components. We take 15, a
common and safe choice for PBMCs.

``` r
ElbowPlot(pbmc, ndims = 50)
```

![](04_hvg_pca_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

## What do the first components mean?

``` r
DimHeatmap(pbmc, dims = 1:3, cells = 500, balanced = TRUE)
```

![](04_hvg_pca_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
FeaturePlot(pbmc, c("LYZ", "CD3E", "MS4A1", "NKG7"), reduction = "pca", ncol = 4)
```

![](04_hvg_pca_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

``` r
saveRDS(pbmc, file.path(out_dir, "r04_pca.rds"))
```

## Exercises

1.  Run PCA with 500 and 4,000 variable genes. Do the first three
    components change?
2.  Colour the PCA by `nCount_RNA`. Is any early component driven by
    depth?
