Lesson 5. Neighbour graph, clustering and UMAP
================

**Goal:** group similar cells and draw a 2D map. We build a shared
nearest neighbour graph on 15 PCs, cluster it with the Louvain algorithm
at three resolutions, and compute a UMAP. Distances on a UMAP are not
exact, so do not read too much into how far apart two islands sit.

``` r
library(Seurat)
library(ggplot2)
library(patchwork)
out_dir <- "../data/processed"
pbmc <- readRDS(file.path(out_dir, "r04_pca.rds"))
pbmc <- FindNeighbors(pbmc, dims = 1:15, k.param = 20)
for (res in c(0.3, 0.5, 1.0)) {
  pbmc <- FindClusters(pbmc, resolution = res, random.seed = 0, verbose = FALSE)
  cat("resolution", res, ":", length(unique(pbmc[[paste0("RNA_snn_res.", res)]][, 1])), "clusters\n")
}
```

    ## resolution 0.3 : 9 clusters
    ## resolution 0.5 : 11 clusters
    ## resolution 1 : 15 clusters

``` r
pbmc <- RunUMAP(pbmc, dims = 1:15, seed.use = 0, verbose = FALSE)
```

``` r
DimPlot(pbmc, group.by = "RNA_snn_res.0.3", label = TRUE) + NoLegend() +
  DimPlot(pbmc, group.by = "RNA_snn_res.0.5", label = TRUE) + NoLegend() +
  DimPlot(pbmc, group.by = "RNA_snn_res.1", label = TRUE) + NoLegend()
```

![](05_clustering_umap_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

At 1.0 the large T cell and NK groups split further. We carry 0.5
forward; a study of T cell states would push the resolution up.

``` r
FeaturePlot(pbmc, c("CD3E", "MS4A1", "LYZ", "NKG7", "FCGR3A", "PPBP"), ncol = 3)
```

![](05_clustering_umap_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
Idents(pbmc) <- "RNA_snn_res.0.5"
saveRDS(pbmc, file.path(out_dir, "r05_clustered.rds"))
```

## Exercises

1.  Change `k.param` to 5 and 50. How do the clusters change?
2.  Make `table()` of the 0.5 against the 1.0 clusters. Which clusters
    split?
3.  Seurat uses Louvain by default and the Python lessons use Leiden.
    Try `FindClusters(..., algorithm = 4)` for Leiden. Do the clusters
    agree?
