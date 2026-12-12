Lesson 3. Normalisation
================

**Goal:** make cells comparable even though they were sequenced to
different depths.

`NormalizeData` divides each cell’s counts by its total, multiplies by
10,000 and takes `log(1 + x)`. The raw counts stay in the `counts`
layer; the result goes to the `data` layer.

``` r
library(Seurat)
library(ggplot2)
library(patchwork)
out_dir <- "../data/processed"
pbmc <- readRDS(file.path(out_dir, "r02_qc.rds"))
depth <- pbmc$nCount_RNA
quantile(depth, c(0.05, 0.95))
```

    ##   5%  95% 
    ##  939 3134

``` r
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 1e4)
```

## A housekeeping gene before and after

``` r
g <- "ACTB"
df <- data.frame(depth = depth,
                 raw = GetAssayData(pbmc, layer = "counts")[g, ],
                 norm = GetAssayData(pbmc, layer = "data")[g, ])
p1 <- ggplot(df, aes(depth, raw)) + geom_point(size = 0.3, alpha = 0.3) +
  labs(x = "Total UMIs per cell", y = paste(g, "raw UMIs")) + theme_classic()
p2 <- ggplot(df, aes(depth, norm)) + geom_point(size = 0.3, alpha = 0.3) +
  labs(x = "Total UMIs per cell", y = paste(g, "log normalised")) + theme_classic()
p1 + p2
```

![](03_normalisation_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
cat(sprintf("correlation with depth, raw: %.2f, normalised: %.2f\n", cor(df$depth, df$raw), cor(df$depth, df$norm)))
```

    ## correlation with depth, raw: 0.69, normalised: 0.17

``` r
saveRDS(pbmc, file.path(out_dir, "r03_normalised.rds"))
```

## Exercises

1.  Repeat the plot for `LYZ`, a gene that is only on in some cells.
    What changes?
2.  Run `SCTransform(pbmc)` instead. How does it treat depth
    differently?
