Lesson 6. Marker genes and cell type annotation
================

**Goal:** give each cluster a name you can defend. Find marker genes,
compare them with known markers, write the label down with its evidence,
and check it against an independent measurement: the same cells have
surface protein counts (CITE-seq).

``` r
library(Seurat)
library(ggplot2)
library(dplyr)
data_dir <- "../data"
out_dir <- file.path(data_dir, "processed")
pbmc <- readRDS(file.path(out_dir, "r05_clustered.rds"))
```

## 6.1 Marker genes per cluster

`FindAllMarkers` runs a Wilcoxon test of each cluster against the rest
(fast with the `presto` package installed).

``` r
markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5, verbose = FALSE)
markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 6) %>%
  summarise(top_genes = paste(gene, collapse = ", ")) %>% knitr::kable()
```

| cluster | top_genes                                        |
|:--------|:-------------------------------------------------|
| 0       | LEF1, CCR7, MAL, PRKCQ-AS1, OXNAD1, TCF7         |
| 1       | S100A12, S100A8, CD14, S100A9, VCAN, MGST1       |
| 2       | SH2D1B, MYOM2, KLRF1, SPON2, GNLY, AKR1C3        |
| 3       | AQP3, CD40LG, TRAT1, LIMS1, CORO1B, TRADD        |
| 4       | GZMK, TRGC2, CD8A, LYAR, CCL5, GZMH              |
| 5       | VPREB3, IGLC3, IGLC2, IGHD, FCRLA, BANK1         |
| 6       | RP11-291B21.2, CD8B, CD8A, CARS, TRABD2A, CCR7   |
| 7       | CDKN1C, CKB, HES4, ZNF703, TCF7L2, MS4A7         |
| 8       | FCER1A, ENHO, CLIC2, CLEC10A, UPK3A, GAS6        |
| 9       | TYMS, TK1, RRM2, GNG11, KIAA0101, MKI67          |
| 10      | SCT, SHD, RP11-73G16.2, ASIP, RP4-647C14.2, CUX2 |

## 6.2 Known PBMC markers

``` r
known <- c("CD3D", "IL7R", "CCR7", "SELL", "S100A4", "CD8A", "CD8B", "GZMK", "CCL5",
           "GNLY", "NKG7", "MS4A1", "CD79A", "CD14", "LYZ", "FCGR3A", "MS4A7",
           "FCER1A", "LILRA4", "PPBP")
DotPlot(pbmc, features = known) + RotatedAxis()
```

![](06_markers_annotation_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

## 6.3 Write the labels down, with the evidence

Seurat (Louvain) splits the cells a little differently from Scanpy
(Leiden) in the Python version. Here the plasmacytoid dendritic cells
get their own cluster, and a small cluster stands out by cell cycle
genes (`MKI67`, `TYMS`, `TK1`) together with NK genes and the platelet
genes `PPBP` and `GNG11`. These are most likely dividing NK and T cells
mixed with a few platelet doublets. We name it for what we can see and
leave it in. If your cluster numbers differ, edit this table to match
the dot plot.

| cluster | label                 | evidence                                   |
|---------|-----------------------|--------------------------------------------|
| 0       | CD4 T naive           | CD3D, IL7R, CCR7, SELL, low S100A4         |
| 1       | CD14+ monocytes       | LYZ, CD14, S100A4                          |
| 2       | NK cells              | GNLY, NKG7, no CD3D                        |
| 3       | CD4 T memory          | CD3D, IL7R, S100A4                         |
| 4       | CD8 T effector memory | CD3D, CD8A, CCL5, GZMK                     |
| 5       | B cells               | MS4A1, CD79A                               |
| 6       | CD8 T naive           | CD8B, CCR7, SELL                           |
| 7       | FCGR3A+ monocytes     | FCGR3A, MS4A7                              |
| 8       | Dendritic cells       | FCER1A, LYZ                                |
| 9       | Cycling cells         | MKI67, TYMS, TK1; also GNLY, NKG7 and PPBP |
| 10      | Plasmacytoid DC       | LILRA4, MZB1                               |

``` r
labels <- c("0" = "CD4 T naive", "1" = "CD14+ monocytes", "2" = "NK cells",
            "3" = "CD4 T memory", "4" = "CD8 T effector memory", "5" = "B cells",
            "6" = "CD8 T naive", "7" = "FCGR3A+ monocytes", "8" = "Dendritic cells",
            "9" = "Cycling cells", "10" = "Plasmacytoid DC")
pbmc$cell_type <- unname(labels[as.character(Idents(pbmc))])
table(pbmc$cell_type)
```

    ## 
    ##               B cells       CD14+ monocytes          CD4 T memory 
    ##                   852                  1256                  1173 
    ##           CD4 T naive CD8 T effector memory           CD8 T naive 
    ##                  1410                   901                   355 
    ##         Cycling cells       Dendritic cells     FCGR3A+ monocytes 
    ##                    32                    63                   268 
    ##              NK cells       Plasmacytoid DC 
    ##                  1227                    23

``` r
DimPlot(pbmc, group.by = "cell_type", label = TRUE, repel = TRUE, label.size = 3) + NoLegend()
```

![](06_markers_annotation_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

## 6.4 Check the labels with surface protein

We add the antibody counts as a second assay, normalise them with the
centred log ratio (CLR, the usual choice for ADT data) and look at the
protein each label predicts.

``` r
adt <- read.csv(file.path(data_dir, "GSE100866_PBMC_vs_flow_10X-ADT_umi.csv.gz"), row.names = 1, check.names = FALSE)
adt <- as.matrix(adt[, colnames(pbmc)])
pbmc[["ADT"]] <- CreateAssayObject(counts = adt)
pbmc <- NormalizeData(pbmc, assay = "ADT", normalization.method = "CLR", margin = 2)
VlnPlot(pbmc, features = c("adt_CD3", "adt_CD19", "adt_CD14", "adt_CD8"), group.by = "cell_type",
        ncol = 4, pt.size = 0) & theme(axis.text.x = element_text(size = 7))
```

![](06_markers_annotation_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

T cell labels carry CD3 protein, B cells CD19, CD14+ monocytes CD14, and
CD8 T cells CD8, so the RNA labels hold up.

``` r
saveRDS(pbmc, file.path(out_dir, "r06_annotated.rds"))
```

## Exercises

1.  Which label has the highest CD16 protein (`adt_CD16`)? Does it agree
    with the RNA label?
2.  Subcluster the cycling cells. Do the dividing lymphocytes and the
    platelet doublets come apart?
3.  Try automatic annotation against a reference, for example with
    `SingleR` and the `celldex` Monaco reference. Where does it agree
    with this table?
