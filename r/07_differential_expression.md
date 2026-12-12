Lesson 7. Differential expression between two cell types
================

**Goal:** find genes that differ between CD14+ and FCGR3A+ monocytes,
and know the limits of the test.

A Wilcoxon test that treats each cell as a sample is fine for finding
markers and describing cell types within one sample. It is not a valid
test for comparing conditions such as patients against controls, because
cells from one donor are not independent. For that, sum counts per donor
and cell type (pseudobulk, for example with `AggregateExpression`) and
use DESeq2 or edgeR with donors as replicates. This data set has one
donor, so we stay with the descriptive comparison.

``` r
library(Seurat)
library(ggplot2)
out_dir <- "../data/processed"
pbmc <- readRDS(file.path(out_dir, "r06_annotated.rds"))
a <- "CD14+ monocytes"; b <- "FCGR3A+ monocytes"
table(pbmc$cell_type)[c(a, b)]
```

    ## 
    ##   CD14+ monocytes FCGR3A+ monocytes 
    ##              1256               268

``` r
de <- FindMarkers(pbmc, ident.1 = a, ident.2 = b, group.by = "cell_type",
                  test.use = "wilcox", logfc.threshold = 0, min.pct = 0.1)
de$gene <- rownames(de)
sig <- subset(de, p_val_adj < 0.05 & abs(avg_log2FC) > 1)
cat("genes with adjusted p < 0.05 and |log2 fold change| > 1:", nrow(sig), "\n")
```

    ## genes with adjusted p < 0.05 and |log2 fold change| > 1: 366

``` r
cat("higher in", a, ":", head(sig$gene[order(-sig$avg_log2FC)], 10), "\n")
```

    ## higher in CD14+ monocytes : RNASE2 CLEC4E S100A12 CYP27A1 CCR2 S100A8 CATSPER1 TREM1 RNASE6 CD14

``` r
cat("higher in", b, ":", head(sig$gene[order(sig$avg_log2FC)], 10), "\n")
```

    ## higher in FCGR3A+ monocytes : LYPD2 CKB RP11-1008C21.1 CDKN1C VMO1 HES4 FCGR3A AC104809.4 PAPSS2 NEURL

## Volcano plot

``` r
de$minus_log10_padj <- -log10(pmax(de$p_val_adj, 1e-300))
de$significant <- de$gene %in% sig$gene
lab <- rbind(head(sig[order(-sig$avg_log2FC), ], 6), head(sig[order(sig$avg_log2FC), ], 6))
lab$minus_log10_padj <- -log10(pmax(lab$p_val_adj, 1e-300))
ggplot(de, aes(avg_log2FC, minus_log10_padj, colour = significant)) +
  geom_point(size = 0.6) +
  scale_colour_manual(values = c(`FALSE` = "#B0B0B0", `TRUE` = "#4C72B0"), guide = "none") +
  ggrepel::geom_text_repel(data = lab, aes(label = gene), colour = "black", size = 2.6, min.segment.length = 0, max.overlaps = Inf) +
  labs(x = paste0("log2 fold change (", a, " vs ", b, ")"), y = "-log10 adjusted p",
       title = "CD14+ vs FCGR3A+ monocytes") +
  theme_classic()
```

![](07_differential_expression_files/figure-gfm/unnamed-chunk-2-1.png)<!-- -->

``` r
VlnPlot(subset(pbmc, cell_type %in% c(a, b)), c("CD14", "S100A8", "FCGR3A", "CDKN1C"),
        group.by = "cell_type", ncol = 4, pt.size = 0)
```

![](07_differential_expression_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
write.csv(de, file.path(out_dir, "r07_de_cd14_vs_fcgr3a_monocytes.csv"), row.names = FALSE)
```

## Exercises

1.  Compare CD4 T naive with CD4 T memory. Which genes come up, and do
    they make sense?
2.  Run an enrichment analysis on the top 50 genes higher in CD14+
    monocytes, for example with `clusterProfiler::enrichGO`.
3.  Why do a few hundred cells against a thousand give tiny p values for
    almost any small difference? What does that say about relying on p
    values alone?
