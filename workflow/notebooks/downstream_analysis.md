Downstream Analysis of Stellarscope Output
================

- [Overview](#overview)
- [Setup](#setup)
- [Standard Seurat Processing with CG + TE
  Features](#standard-seurat-processing-with-cg--te-features)
  - [UMAP visualization](#umap-visualization)
  - [TE contribution to the feature
    space](#te-contribution-to-the-feature-space)
- [Locus-Specific TE Expression](#locus-specific-te-expression)
  - [Top expressed TE loci](#top-expressed-te-loci)
  - [Locus-specific expression within a single HERV
    subfamily](#locus-specific-expression-within-a-single-herv-subfamily)
- [TEs as Cluster Markers](#tes-as-cluster-markers)
  - [Differential expression testing](#differential-expression-testing)
  - [TE marker visualization](#te-marker-visualization)
- [Summary](#summary)

# Overview

This notebook demonstrates downstream analysis of a merged canonical
gene (CG) and transposable element (TE) count matrix produced by
Stellarscope. Using a publicly available human subcutaneous adipose
tissue (hSAT) snRNA-seq sample, we show that:

1.  Stellarscope output integrates with standard Seurat workflows
2.  TE expression is **locus-specific**: different loci from the same
    family show distinct expression patterns
3.  Individual TE loci serve as **cluster markers**

# Setup

Load required packages. We use Seurat for single-cell analysis and
patchwork for combining multi-panel plots.

``` r
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
theme_set(theme_minimal(base_size = 12))
```

We define two helper functions used throughout the notebook:
`get_label_coords` computes the median UMAP position of each cluster for
label placement, and `labeled_featureplot` generates FeaturePlots with
cluster labels overlaid on every panel, we do this because Seurat’s
default `FeaturePlot` does not label clusters.

``` r
get_label_coords <- function(obj, group.by = "seurat_clusters") {
  umap_coords <- Embeddings(obj, "umap")
  meta <- obj@meta.data
  data.frame(
    label = as.character(meta[[group.by]]),
    UMAP_1 = umap_coords[, 1],
    UMAP_2 = umap_coords[, 2]
  ) %>%
    group_by(label) %>%
    summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
}

labeled_featureplot <- function(obj, features, label_df, ncol = 3,
                                pt.size = 0.2, label.size = 2.5) {
  plots <- lapply(features, function(f) {
    FeaturePlot(obj, features = f, pt.size = pt.size, order = TRUE) +
      scale_color_viridis_c() +
      geom_text_repel(data = label_df,
                      aes(x = UMAP_1, y = UMAP_2, label = label),
                      size = label.size, color = "black", fontface = "bold",
                      bg.color = "white", bg.r = 0.15,
                      max.overlaps = 20, seed = 42,
                      inherit.aes = FALSE) +
      theme(plot.title = element_text(size = 10))
  })
  wrap_plots(plots, ncol = ncol)
}
```

Load the Seurat object created in the previous step. This object
contains the merged CG+TE count matrix produced by Stellarscope, with
features annotated as either CG or TE in the feature metadata.

``` r
seurat_obj <- readRDS("results/downstream/hSAT_pseudobulk.exclusive.CGTE_seurat.rds")
feat_meta <- seurat_obj[["RNA"]]@meta.data

cat("Seurat object:", ncol(seurat_obj), "cells,", nrow(seurat_obj), "features\n")
```

    ## Seurat object: 7798 cells, 38623 features

``` r
cat("Feature types:\n")
```

    ## Feature types:

``` r
print(table(feat_meta$feature_type))
```

    ## 
    ##    CG    TE 
    ## 26039 12571

Build separate lists of TE and CG feature names. These lists are used
later to classify markers and subset expression matrices.

``` r
te_features <- feat_meta %>% filter(feature_type == "TE") %>% pull(gene_name)
cg_features <- feat_meta %>% filter(feature_type == "CG") %>% pull(gene_name)
cat("TE features:", length(te_features), "(all in RNA assay:",
    sum(te_features %in% rownames(seurat_obj[["RNA"]])), ")\n")
```

    ## TE features: 12571 (all in RNA assay: 12571 )

``` r
cat("CG features:", length(cg_features), "\n")
```

    ## CG features: 26039

# Standard Seurat Processing with CG + TE Features

Stellarscope’s merged count matrix is fully compatible with standard
Seurat workflows. Below we perform a typical processing pipeline
(i.e. normalization, dimensionality reduction, clustering) using both CG
and TE features together. No special handling is required for TE
features.

We first normalize the RNA assay with `NormalizeData`. This
log-normalized layer is used later for plotting TE expression, since
SCTransform retains only variable features in its corrected counts. We
then apply SCTransform for variance-stabilized normalization, run PCA,
build a shared nearest-neighbor graph, cluster with the Louvain
algorithm, and compute a UMAP embedding.

``` r
DefaultAssay(seurat_obj) <- "RNA"
seurat_obj <- NormalizeData(seurat_obj)

seurat_obj <- SCTransform(seurat_obj, verbose = FALSE)

seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
```

    ## Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
    ## 
    ## Number of nodes: 7798
    ## Number of edges: 299213
    ## 
    ## Running Louvain algorithm...
    ## Maximum modularity in 10 random starts: 0.9022
    ## Number of communities: 12
    ## Elapsed time: 0 seconds

``` r
seurat_obj <- RunUMAP(seurat_obj, dims = 1:30)
```

## UMAP visualization

Visualize the unsupervised clusters. The UMAP was computed using both CG
and TE features, and produces well-separated clusters consistent with
expected biological heterogeneity in adipose tissue

``` r
DimPlot(seurat_obj, group.by = "seurat_clusters",
        label = TRUE, label.size = 5, pt.size = 0.3) +
  ggtitle("Unsupervised Clustering (CG + TE Features)") +
  theme(legend.position = "none")
```

![](results/downstream/figures/umap-clusters-1.png)<!-- -->

## TE contribution to the feature space

Check how many of the top variable features selected by SCTransform are
TE loci. A substantial TE fraction indicates that TEs contribute to
transcriptional heterogeneity across cells.

``` r
var_features <- VariableFeatures(seurat_obj)
var_te <- var_features[var_features %in% te_features]

cat("Variable features (SCTransform):", length(var_features), "\n")
```

    ## Variable features (SCTransform): 3000

``` r
cat("  of which are TEs:", length(var_te), "\n")
```

    ##   of which are TEs: 1009

``` r
cat("  TE percentage:", round(100 * length(var_te) / length(var_features), 1), "%\n")
```

    ##   TE percentage: 33.6 %

``` r
if (length(var_te) > 0) {
  cat("\nExample variable TE features:\n")
  print(head(var_te, 20))
}
```

    ## 
    ## Example variable TE features:
    ##  [1] "L1FLnI-6p25.1l"   "L1FLnI-6p25.1m"   "L1FLnI-9q21.12f"  "L1FLnI-2q13d"    
    ##  [5] "L1FLnI-12p13.31b" "L1FLnI-13q14.2r"  "L1FLnI-5q15p"     "L1FLnI-4q24k"    
    ##  [9] "L1FLnI-9q21.11d"  "L1FLnI-5q12.1h"   "L1FLnI-2q24.2r"   "HERVP71A-1p31.1a"
    ## [13] "L1FLnI-Xq21.1gb"  "L1FLnI-6p25.1k"   "L1FLnI-7p14.3a"   "L1FLnI-3p24.3ka" 
    ## [17] "L1FLnI-1q31.3g"   "L1FLnI-1q44l"     "L1FLnI-3p24.3na"  "L1FLnI-3q25.31i"

# Locus-Specific TE Expression

A key insight enabled by Stellarscope is that **individual TE loci from
the same family show distinct expression patterns** across clusters.
Family-level aggregation obscures this biologically meaningful
variation.

## Top expressed TE loci

Rank all TE loci by total normalized expression across cells to identify
the most abundantly expressed TEs in this dataset.

``` r
DefaultAssay(seurat_obj) <- "RNA"
te_expr <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")[
  te_features[te_features %in% rownames(seurat_obj[["RNA"]])], , drop = FALSE]
te_total <- sort(rowSums(te_expr), decreasing = TRUE)

cat("Top 20 most expressed TE loci:\n")
```

    ## Top 20 most expressed TE loci:

``` r
print(head(te_total, 20))
```

    ##  MER101-16p12.2a     L1FLnI-1p33a HUERSP3B-Xq13.2b L1FLnI-14q23.1ba 
    ##        12119.024         9253.147         9082.607         8385.102 
    ##  L1FLnI-1p31.1ab  L1FLnI-3p24.3cb  L1FLnI-5p13.1da     L1FLnI-6q13i 
    ##         8371.484         8209.360         7997.984         7866.154 
    ##   L1FLnI-1p32.3e L1FLnI-10q23.31a L1FLnI-10p11.22u  L1FLnI-10q22.2e 
    ##         7534.585         7020.894         6984.586         6448.229 
    ##   L1FLnI-7p22.1f     L1FLnI-5p12a   L1FLnI-2q31.2o    L1FLnI-11q11t 
    ##         6369.335         6303.067         6295.069         6242.069 
    ##   L1FLnI-9p24.3k   L1FLnI-1q32.2g  L1FLnI-7q31.1wa   L1FLnI-2p13.2a 
    ##         6125.798         6111.327         5977.283         5802.818

``` r
top_te <- names(te_total)[1:6]
```

Visualize the spatial expression of the six most expressed TE loci on
the UMAP. Each locus shows a distinct pattern: some are broadly
expressed, others are restricted to specific clusters.

``` r
label_coords <- get_label_coords(seurat_obj)
labeled_featureplot(seurat_obj, top_te, label_coords)
```

![](results/downstream/figures/featureplot-top-te-1.png)<!-- -->

A Seurat DotPlot provides a complementary quantitative view, showing
both the average expression level (color) and the fraction of cells
expressing each locus (dot size) across all clusters.

``` r
Idents(seurat_obj) <- "seurat_clusters"
DotPlot(seurat_obj, features = top_te, assay = "RNA") +
  coord_flip() +
  ggtitle("Top Expressed TE Loci Across Clusters") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
```

![](results/downstream/figures/dotplot-top-te-1.png)<!-- -->

## Locus-specific expression within a single HERV subfamily

To demonstrate why resolution at the locus level matters, we compare
three loci from the same HERVW subfamily. If all HERVW loci behaved
identically, family-level aggregation would be sufficient, but they do
not.

``` r
hervw_showcase <- c("HERVW-6q24.2a", "HERVW-8q12.3b", "HERVW-10q24.1")
labeled_featureplot(seurat_obj, hervw_showcase, label_coords)
```

![](results/downstream/figures/hervw-loci-1.png)<!-- -->

``` r
DotPlot(seurat_obj, features = hervw_showcase, assay = "RNA") +
  coord_flip() +
  ggtitle("HERVW Subfamily: Same Family, Different Cluster Patterns") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
```

![](results/downstream/figures/hervw-dotplot-1.png)<!-- -->

Despite belonging to the same HERVW subfamily, these three loci show
enrichment in distinct clusters. Aggregating them into a single “HERVW”
family level count would collapse these distinct expression patterns
into one, underscoring the importance of the locus-specific
quantifications that Stellarscope provides.

# TEs as Cluster Markers

## Differential expression testing

We next ask whether individual TE loci are statistically significant
markers of clusters. We use Seurat’s `FindAllMarkers` with Wilcoxon rank
sum tests to identify genes and TEs enriched in each cluster relative to
all other clusters. Before testing `PrepSCTFindMarkers` is used to
correct the SCTransform counts for differences in sequencing depth
across clusters.

``` r
Idents(seurat_obj) <- "seurat_clusters"
DefaultAssay(seurat_obj) <- "SCT"
seurat_obj <- PrepSCTFindMarkers(seurat_obj)

all_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE,
                              min.pct = 0.1, logfc.threshold = 0.25,
                              test.use = "wilcox", verbose = FALSE)

all_markers$feature_type <- ifelse(all_markers$gene %in% te_features, "TE", "CG")
sig_markers <- all_markers %>% filter(p_val_adj < 0.05)

cat("Significant markers by feature type:\n")
```

    ## Significant markers by feature type:

``` r
print(table(sig_markers$feature_type))
```

    ## 
    ##   CG   TE 
    ## 6745 2112

``` r
cat("\nTE markers per cluster:\n")
```

    ## 
    ## TE markers per cluster:

``` r
print(sig_markers %>% filter(feature_type == "TE") %>%
        count(cluster) %>% arrange(as.numeric(as.character(cluster))))
```

    ##    cluster   n
    ## 1        0 472
    ## 2        1 148
    ## 3        2  77
    ## 4        3  53
    ## 5        4 550
    ## 6        5 217
    ## 7        6  67
    ## 8        7 294
    ## 9        8  31
    ## 10       9  11
    ## 11      10  39
    ## 12      11 153

Display the top 3 TE markers for each cluster ranked by log2 fold change

``` r
cat("Top 3 TE markers per cluster:\n")
```

    ## Top 3 TE markers per cluster:

``` r
top_te_markers <- sig_markers %>%
  filter(feature_type == "TE") %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 3) %>%
  ungroup()

print(top_te_markers %>%
        select(cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj) %>%
        as.data.frame())
```

    ##    cluster             gene avg_log2FC pct.1 pct.2     p_val_adj
    ## 1        0  L1FLnI-19q13.2i   2.721752 0.104 0.017  1.580054e-60
    ## 2        0   L1FLnI-3q26.2c   2.523769 0.147 0.027  1.186172e-80
    ## 3        0   L1FLnI-9p24.3f   2.499448 0.608 0.124  0.000000e+00
    ## 4        1   L1FLnI-6p25.1n   4.960375 0.383 0.019  0.000000e+00
    ## 5        1   L1FLnI-6p25.1l   4.908596 0.722 0.053  0.000000e+00
    ## 6        1   L1FLnI-6p25.1m   4.874381 0.597 0.043  0.000000e+00
    ## 7        2   L1FLnI-3p26.1x   4.008271 0.107 0.006 7.495499e-100
    ## 8        2   L1FLnI-5q23.1z   3.613280 0.117 0.011  2.109560e-87
    ## 9        2   L1FLnI-1q31.3h   3.610977 0.162 0.019 8.106067e-108
    ## 10       3   L1FLnI-2q23.3v   5.924208 0.129 0.002 3.961460e-164
    ## 11       3   L1FLnI-2q23.3t   5.116853 0.115 0.004 2.274045e-129
    ## 12       3  L1FLnI-13q33.1a   4.147550 0.191 0.012 5.589629e-171
    ## 13       4  L1FLnI-6q16.3ga   4.433620 0.708 0.051  0.000000e+00
    ## 14       4  L1FLnI-6q16.3ea   4.413817 0.785 0.065  0.000000e+00
    ## 15       4  L1FLnI-6q16.3ha   4.396628 0.749 0.058  0.000000e+00
    ## 16       5  L1FLnI-11p14.3c   6.110123 0.130 0.002 1.671921e-157
    ## 17       5  L1FLnI-11p15.1x   5.648967 0.105 0.002 4.187761e-119
    ## 18       5   L1FLnI-7q31.2h   5.509207 0.192 0.005 3.593659e-209
    ## 19       6     L1FLnI-2q13d   6.312117 0.315 0.009  0.000000e+00
    ## 20       6   L1FLnI-2p25.3f   6.290783 0.184 0.003 2.684388e-227
    ## 21       6  HERVL-12p13.31a   5.744482 0.190 0.003 7.276898e-232
    ## 22       7   L1FLnI-1p21.3k   1.696247 0.106 0.032  3.410405e-12
    ## 23       7  L1FLnI-11q14.2l   1.474456 0.102 0.036  1.333199e-07
    ## 24       7  L1FLnI-18q12.3w   1.417123 0.132 0.048  2.753692e-10
    ## 25       8 L1FLnI-10q11.22a   5.518454 0.145 0.003 3.539986e-151
    ## 26       8  L1FLnI-Xq21.1gb   5.487522 0.404 0.013  0.000000e+00
    ## 27       8  L1FLnI-Xq21.1eb   5.285531 0.174 0.005 9.471436e-171
    ## 28       9  L1FLnI-3q25.31i   6.522987 0.372 0.006  0.000000e+00
    ## 29       9 L1FLnI-11q22.1ja   5.503388 0.138 0.004 4.606835e-120
    ## 30       9  L1FLnI-14q24.2i   4.864496 0.171 0.006 7.921999e-131
    ## 31      10     L1FLnI-1q44l   6.838129 0.620 0.008  0.000000e+00
    ## 32      10   L1FLnI-2q12.1b   6.458289 0.351 0.004  0.000000e+00
    ## 33      10  L1FLnI-4q21.21h   6.309122 0.257 0.003 4.329434e-261
    ## 34      11   L1FLnI-5q12.1k  10.627013 0.184 0.000 3.141345e-307
    ## 35      11     HERVW-5q12.1   9.475010 0.163 0.000 7.334978e-242
    ## 36      11  L1FLnI-15q13.2c   6.583801 0.612 0.007  0.000000e+00

## TE marker visualization

Visualization of the top TE marker for each of three clusters on the
UMAP. Each panel shows the expression of a single TE locus, confirming
that individual TEs carry cluster-specific transcriptional signatures.

``` r
DefaultAssay(seurat_obj) <- "RNA"

best_te <- sig_markers %>%  
  filter(feature_type == "TE") %>%  
  group_by(cluster) %>%  
  slice_max(avg_log2FC, n = 1) %>%  
  ungroup() %>%  
  distinct(gene, .keep_all = TRUE) %>%  
  head(3)

labeled_featureplot(seurat_obj, best_te$gene, label_coords, label.size = 2)  
```

![](results/downstream/figures/te-marker-featureplot-1.png)<!-- -->

A DotPlot of the top 3 TE markers per cluster provides an overview of TE
marker specificity.

``` r
te_for_dot <- sig_markers %>%
  filter(feature_type == "TE") %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 3) %>%
  ungroup()

DotPlot(seurat_obj, features = unique(te_for_dot$gene), assay = "RNA") +
  coord_flip() +
  ggtitle("Top TE Markers per Cluster") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 7))
```

![](results/downstream/figures/te-marker-dotplot-1.png)<!-- -->

Specific TE loci emerge as statistically significant markers of
single-cell RNA-seq clusters, with effect sizes comparable to canonical
gene markers.

# Summary

This notebook demonstrates three capabilities enabled by Stellarscope
results:

1.  **Seamless integration**: The merged CG+TE count matrix works
    directly with standard single-cell RNA-seq analysis workflows.

2.  **Locus-specific resolution matters**: Loci from the same TE
    subfamily show distinct expression patterns across clusters.
    Family-level aggregation obscures this.

3.  **TEs as cluster markers**: Individual TE loci are differentially
    expressed between clusters and emerge as statistically significant
    markers alongside canonical genes.

``` r
write.csv(sig_markers, "results/downstream/all_markers.csv", row.names = FALSE)
saveRDS(seurat_obj, "results/downstream/hSAT_processed.rds")
```

``` r
sessionInfo()
```

    ## R version 4.5.1 (2025-06-13)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS Tahoe 26.4
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/New_York
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] future_1.67.0      patchwork_1.3.1    ggrepel_0.9.6      ggplot2_3.5.2     
    ## [5] dplyr_1.1.4        Seurat_5.4.0       SeuratObject_5.1.0 sp_2.2-0          
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] RColorBrewer_1.1-3          rstudioapi_0.17.1          
    ##   [3] jsonlite_2.0.0              magrittr_2.0.3             
    ##   [5] spatstat.utils_3.1-5        farver_2.1.2               
    ##   [7] rmarkdown_2.29              vctrs_0.6.5                
    ##   [9] ROCR_1.0-11                 DelayedMatrixStats_1.30.0  
    ##  [11] spatstat.explore_3.5-2      htmltools_0.5.8.1          
    ##  [13] S4Arrays_1.8.1              SparseArray_1.8.1          
    ##  [15] sctransform_0.4.2           parallelly_1.45.1          
    ##  [17] KernSmooth_2.23-26          htmlwidgets_1.6.4          
    ##  [19] ica_1.0-3                   plyr_1.8.9                 
    ##  [21] plotly_4.11.0               zoo_1.8-14                 
    ##  [23] igraph_2.1.4                mime_0.13                  
    ##  [25] lifecycle_1.0.4             pkgconfig_2.0.3            
    ##  [27] Matrix_1.7-3                R6_2.6.1                   
    ##  [29] fastmap_1.2.0               GenomeInfoDbData_1.2.14    
    ##  [31] MatrixGenerics_1.20.0       fitdistrplus_1.2-4         
    ##  [33] shiny_1.11.1                digest_0.6.37              
    ##  [35] S4Vectors_0.46.0            tensor_1.5.1               
    ##  [37] RSpectra_0.16-2             irlba_2.3.5.1              
    ##  [39] GenomicRanges_1.60.0        beachmat_2.24.0            
    ##  [41] labeling_0.4.3              progressr_0.15.1           
    ##  [43] spatstat.sparse_3.1-0       httr_1.4.7                 
    ##  [45] polyclip_1.10-7             abind_1.4-8                
    ##  [47] compiler_4.5.1              withr_3.0.2                
    ##  [49] fastDummies_1.7.5           MASS_7.3-65                
    ##  [51] DelayedArray_0.34.1         tools_4.5.1                
    ##  [53] lmtest_0.9-40               httpuv_1.6.16              
    ##  [55] future.apply_1.20.0         goftest_1.2-3              
    ##  [57] glmGamPoi_1.20.0            glue_1.8.0                 
    ##  [59] nlme_3.1-168                promises_1.3.3             
    ##  [61] grid_4.5.1                  Rtsne_0.17                 
    ##  [63] cluster_2.1.8.1             reshape2_1.4.4             
    ##  [65] generics_0.1.4              gtable_0.3.6               
    ##  [67] spatstat.data_3.1-6         tidyr_1.3.1                
    ##  [69] data.table_1.17.8           XVector_0.48.0             
    ##  [71] BiocGenerics_0.54.0         spatstat.geom_3.5-0        
    ##  [73] RcppAnnoy_0.0.22            RANN_2.6.2                 
    ##  [75] pillar_1.11.0               stringr_1.5.1              
    ##  [77] limma_3.64.3                spam_2.11-1                
    ##  [79] RcppHNSW_0.6.0              later_1.4.2                
    ##  [81] splines_4.5.1               lattice_0.22-7             
    ##  [83] survival_3.8-3              deldir_2.0-4               
    ##  [85] tidyselect_1.2.1            miniUI_0.1.2               
    ##  [87] pbapply_1.7-4               knitr_1.50                 
    ##  [89] gridExtra_2.3               IRanges_2.42.0             
    ##  [91] SummarizedExperiment_1.38.1 scattermore_1.2            
    ##  [93] stats4_4.5.1                xfun_0.52                  
    ##  [95] Biobase_2.68.0              statmod_1.5.0              
    ##  [97] matrixStats_1.5.0           stringi_1.8.7              
    ##  [99] UCSC.utils_1.4.0            lazyeval_0.2.2             
    ## [101] yaml_2.3.10                 evaluate_1.0.4             
    ## [103] codetools_0.2-20            tibble_3.3.0               
    ## [105] cli_3.6.5                   uwot_0.2.3                 
    ## [107] xtable_1.8-4                reticulate_1.43.0          
    ## [109] Rcpp_1.1.0                  GenomeInfoDb_1.44.1        
    ## [111] globals_0.18.0              spatstat.random_3.4-1      
    ## [113] png_0.1-8                   spatstat.univar_3.1-4      
    ## [115] parallel_4.5.1              presto_1.0.0               
    ## [117] dotCall64_1.2               sparseMatrixStats_1.20.0   
    ## [119] listenv_0.9.1               viridisLite_0.4.2          
    ## [121] scales_1.4.0                ggridges_0.5.6             
    ## [123] purrr_1.1.0                 crayon_1.5.3               
    ## [125] rlang_1.1.6                 cowplot_1.2.0
