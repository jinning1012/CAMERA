# CAMERA

CAMERA is an R package for single-cell RNA-seq cell annotation and clustering. It provides a raw-count workflow for  graph-based subclustering, detecting uniquely expressed marker genes, scoring known marker sets, and predicting cell types.

## Main Features

- Build nearest-neighbor/SNN graphs and run iterative clustering through the C++ backend.
- Detect unique marker genes for each input cluster.
- Combine pairwise differential-expression evidence with Cauchy p-value combination.
- Score candidate marker genes by differential-expression evidence and expression percentage.
- Predict cell types from user-provided marker lists.
- Add or update marker-based prediction on an existing CAMERA result.

## Requirements

The package declares these main R dependencies:

- `R >= 4.0.0`
- `Rcpp`, `RcppEigen`, `RcppProgress`
- `Matrix`, `methods`, `stats`, `utils`
- `igraph`, `dplyr`, `logistf`, `parallel`, `presto`
- `Seurat`, `SeuratObject`, `RcppAnnoy`, `future`, `future.apply`
- `ggplot2`, `ComplexHeatmap`, `circlize`, `RColorBrewer`, `grid`
- `doParallel`, `foreach`, `stringr`

The C++ clustering backend requires a working C++17 compiler.

## Installation

From a local source checkout:

```r
install.packages(c(
  "Matrix", "dplyr", "igraph", "logistf", "presto",
  "Seurat", "SeuratObject", "RcppAnnoy", "future", "future.apply",
  "ggplot2", "ComplexHeatmap", "circlize", "RColorBrewer",
  "doParallel", "foreach", "stringr"
))

devtools::install_github("jinning1012/CAMERA")
```

Then load:

```r
library(CAMERA)
```

## Input Format

Most CAMERA marker functions expect:

- `counts`: a raw count matrix with genes as rows and cells as columns.
- `rownames(counts)`: gene names.
- `colnames(counts)`: cell names.
- `cluster.id`: a vector of cluster labels, length equal to `ncol(counts)`.
- `sample.id`: an optional sample or batch vector, length equal to `ncol(counts)`.
- `markers`: a named list of known marker genes, where each list name is a cell type.

## Quick Example With Simulated Data

```r
library(CAMERA)

set.seed(1)

counts <- matrix(rpois(60 * 18, lambda = 2), nrow = 60, ncol = 18)
rownames(counts) <- paste0("Gene", seq_len(nrow(counts)))
colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))

cluster.id <- rep(c("ClusterA", "ClusterB", "ClusterC"), each = 6)
sample.id <- rep(c("Sample1", "Sample2"), length.out = ncol(counts))

markers <- list(
  TypeA = c("Gene1", "Gene2", "Gene3"),
  TypeB = c("Gene10", "Gene11", "Gene12"),
  TypeC = c("Gene20", "Gene21", "Gene22")
)

res <- camera(
  object = counts,
  cluster.id = cluster.id,
  sample.id = sample.id,
  markers = markers,
  min.ccells = 2,
  max.genes = Inf,
  mod = "all",
  num.core = 1,
  verbose = TRUE
)

res$metadata
res$prediction
res$ude
```

Notes:

- Use at least three clusters for `camera()`.
- Use at least 20 genes after filtering.
- Use `num.core = 1` while debugging.
- Set `mod = "all"` to skip the preliminary cluster-combination step.

## Core Functions

### `camera()`

Runs the main marker-detection and optional cell-type prediction workflow.

```r
res <- camera(
  object = counts,
  cluster.id = cluster.id,
  sample.id = sample.id,
  markers = markers,
  max.genes = 100,
  min.ccells = 10,
  up.thr = 0.9,
  num.core = 1
)
```

Returns a list containing marker genes, metadata, model fits, and, when markers are supplied, prediction scores and marker overlaps.

### `FindAllUniqueMarkers()`

Runs pairwise Firth logistic regression across clusters and combines p-values for each cluster.

```r
model_fits <- FindAllUniqueMarkers(
  data.use = log1p(counts),
  sample.id = sample.id,
  cluster.id = cluster.id,
  up.thr = 0.9,
  num.core = 1
)
```


### `AddMarkers()`

Adds marker-based predictions to an existing CAMERA result that already contains `ModelFits` with `genescore`.

```r
res2 <- AddMarkers(res, markers)
res2$metadata
```


### `pairwise_de()`

Runs pairwise linear or logistic regression as an alternative marker model.

```r
de_linear <- pairwise_de(
  data = log1p(counts),
  cluster.id = cluster.id,
  sample.id = sample.id,
  test = "linear",
  num.core = 1
)
```

### `camera_cluster()`

Runs the full clustering workflow: Seurat preprocessing, PCA, UMAP, iterative clustering, and cluster merging.

```r
cluster_res <- camera_cluster(
  counts = counts,
  sample_info = sample.id,
  nfeatures = 2000,
  npcs = 20,
  loop.max = 5,
  k = 20,
  min.cells = 50,
  min.de = 20
)
```

The output is a data frame with cell IDs, optional sample IDs, UMAP coordinates, iterative cluster labels, and final cluster labels.


## Plotting Helpers

```r
p1 <- PlotModelScore(res)
p2 <- PlotMarkerExpr(res, counts, ntop = 3)
```

`PlotModelScore()` returns a ggplot object. `PlotMarkerExpr()` returns a ComplexHeatmap object.

## Suggested Minimal Workflow

```r
library(CAMERA)

res <- camera(
  object = counts,
  cluster.id = cluster.id,
  sample.id = sample.id,
  markers = NULL,
  max.genes = Inf,
  min.ccells = 5,
  mod = "all",
  num.core = 1
)

res$ude
res$ModelScores
res$prediction
```

## Troubleshooting

- If `camera()` reports too few genes, increase `max.genes`, lower `lfc`, or verify that the input matrix has enough expressed genes.
- If `camera()` reports too few clusters, provide at least three clusters.
- If marker prediction returns `* Loss of match *`, check whether marker gene capitalization matches the expression matrix row names.
- If C++ clustering functions fail to load, reinstall the package from source on the target machine.
- If `logistf` or `presto` is missing, install them before running the main CAMERA workflow.
