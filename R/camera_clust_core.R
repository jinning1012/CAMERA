#' @useDynLib CAMERA, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL


# CAMERA clustering core functions.
# C++ routines are registered through Rcpp when the package is installed.

`%||%` <- function(lhs, rhs) {
  if (!is.null(lhs)) lhs else rhs
}

# ==============================================================================
# CAMERA Core Clustering Functions
# ==============================================================================


# ------------------------------------------------------------------------------
# 1. Class Definitions (必需的基础类)
# ------------------------------------------------------------------------------
Neighbor <- setClass(
  Class = 'Neighbor',
  slots = c(nn.idx = 'matrix', nn.dist = 'matrix', alg.idx = 'ANY', alg.info = 'list', cell.names = 'character')
)

WebGraph <- setClass(
  Class = 'WebGraph', contains = "dgCMatrix", slots = list(assay.used = 'character')
)

# ------------------------------------------------------------------------------
# 2. KNN & Graph Construction
# ------------------------------------------------------------------------------
AnnoyBuildIndex <- function(data, metric = "euclidean", n.trees = 50) {
  f <- ncol(x = data)
  a <- switch(
    EXPR = metric,
    "euclidean" =  new(Class = RcppAnnoy::AnnoyEuclidean, f),
    "cosine" = new(Class = RcppAnnoy::AnnoyAngular, f),
    "manhattan" = new(Class = RcppAnnoy::AnnoyManhattan, f),
    "hamming" = new(Class = RcppAnnoy::AnnoyHamming, f),
    stop ("Invalid metric")
  )
  for (ii in seq(nrow(x = data))) { a$addItem(ii - 1, data[ii, ]) }
  a$build(n.trees)
  return(a)
}

AnnoySearch <- function(index, query, k, search.k = -1, include.distance = TRUE) {
  n <- nrow(x = query)
  idx <- matrix(nrow = n,  ncol = k)
  dist <- matrix(nrow = n, ncol = k)
  convert <- methods::is(index, "Rcpp_AnnoyAngular")
  
  if (!inherits(x = future::plan(), what = "multicore")) {
    oplan <- future::plan(strategy = "sequential")
    on.exit(future::plan(oplan), add = TRUE)
  }
  
  res <- future.apply::future_lapply(X = 1:n, FUN = function(x) {
    res <- index$getNNsByVectorList(query[x, ], k, search.k, include.distance)
    if (convert) res$dist <- 0.5 * (res$dist * res$dist)
    list(res$item + 1, res$distance)
  })
  
  for (i in 1:n) {
    idx[i, ] <- res[[i]][[1]]
    if (include.distance) dist[i, ] <- res[[i]][[2]]
  }
  return(list(nn.idx = idx, nn.dists = dist))
}

AnnoyNN <- function(data, query = data, metric = "euclidean", n.trees = 50, k, search.k = -1, include.distance = TRUE, index = NULL) {
  idx <- index %||% AnnoyBuildIndex(data = data, metric = metric, n.trees = n.trees)
  nn <- AnnoySearch(index = idx, query = query, k = k, search.k = search.k, include.distance = include.distance)
  nn$idx <- idx
  nn$alg.info <- list(metric = metric, ndim = ncol(x = data))
  return(nn)
}

NNHelper <- function(data, query = data, k, method, cache.index = FALSE, ...) {
  args <- as.list(x = sys.frame(which = sys.nframe()))
  args <- c(args, list(...))
  results <- do.call(what = 'AnnoyNN', args = args[intersect(names(args), names(formals(AnnoyNN)))])
  n.ob <- new(Class = 'Neighbor', nn.idx = results$nn.idx, nn.dist = results$nn.dists, alg.info = results$alg.info %||% list(), cell.names = rownames(query))
  if (isTRUE(cache.index) && !is.null(results$idx)) slot(n.ob, "alg.idx") <- results$idx
  return(n.ob)
}

#' FindNeighborCells
#' @import Matrix 
FindNeighborCells <- function(object, k.param = 20, prune.SNN = 1/15, nn.method = "annoy", n.trees = 50, annoy.metric = "euclidean", verbose = TRUE, ...) {
  if (is.null(dim(object))) object <- as.matrix(object)
  if (is.null(rownames(object))) stop("Provide rownames (cell names)")
  
  nn.ranked <- NNHelper(data = object, query = object, k = k.param, method = nn.method, n.trees = n.trees, metric = annoy.metric)
  indices <- slot(nn.ranked, "nn.idx")
  rownames(indices) <- slot(nn.ranked, "cell.names")
  
  j <- as.numeric(t(indices))
  i <- ((1:length(j)) - 1) %/% k.param + 1
  nn.matrix <- as(Matrix::sparseMatrix(i = i, j = j, x = 1, dims = c(nrow(object), nrow(object))), "WebGraph")
  rownames(nn.matrix) <- colnames(nn.matrix) <- rownames(object)
  
  snn.matrix <- ComputeSNN(nn_ranked = indices, prune = prune.SNN)
  rownames(snn.matrix) <- colnames(snn.matrix) <- rownames(object)
  
  return(list(nn = nn.matrix, snn = as(as(snn.matrix, "dgCMatrix"), "WebGraph")))
}

# ------------------------------------------------------------------------------
# 3. Clustering Engine
# ------------------------------------------------------------------------------
GroupSingletons <- function(ids, SNN, group.singletons = TRUE, verbose = TRUE) {
  singletons <- intersect(unique(ids), names(which(table(ids) == 1)))
  if (!group.singletons) {
    ids[ids %in% singletons] <- "singleton"
    return(ids)
  }
  cluster_names <- setdiff(as.character(unique(ids)), singletons)
  connectivity <- setNames(numeric(length(cluster_names)), cluster_names)
  
  for (i in singletons) {
    i.cells <- names(which(ids == i))
    for (j in cluster_names) {
      subSNN <- SNN[i.cells, names(which(ids == j))]
      connectivity[j] <- if (is.object(subSNN)) sum(subSNN) / (nrow(subSNN) * ncol(subSNN)) else mean(subSNN)
    }
    ids[i.cells] <- sample(names(connectivity[connectivity == max(connectivity, na.rm = T)]), 1)
  }
  return(ids)
}





#' Louvain Clustering on a Shared Nearest Neighbor Graph
#'
#' Perform Louvain community detection on a graph object, typically a shared
#' nearest neighbor graph constructed from low-dimensional cell embeddings. This
#' function is used internally by the iterative clustering workflow.
#'
#' @param object A graph-like object or adjacency matrix used for community
#'   detection. In the CAMERA clustering workflow, this is usually the SNN graph
#'   generated from the k-nearest-neighbor structure of cells.
#' @param modularity.fxn Integer. Modularity function used by the Louvain
#'   clustering backend. Default is \code{1}.
#' @param resolution Numeric. Resolution parameter controlling the granularity of
#'   the detected clusters. Larger values generally lead to more clusters.
#'   Default is \code{0.8}.
#' @param algorithm Integer. Clustering algorithm option passed to the underlying
#'   modularity optimization routine. Default is \code{1}.
#' @param n.start Integer. Number of random starts for modularity optimization.
#'   Default is \code{10}.
#' @param n.iter Integer. Number of iterations for each random start. Default is
#'   \code{10}.
#' @param random.seed Integer. Random seed used for reproducible clustering.
#'   Default is \code{0}.
#' @param verbose Logical. Whether to print progress messages. Default is
#'   \code{TRUE}.
#'
#' @return A vector of cluster labels for cells or graph nodes.
#'
#' @details
#' This function provides an internal wrapper for Louvain clustering. It is
#' primarily used after constructing a cell-cell SNN graph. The resolution
#' parameter controls the clustering scale, while \code{n.start} and
#' \code{n.iter} affect the stability and optimization of modularity-based
#' clustering.
#'
#' 
ClustLouvain <- function(object, modularity.fxn = 1, resolution = 0.8, algorithm = 1, n.start = 10, n.iter = 10, random.seed = 0, verbose = TRUE) {
  clustering.results <- data.frame(row.names = colnames(object))
  for (r in resolution) {
    ids <- RunModularityClusteringCpp(object, modularity.fxn, r, algorithm, n.start, n.iter, random.seed, verbose, '')
    names(ids) <- colnames(object)
    ids <- GroupSingletons(ids = ids, SNN = object, verbose = verbose)
    clustering.results[, paste0("res.", r)] <- factor(ids)
  }
  return(clustering.results)
}

# ------------------------------------------------------------------------------
# 4. Iterative & Consensus Logic (CAMERA core)
# ------------------------------------------------------------------------------
#' Iterative Clustering Based on kNN Graph and Marker Gene Detection
#'
#' Perform iterative cell clustering using a low-dimensional representation and
#' normalized gene expression matrix. In each iteration, the function identifies
#' candidate subclusters and evaluates whether the resulting clusters are
#' supported by sufficient cluster-specific marker genes. Clusters with enough
#' cells and sufficient marker evidence can be further subclustered in the next
#' iteration.
#'
#' @param pc_data A numeric matrix of low-dimensional cell embeddings, with cells
#'   as rows and principal components or other low-dimensional features as
#'   columns. This matrix is used to construct the k-nearest-neighbor graph for
#'   clustering.
#' @param norm_data A numeric matrix of normalized gene expression values, with
#'   cells as rows and genes as columns. This matrix is used to compute
#'   cluster-specific marker genes during the iterative clustering procedure.
#' @param loop.max Integer. Maximum number of iterative clustering rounds.
#'   Default is \code{5}.
#' @param k Integer. Number of nearest neighbors used for kNN graph construction.
#'   Default is \code{50}.
#' @param min.cells Integer. Minimum number of cells required for a cluster to be
#'   considered for the next round of subclustering. Default is \code{100}.
#' @param min.de Integer. Minimum number of cluster-specific marker genes required
#'   to keep or further evaluate a cluster. Default is \code{20}.
#' @param logfc Numeric. Minimum log fold-change threshold used for marker gene
#'   detection. Default is \code{0.25}.
#' @param verbose Logical. Whether to print progress messages during iterative
#'   clustering. Default is \code{TRUE}.
#'
#' @return A data frame containing the iterative clustering results from each iteration.
#' 
#' @export
MultipleClustering = function(pc_data, norm_data, loop.max = 5, k = 50, min.cells = 100, min.de = 20, logfc = 0.25, verbose = TRUE){
  ## the core function to update a given cluster
  step_update <- function(full.snn, ref_norm, cluster.id) {
    cluster.type = unique(as.character(cluster.id))
    output = c()
    
    for(i.type in cluster.type){
      sub.cell = names(cluster.id)[cluster.id == i.type]
      if(length(sub.cell) == 0) next
      
      if(verbose) cat("    Analyzing sub-cluster:", i.type, "with", length(sub.cell), "cells...\n")
      
      # 提取子图
      sub_mat <- full.snn[sub.cell, sub.cell]
      res.sub.graph = as(as(sub_mat, "dgCMatrix"), "WebGraph")
      
      flag_de_found = FALSE
      for(resolution in seq(0.1, 1, 0.1)){
        res.clust = ClustLouvain(object = res.sub.graph, resolution = resolution, verbose = F)
        membership = as.character(res.clust[,1])
        
        if(length(unique(membership)) > 1){
          cluster_ab = as.numeric(sort(table(membership), decreasing=T))
          if((cluster_ab[1]/cluster_ab[2]) < 20){
            
            wil_de = presto::wilcoxauc(ref_norm[, sub.cell, drop = F], membership)
            
            flag_de = all(sapply(sort(unique(membership)), function(m){
              sum(wil_de$group == m & wil_de$padj < 0.05 & wil_de$logFC >= logfc) >= min.de
            }))
            
            if(flag_de) {
              flag_de_found = TRUE
              break 
            }
          }
        }
      }
      
      if(flag_de_found) {
        fine_cluster = setNames(paste0(i.type, "--", membership), sub.cell)
      } else {
        # 如果不分裂，保持原样，而不是设为 NA
        fine_cluster = setNames(rep(i.type, length(sub.cell)), sub.cell)
      }
      output = c(output, fine_cluster)
    }
    return(output)
  }
  
  ### step1: initialize a basic neighborhood
  res.graph = FindNeighborCells(object = pc_data, k.param = k, verbose = F)
  full.snn = res.graph$snn
  all_cell_names = colnames(norm_data)
  
  ## recode the present clustering
  l0 = setNames(rep("0", length(all_cell_names)), all_cell_names)
  cluster_list = list()
  index_loop = 1
  while(index_loop <= loop.max){
    cat("## CAMERA Iterative Round", index_loop, "...\n")
    
    # 这里的 l1_res 只包含本轮参与计算的细胞
    l1_res = step_update(full.snn, norm_data, l0)
    
    ## check if valid subclustering updates
    if(identical(as.character(l1_res[names(l0)]), as.character(l0))) {
      cat("  No more valid splits found. Terminating.\n")
      break
    }
    
    # 构建本轮的全量标签（不参与分裂的保持上一轮的值）
    current_full_labels = setNames(rep(NA, length(all_cell_names)), all_cell_names)
    # 将上一轮的结果先填进去，再用本轮分裂的结果覆盖
    if(index_loop == 1) {
      current_full_labels = l1_res[match(all_cell_names, names(l1_res))]
    } else {
      current_full_labels = cluster_list[[index_loop-1]]
      current_full_labels[names(l1_res)] = l1_res
    }
    
    cluster_list[[paste0("Round", index_loop)]] = current_full_labels
    
    # 准备下一轮：找出本轮发生过分裂且细胞数足够的群
    split_counts = table(l1_res)
    keep_types = names(split_counts)[split_counts >= min.cells]
    
    if(length(keep_types) == 0) break
    
    l0 = l1_res[l1_res %in% keep_types]
    index_loop = index_loop + 1
  }
  
  # 【修正点3】: 结果整合
  # 如果连第一轮都没跑出来，给一个基础 Louvain
  if(length(cluster_list) == 0){
    res.clust = ClustLouvain(object = full.snn, resolution = 0.8, verbose = F)
    cluster_df = data.frame(Round1 = as.character(res.clust[,1]), row.names = rownames(res.clust))
  } else {
    cluster_df = as.data.frame(cluster_list)
    rownames(cluster_df) = all_cell_names
  }
  
  return(cluster_df)
}


#' Merge Highly Similar Clusters
#' 
#' This function identifies clusters with significant overlap in their top marker genes
#' and merges them into a single community using graph-based component analysis.
#' 
#' @param cluster.id A character vector or factor. The initial cluster assignments for each cell.
#' @param norm_data A normalized expression Matrix (log-transformed). Rows are genes and columns are cells.
#' @param similar.gene Integer. Number of top DE genes (ordered by logFC) to evaluate for each cluster. Default is 20.
#' @param similar.pct Numeric (0-1). The Jaccard-like similarity threshold for merging two clusters. Default is 0.7.
#' 
#' @return A character vector of updated cluster assignments after merging.
#' @import igraph
#' @export
#' 
#' 
CombineClustering <- function(cluster.id, 
                              norm_data, 
                              similar.gene = 20, 
                              similar.pct = 0.7) {
  message(paste0("    Input original clusters:",length(unique(as.character(cluster.id)))))
  # Calculate DE genes for each cluster using presto
  all_de <- presto::wilcoxauc(norm_data, cluster.id)
  
  # Extract top genes for each cluster
  unique_clusters <- unique(as.character(cluster.id))
  TopGenes_list <- lapply(unique_clusters, function(x) {
    all_de %>% 
      filter(group == x & padj < 0.05) %>% 
      arrange(desc(logFC)) %>% 
      head(similar.gene) %>% 
      pull(feature)
  })
  names(TopGenes_list) <- unique_clusters
  
  # Build adjacency matrix for merging
  n_clust <- length(unique_clusters)
  adj_matrix <- matrix(0, nrow = n_clust, ncol = n_clust)
  rownames(adj_matrix) <- colnames(adj_matrix) <- unique_clusters
  
  if(n_clust > 1) {
    comb_idx <- combn(unique_clusters, 2)
    for(i in 1:ncol(comb_idx)) {
      c1 <- comb_idx[1, i]; c2 <- comb_idx[2, i]
      overlap <- length(intersect(TopGenes_list[[c1]], TopGenes_list[[c2]]))
      if (overlap > (similar.gene * similar.pct)) {
        adj_matrix[c1, c2] <- 1
        adj_matrix[c2, c1] <- 1
      }
    }
  }
  
  # Find connected components for merging
  g <- igraph::graph_from_adjacency_matrix(adj_matrix, mode = "undirected")
  comp <- igraph::components(g)$membership
  
  new_labels <- as.character(comp[as.character(cluster.id)])
  names(new_labels) <- names(cluster.id)
  
  message(paste0("    Input original clusters:",length(unique(as.character(new_labels)))))
  
  return(new_labels)
}


#' CAMERA Main Pipeline: camera_cluster
#'
#' This function performs the complete CAMERA clustering workflow, including 
#' preprocessing, dimensional reduction, iterative sub-clustering, and cluster merging.
#' 
#' @param counts A raw count Matrix or dgCMatrix. Rows are genes and columns are cells.
#' @param sample_info A character vector of length equal to the number of columns in counts, 
#' indicating the sample origin of each cell. Default is NULL.
#' @param npcs Integer. Number of principal components to use for clustering and UMAP. Default is 20.
#' @param loop.max Integer. Maximum number of iterative rounds for sub-clustering. Default is 5.
#' @param k Integer. Number of nearest neighbors to search for SNN graph construction. Default is 50.
#' @param min.cells Integer. Minimum number of cells required in a cluster to attempt further sub-clustering. Default is 100.
#' @param min.de Integer. Minimum number of differentially expressed (DE) genes required to validate a new split. Default is 20.
#' @param logfc Numeric. Log-fold change threshold for DE gene detection. Default is 0.25.
#' @param similar.gene Integer. Number of top DE genes to consider when checking cluster similarity for merging. Default is 20.
#' @param similar.pct Numeric (0-1). Overlap percentage threshold of top DE genes to trigger cluster merging. Default is 0.7.
#' 
#' @return A data.frame containing cell IDs, sample IDs (if provided), UMAP coordinates, 
#' iterative labels (Round1, Round2...), and the final optimized cluster labels.
#' 
#' @import Seurat
#' @import SeuratObject
#' 
#' @export
#' 
#' 
camera_cluster <- function(counts, 
                           sample_info = NULL,
                           nfeatures = 2000, 
                           npcs = 30, 
                           loop.max = 5, 
                           k = 50, 
                           min.cells = 100, 
                           min.de = 20, 
                           logfc = 0.25, 
                           similar.gene = 20, 
                           similar.pct = 0.7) {
  
  if (!requireNamespace("Seurat", quietly = TRUE)) stop("Package \"Seurat\" is required for camera_cluster().")
  ## 1. check input
  if (!is.null(sample_info) && length(sample_info) != ncol(counts)) {
    stop("Length of sample_info must match the number of cells (columns in counts).")
  }

  
  ## 2. preprocess
  message(">>> Step 1: Initializing Seurat Object & Preprocessing...")
  obj <- Seurat::CreateSeuratObject(counts = counts)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj <- Seurat::FindVariableFeatures(obj, nfeatures = nfeatures, verbose = FALSE)
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  obj <- Seurat::RunPCA(obj, npcs = npcs, verbose = FALSE)
  
  message(">>> Step 2: Running UMAP...")
  obj <- Seurat::RunUMAP(obj, dims = 1:npcs, verbose = FALSE)
  
  data_pc <- obj@reductions$pca@cell.embeddings
  umap_coords <- obj@reductions$umap@cell.embeddings
  norm_data <- SeuratObject::LayerData(obj, layer = "data")
  
  # 3. Iterative clustering
  message(">>> Step 3: Running MultipleClustering...")
  multi_res <- MultipleClustering(pc_data = data_pc[, 1:npcs], 
                                  norm_data = norm_data, 
                                  loop.max = loop.max,
                                  k = k,
                                  min.cells = min.cells,
                                  min.de = min.de,
                                  logfc = logfc)
  
  # 4. Merge similar clusters
  message(">>> Step 4: Combining similar clusters...")
  multi_round_id <- multi_res[, ncol(multi_res)]
  combine_cluster <- CombineClustering(cluster.id = multi_round_id, 
                                       norm_data = norm_data, 
                                       similar.gene = similar.gene, 
                                       similar.pct = similar.pct)
  
  # 将合并后的 label 转换为连续数字编号 (基于大小排序)
  final_cluster <- as.character(as.numeric(factor(combine_cluster, 
                                                  levels = names(sort(table(combine_cluster), decreasing = TRUE)))))
  
  # 5. output
  message(">>> Step 5: Formatting Output...")
  out_df <- data.frame(cell.id = colnames(counts),stringsAsFactors = FALSE)
  # 注入样本信息
  if (!is.null(sample_info)) {out_df$sample.id <- sample_info}
  out_df$UMAP_1 <- umap_coords[, 1]
  out_df$UMAP_2 <- umap_coords[, 2]
  out_df <- cbind(out_df, multi_res, final_cluster = final_cluster)
  
  message(">>> Pipeline completed successfully!")
  return(out_df)
}