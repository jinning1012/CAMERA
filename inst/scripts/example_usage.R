library(CAMERA)

set.seed(1)
counts <- matrix(rpois(3000, lambda = 5), nrow = 300, ncol = 10)
rownames(counts) <- paste0("Gene", seq_len(nrow(counts)))
colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
cluster.id <- rep(c("A", "B", "C", "D", "E"), each = 2)
sample.id <- rep("sample1", ncol(counts))

# Marker detection test. max.genes = Inf keeps all genes; num.core = 1 is easiest for debugging.
res <- camera(
  object = counts,
  cluster.id = cluster.id,
  sample.id = sample.id,
  markers = NULL,
  max.genes = Inf,
  min.ccells = 1,
  num.core = 1,
  verbose = TRUE
)

str(res, max.level = 2)

# Low-level C++ SNN test through FindNeighborCells().
pc <- matrix(rnorm(100), nrow = 10, ncol = 10)
rownames(pc) <- colnames(counts)
graph_res <- FindNeighborCells(pc, k.param = 3, prune.SNN = 0)
str(graph_res)
