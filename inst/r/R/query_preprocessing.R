camera_normalize_query <- function(validated) {
  # Exactly the original contract: totals use ALL original genes, before META-TF matching.
  x <- validated$matrix
  y <- x %*% Matrix::Diagonal(x = 10000 / validated$library_sizes)
  y <- methods::as(y, "dgCMatrix")
  y@x <- log1p(y@x)
  dimnames(y) <- dimnames(x)
  y
}
