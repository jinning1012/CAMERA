camera_parameters <- function(parameters, core) {
  if (!is.list(parameters) || (length(parameters) && (is.null(names(parameters)) ||
      any(!nzchar(names(parameters))) || anyDuplicated(names(parameters)))))
    camera_abort("INVALID_PARAMETERS", "parameters must be a uniquely named list.")
  unknown <- setdiff(names(parameters), c("algorithm", "limits", "input", "execution_mode", "job_id"))
  if (length(unknown)) camera_abort("INVALID_PARAMETERS", paste("Unknown parameter section:", paste(unknown, collapse = ", ")))
  mode <- parameters$execution_mode
  if (is.null(mode)) mode <- "development"
  if (!identical(mode, "development")) camera_abort("PRODUCTION_NOT_AVAILABLE", "Only development mode exists; no production registry is activated.")
  alg <- lapply(formals(core$annotate_metatf)[-c(1, 2)], eval, envir = baseenv())
  limits <- list(max_genes = 60000L, max_cells = 5000L, max_nnz = 2000000L,
                 max_input_bytes = 64 * 1024^2, max_expanded_bytes = 64 * 1024^2,
                 max_estimated_bytes = 1024^3, max_reference_bytes = 32 * 1024^2)
  inp <- list(gene_id_type = "symbol", orientation = "genes_by_cells", integer_tolerance = 1e-8)
  for (section in c("algorithm", "limits", "input")) {
    x <- parameters[[section]]
    target <- switch(section, algorithm = alg, limits = limits, input = inp)
    if (is.null(x)) next
    if (!is.list(x) || (length(x) && (is.null(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))) ||
        length(setdiff(names(x), names(target)))) camera_abort("INVALID_PARAMETERS", paste("Invalid or unknown", section, "parameters."))
    for (n in names(x)) {
      if (is.null(x[[n]])) camera_abort("INVALID_PARAMETERS", paste(section, n, "cannot be null."))
      target[[n]] <- x[[n]]
    }
    if (section == "algorithm") alg <- target else if (section == "limits") limits <- target else inp <- target
  }
  # Limits may only be tightened by a request. Raising server policy requires a reviewed code change.
  ceilings <- c(max_genes = 60000, max_cells = 5000, max_nnz = 2000000,
                max_input_bytes = 64 * 1024^2, max_expanded_bytes = 64 * 1024^2,
                max_estimated_bytes = 1024^3, max_reference_bytes = 32 * 1024^2)
  for (n in names(limits)) if (!is.numeric(limits[[n]]) || length(limits[[n]]) != 1 ||
      !is.finite(limits[[n]]) || limits[[n]] < 1 || limits[[n]] != floor(limits[[n]]) || limits[[n]] > ceilings[n])
    camera_abort("INVALID_PARAMETERS", paste("Invalid or raised resource limit:", n))
  if (!identical(inp$gene_id_type, "symbol")) camera_abort("UNSUPPORTED_GENE_NAMESPACE", "Only existing gene symbols are supported; no identifier conversion is performed.")
  if (!identical(inp$orientation, "genes_by_cells")) camera_abort("INVALID_ORIENTATION", "Only explicit genes_by_cells orientation is supported; no transpose is performed.")
  if (!is.numeric(inp$integer_tolerance) || length(inp$integer_tolerance) != 1 ||
      !is.finite(inp$integer_tolerance) || inp$integer_tolerance < 0 || inp$integer_tolerance > 1e-8)
    camera_abort("INVALID_PARAMETERS", "Count integer tolerance must be between 0 and 1e-8.")
  for (n in c("verbose", "return_projected")) if (!is.logical(alg[[n]]) || length(alg[[n]]) != 1 || is.na(alg[[n]]))
    camera_abort("INVALID_PARAMETERS", paste(n, "must be logical."))
  for (n in setdiff(names(alg), c("verbose", "return_projected")))
    if (!is.numeric(alg[[n]]) || length(alg[[n]]) != 1 || !is.finite(alg[[n]])) camera_abort("INVALID_PARAMETERS", paste(n, "must be finite numeric."))
  if (alg$svd_tol <= 0 || alg$svd_tol >= 1 || alg$min_feature_fraction < 0 || alg$min_feature_fraction > 1 ||
      alg$max_hclust_cells < 1 || alg$max_hclust_cells != floor(alg$max_hclust_cells) ||
      alg$min_node_cells < 1 || alg$min_node_cells != floor(alg$min_node_cells) ||
      alg$min_reference_purity < 0 || alg$min_reference_purity > 1 || alg$max_compactness <= 0 ||
      alg$compactness_quantile <= 0 || alg$compactness_quantile > 1)
    camera_abort("INVALID_PARAMETERS", "Algorithm parameters are outside the original supported ranges.")
  list(execution_mode = mode, algorithm = alg, limits = limits, input = inp)
}
camera_check_dimensions <- function(nr, nc, nnz, limits) {
  if (length(nr) != 1 || length(nc) != 1 || !is.finite(nr) || !is.finite(nc) || nr < 1 || nc < 1 ||
      nr != floor(nr) || nc != floor(nc)) camera_abort("INVALID_DIMENSIONS", "Input must have positive gene and cell dimensions.")
  if (nr > limits$max_genes || nc > limits$max_cells || nnz > limits$max_nnz)
    camera_abort("RESOURCE_LIMIT", "Input dimensions or stored entries exceed configured limits.")
  # Conservative bound for parsing, sparse copies and Ward distance/tree work. No dense counts allocation.
  estimate <- 96 * nnz + 32 * nr + 4 * 8 * nc * (nc - 1) / 2
  if (estimate > limits$max_estimated_bytes) camera_abort("RESOURCE_LIMIT", "Estimated input/clustering working memory exceeds configured limit.")
  invisible(estimate)
}
camera_validate_counts <- function(x, params, symbol_pattern = "^[A-Za-z0-9][A-Za-z0-9_.-]*$") {
  if (!(is.matrix(x) && is.numeric(x) && !is.complex(x)) && !inherits(x, "dgCMatrix") && !inherits(x, "dgTMatrix"))
    camera_abort("UNSUPPORTED_MATRIX", "Use a numeric base matrix or dgCMatrix/dgTMatrix; arbitrary R objects are not accepted.")
  if (inherits(x, "sparseMatrix")) {
    valid <- methods::validObject(x, test = TRUE)
    if (!isTRUE(valid)) camera_abort("INVALID_MATRIX", "Invalid sparse matrix structure.")
    if (inherits(x, "dgTMatrix") && anyDuplicated(x@i + as.double(nrow(x)) * x@j))
      camera_abort("DUPLICATE_COORDINATES", "Duplicate sparse coordinates are not silently summed.")
    values <- x@x
  } else values <- as.vector(x)
  camera_check_dimensions(nrow(x), ncol(x), if (is.matrix(x)) length(x) else length(values), params$limits)
  if (as.numeric(utils::object.size(x)) > params$limits$max_estimated_bytes) camera_abort("RESOURCE_LIMIT", "Input object exceeds memory limit.")
  if (any(!is.finite(values)) || any(values < 0)) camera_abort("INVALID_COUNTS", "Raw counts must be finite and nonnegative.")
  if (any(abs(values - round(values)) > params$input$integer_tolerance))
    camera_abort("NON_INTEGER_COUNTS", "Only raw integer counts (absolute tolerance <=1e-8) are supported; input is not rounded.")
  for (axis in c("gene", "cell")) {
    ids <- if (axis == "gene") rownames(x) else colnames(x)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || any(ids != trimws(ids)) || any(grepl("[\r\n\t]", ids)))
      camera_abort("INVALID_IDENTIFIERS", paste(axis, "identifiers must be nonempty and contain no tabs/newlines."))
    if (anyDuplicated(ids)) camera_abort(if (axis == "gene") "DUPLICATE_GENES" else "DUPLICATE_CELLS", paste("Duplicate", axis, "identifiers are not modified."))
  }
  genes <- rownames(x)
  if (any(grepl("^(ENS[A-Z]*G[0-9]+(\\.[0-9]+)?|[0-9]+|[NX][MR]_[0-9]+(\\.[0-9]+)?)$", genes)) ||
      any(!grepl(symbol_pattern, genes)))
    camera_abort("UNSUPPORTED_GENE_NAMESPACE", "Rows must contain existing gene symbols; Ensembl, Entrez and RefSeq identifiers require a separately reviewed conversion.")
  totals <- as.numeric(Matrix::colSums(x))
  if (any(!is.finite(totals))) camera_abort("INVALID_COUNTS", "Library totals are nonfinite.")
  if (any(totals == 0)) camera_abort("ZERO_COUNT_CELLS", "Zero-library cells are rejected as a whole job; no cells are silently discarded.")
  if (!inherits(x, "dgCMatrix")) x <- methods::as(x, "dgCMatrix")
  list(matrix = x, library_sizes = totals, n_genes = nrow(x), n_cells = ncol(x), nnz = length(x@x))
}
camera_check_query_axes <- function(x, reference, params) {
  r <- sum(reference$feature_genes %in% rownames(x)); c <- sum(reference$feature_genes %in% colnames(x))
  if (c > 0) camera_abort("INVALID_ORIENTATION", "Reference gene symbols occur on the cell axis: orientation is reversed or ambiguous; no automatic transpose is allowed.")
  if (!r || r / length(reference$feature_genes) < params$algorithm$min_feature_fraction)
    camera_abort("INSUFFICIENT_GENE_OVERLAP", "Query/reference gene overlap is below min_feature_fraction.")
  # Include dense projection, cell/reference distances and optional projected expression in the bound.
  estimate <- 96 * length(x@x) + 4 * 8 * ncol(x) * (ncol(x) - 1) / 2 +
    32 * ncol(x) * (reference$rank + ncol(reference$Z)) +
    if (params$algorithm$return_projected) 16 * r * ncol(x) else 0
  if (estimate > params$limits$max_estimated_bytes) camera_abort("RESOURCE_LIMIT", "Estimated annotation memory exceeds configured limit.")
  invisible(TRUE)
}
