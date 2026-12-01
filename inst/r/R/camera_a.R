camera_a <- function(normalized, bundle, parameters, core) {
  s <- bundle$space; a <- bundle$alignment; key <- parameters$anatomical_region
  derived <- bundle$region_membership$derived[match(key, bundle$region_membership$key)]
  unseen <- identical(parameters$resolved_mapping_mode,"unseen_identity")
  model <- if (unseen) NULL else if (derived) bundle$derived_models[[key]] else a$region_models[[key]]
  # Saved weighted basis -> saved centered map -> saved consensus. Nothing is fitted.
  X <- normalized[s$metatf_union, , drop = FALSE]
  weighted <- Matrix::Diagonal(x = sqrt(s$feature_weights)) %*% X
  coords <- as.matrix(Matrix::t(weighted) %*% s$U)
  dimnames(coords) <- list(colnames(X), colnames(s$U))
  has_signal <- as.numeric(Matrix::colSums(X)) > 0 & rowSums(coords^2) > .Machine$double.eps^2
  mapped <- if (unseen) coords else sweep(sweep(coords, 2L, model$source_center, "-") %*% model$R, 2L, model$target_center, "+")
  H <- a$H
  if (unseen) {
    excluded <- "myofibroblast cell"
    if (key=="iliac_artery") excluded <- c(excluded,"cardiac muscle cell","regular atrial cardiac myocyte","regular ventricular cardiac myocyte")
    H <- H[!rownames(H) %in% excluded,,drop=FALSE]
  }
  result <- do.call(core$annotate_from_coords, c(list(query_coords = mapped,
    reference_coords = H, reference_labels = rownames(H), has_signal = has_signal), parameters$algorithm))
  result$projected_embedding <- coords
  result$mapped_embedding <- mapped
  result$diagnostics$genes_used <- s$metatf_union
  result$diagnostics$missing_reference_genes <- character()
  result$diagnostics$gene_fraction <- 1
  result$diagnostics$basis_source <- "stored_cardiac_camera_a_common_space"
  result$diagnostics$candidate_policy <- parameters$candidate_policy
  if (unseen) {
    result$diagnostics$resolved_mapping_mode <- "unseen_identity"
    result$diagnostics$fitted_alignment_applied <- FALSE
    result$diagnostics$excluded_prediction_types <- excluded
    result$diagnostics$candidate_labels <- rownames(H)
  }
  result
}
