camera_a_require <- function(ok, message) {
  if (!isTRUE(ok)) camera_abort("INCOMPATIBLE_CAMERA_A_BUNDLE", message)
}
camera_a_resolve_bundle <- function(reference_id, params, registry_path, expected_config_checksum=NULL) {
  if (is.null(reference_id)) camera_abort("REFERENCE_REQUIRED", "An explicit development CAMERA-A bundle ID is required.")
  camera_scalar_string(reference_id, "reference_id")
  snapshot <- camera_read_pinned_json(registry_path,simplifyVector=TRUE,expected_checksum=expected_config_checksum)
  reg <- snapshot$value
  reg$path <- camera_require_internal_absolute(reg$path)
  if (!identical(reference_id, reg$bundle_id)) camera_abort("REFERENCE_NOT_FOUND", "Unknown development CAMERA-A bundle ID.")
  camera_a_require(isTRUE(reg$development_only) && is.null(reg$default_reference), "Registry must remain development-only without a default.")
  camera_a_region_context(params$anatomical_region, reg$region_keys, params$mapping_mode, params$unseen_region)
  if (!file.exists(reg$path)) camera_abort("REFERENCE_NOT_FOUND", "Registered CAMERA-A bundle is unavailable.")
  if (file.info(reg$path)$size > params$limits$max_reference_bytes) camera_abort("RESOURCE_LIMIT", "Bundle exceeds reference byte limit.")
  b <- readRDS(reg$path)
  reg$sha256 <- camera_sha256(reg$path) # Record current bytes; no fixed pin.
  if (as.numeric(utils::object.size(b)) > params$limits$max_estimated_bytes) camera_abort("RESOURCE_LIMIT", "Bundle exceeds estimated memory limit.")
  camera_a_require(identical(b$reference_version,reg$reference_version), "Object version differs from pinned version.")
  list(object = b, registry = reg, registry_checksum = snapshot$checksum,
       manifest = list(reference_id = reg$bundle_id, reference_file = reg$path,
         file_checksum = paste0("sha256:", reg$sha256), reference_version = reg$reference_version,
         development_only = TRUE, component_sha256 = reg$component_sha256,
         dependencies_verified_at = reg$dependencies_verified_at,
         dependencies_policy = "Self-contained runtime bundle; structural and numerical checks; historical snapshots not required"))
}
camera_a_validate_bundle <- function(b) {
  # Read-only algebra: no solve(), SVD, prototype construction or mapping fit.
  check <- camera_a_require
  s <- b$space; a <- b$alignment; rm <- b$region_membership; g <- s$metatf_union; d <- s$rank
  check(identical(b$release_status, "staged") && !isTRUE(b$release_certified) &&
    identical(s$species, "human") && identical(s$tissue, "heart") && isTRUE(s$no_leave_out), "Invalid release/context provenance.")
  check(length(g) == 1653L && !anyNA(g) && !anyDuplicated(g) && d == 297L &&
    identical(s$method, "weighted_union") && s$rho == 0.5, "Unexpected common-space profile.")
  finite_matrix <- function(x, nr, nc) is.matrix(x) && is.numeric(x) && identical(dim(x), as.integer(c(nr, nc))) && all(is.finite(x))
  check(finite_matrix(s$U, length(g), d) && identical(rownames(s$U), g) &&
    identical(names(s$feature_weights), g) && all(is.finite(s$feature_weights)) && all(s$feature_weights > 0), "Invalid ordered basis/weights.")
  cmp <- colnames(s$U)
  check(length(cmp) == d && !anyNA(cmp) && !anyDuplicated(cmp) &&
    finite_matrix(s$Z_brain, length(g), 297) && identical(rownames(s$Z_brain), g) &&
    finite_matrix(s$T_brain, 297, d) && identical(colnames(s$T_brain), cmp) &&
    identical(rownames(s$T_brain), colnames(s$Z_brain)) &&
    identical(as.character(s$column_metadata$column_id), rownames(s$T_brain)), "Prototype/basis coordinate order differs.")
  check(is.matrix(s$marker_membership) && identical(rownames(s$marker_membership), g) &&
    ncol(s$marker_membership) == 19L &&
    max(abs(s$feature_weights - (0.5 + 0.5 * rowSums(s$marker_membership)/19))) < 1e-12, "Feature weight rule mismatch.")
  orth <- max(abs(crossprod(s$U) - diag(d)))
  weighted <- sweep(s$Z_brain, 1L, sqrt(s$feature_weights), "*")
  projection <- max(abs(crossprod(weighted, s$U) - s$T_brain))
  reconstruction <- norm(weighted - s$U %*% t(s$T_brain), "F") / norm(weighted, "F")
  check(orth < 1e-8 && projection < 1e-8 && reconstruction < 1e-8, "Stored common-space geometry mismatch.")
  check(finite_matrix(a$H, 30, d) && finite_matrix(a$H_fit_target, 30, d) &&
    identical(rownames(a$H), a$cell_types) && identical(dimnames(a$H_fit_target), dimnames(a$H)) &&
    identical(colnames(a$H), cmp) && !anyDuplicated(rownames(a$H)), "Invalid consensus axes.")
  check(isTRUE(a$converged) && a$max_iter >= 1 && a$max_iter <= 1000 && a$n_iter >= 1 && a$n_iter <= a$max_iter && a$tol == 1e-6 &&
    a$lambda == 0.1 && a$min_anchor_types == 2 && identical(a$anchor_weight_mode, "equal"), "Construction provenance mismatch.")
  check(nrow(rm) == 24L && !anyDuplicated(rm$key) && sum(rm$derived) == 5L &&
    identical(rm$consensus_included, !rm$derived) &&
    identical(rm$key[!rm$derived], names(a$region_models)) && identical(rm$key[rm$derived], names(b$derived_models)), "Incomplete region vocabulary/maps.")
  errors <- list(); mapped <- s$T_brain
  for (key in rm$key) {
    derived <- rm$derived[match(key, rm$key)]
    m <- if (derived) b$derived_models[[key]] else a$region_models[[key]]
    check(identical(m$region, key) && identical(m$mapping_mode, "centered_linear") &&
      m$d == d && finite_matrix(m$R, d, d) && identical(dimnames(m$R), list(cmp, cmp)) &&
      length(m$source_center) == d && length(m$target_center) == d &&
      identical(names(m$source_center), cmp) && identical(names(m$target_center), cmp) &&
      all(is.finite(m$source_center)) && all(is.finite(m$target_center)), paste("Invalid saved map:", key))
    idx <- which(s$column_metadata$brain_region == key)
    T <- if (derived) b$derived_coords[[key]] else s$T_brain[idx, , drop = FALSE]
    if (!derived) rownames(T) <- s$column_metadata$cell_type[idx]
    check(finite_matrix(T, length(m$cell_types), d) && identical(rownames(T), m$cell_types) &&
      identical(colnames(T), cmp) && identical(m$column_ids, paste(key, m$cell_types, sep = "__")), paste("Map source axes:", key))
    target <- if (derived) a$H else a$H_fit_target
    anchors <- m$anchor_cell_types; w <- m$anchor_weights
    expected <- if (derived) m$cell_types[m$cell_types %in% rownames(a$H)] else
      m$cell_types[m$cell_types %in% a$cell_types[a$cell_type_n_regions >= 2L]]
    check(identical(anchors, expected) && m$n_anchor == length(anchors) && length(anchors) >= 2L &&
      length(w) == length(anchors) && all(is.finite(w)) && max(abs(w - 1/length(w))) < 1e-12, paste("Invalid anchors:", key))
    if (derived) check(isTRUE(m$derived_reference) && m$lambda == a$lambda &&
      identical(m$target_role, "H_final"), paste("Derived provenance mismatch:", key))
    X0 <- T[anchors, , drop = FALSE]; Y0 <- target[anchors, , drop = FALSE]
    ce <- max(abs(colSums(sweep(X0, 1L, w, "*")) - m$source_center), abs(colSums(sweep(Y0, 1L, w, "*")) - m$target_center))
    X <- sweep(X0, 2L, m$source_center, "-"); Y <- sweep(Y0, 2L, m$target_center, "-")
    lhs <- crossprod(X, sweep(X, 1L, w, "*")) + a$lambda * diag(d)
    rhs <- crossprod(X, sweep(Y, 1L, w, "*")) + a$lambda * diag(d)
    ne <- max(abs(lhs %*% m$R - rhs)) / max(1, max(abs(rhs)))
    check(ce < 1e-8 && ne < 1e-8, paste("Saved mapping fails center/normal equations:", key))
    if (!derived) mapped[idx, ] <- sweep(sweep(T, 2L, m$source_center, "-") %*% m$R, 2L, m$target_center, "+")
    errors[[key]] <- list(mapping_type = if (derived) "derived" else "original", center_error = ce, normal_equation_relative_error = ne,
      source_anchor_indices = match(anchors, rownames(T)), target_anchor_indices = match(anchors, rownames(target)))
  }
  herror <- max(vapply(a$cell_types, function(ct) max(abs(colMeans(mapped[s$column_metadata$cell_type == ct, , drop = FALSE]) - a$H[ct, ])), numeric(1)))
  check(herror < 1e-8, "Saved consensus differs from mapped prototype means.")
  list(n_features = length(g), rank = d, n_consensus_types = 30L, n_original_regions = 19L, n_derived_regions = 5L,
    orthogonality_error = orth, projection_error = projection, reconstruction_relative = reconstruction,
    consensus_error = herror, region_checks = errors, validation_scope = "read-only fixed-basis and saved-map equations; no fitting")
}
camera_a_coverage <- function(x, b) {
  genes <- b$space$metatf_union; matched <- genes[genes %in% rownames(x)]; missing <- setdiff(genes, rownames(x))
  list(n_reference_features = length(genes), n_matched_features = length(matched), coverage = length(matched)/length(genes),
    complete = !length(missing), ordered_matched_features = matched, missing_features = missing,
    ordered_features_sha256 = camera_object_hash(genes), policy = "all stored features required; no zero fill or adaptation")
}
