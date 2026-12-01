camera_s_resolve_bundle <- function(reference_id, species, tissue, params, config_file, expected_config_checksum=NULL) {
  if (is.null(reference_id)) camera_abort("REFERENCE_SELECTION_REQUIRED", "CAMERA-S requires an explicit development bundle ID.")
  camera_scalar_string(reference_id, "reference_id")
  snapshot <- camera_read_pinned_json(config_file,expected_checksum=expected_config_checksum)
  config <- snapshot$value
  selected <- Filter(function(x) identical(x$bundle_id, reference_id), config$bundles)
  if (!length(selected)) camera_abort("BUNDLE_NOT_FOUND", "No configured CAMERA-S bundle has that ID.")
  if (length(selected) != 1L) camera_abort("AMBIGUOUS_REFERENCE", "Duplicate bundle ID; refusing implicit selection.")
  b <- selected[[1]]
  if (!isTRUE(b$enabled) || !identical(b$release_status, "development_only") || !identical(b$data_scope, "full_declared_inputs"))
    camera_abort("BUNDLE_INELIGIBLE", "This bundle is disabled or is not an eligible full-data development bundle.")
  if (!identical(b$tissue, tissue)) camera_abort("UNSUPPORTED_TISSUE", "Bundle tissue differs; no tissue/region fallback is allowed.")
  if (!species %in% c("human", "mouse") || !params$reference_species %in% c("human", "mouse") ||
      !identical(params$mapping_direction, paste0(species, "_to_", params$reference_species)) || identical(species, params$reference_species))
    camera_abort("UNSUPPORTED_SPECIES_PAIR", "Invalid explicit source/target species pair.")
  objects <- list()
  # Verify all three files before loading ANY object, then check again after reading.
  for (role in c("human", "mouse", "mapping")) {
    item <- b[[role]]; p <- camera_require_internal_absolute(item$file)
    if (!is.character(p) || length(p) != 1 || !file.exists(p) || dir.exists(p)) camera_abort("BUNDLE_FILE_MISSING", paste("Missing", role, "bundle file."))
    if (file.info(p)$size > params$limits$max_reference_bytes) camera_abort("RESOURCE_LIMIT", "Bundle file exceeds compact reference size limit.")
  }
  for (role in c("human", "mouse", "mapping")) {
    item <- b[[role]]
    b[[role]]$file_checksum <- paste0("sha256:",camera_sha256(item$file))
    objects[[role]] <- tryCatch(readRDS(item$file), error = function(e) camera_abort("INVALID_BUNDLE", paste("Cannot read", role, "object.")))
  }
  list(human = objects$human, mouse = objects$mouse, mapping = objects$mapping, manifest = b,
       registry_checksum = snapshot$checksum)
}
camera_s_validate_bundle <- function(bundle, core) {
  b <- bundle$manifest; map <- bundle$mapping
  validation <- list()
  for (sp in c("human", "mouse")) {
    ref <- bundle[[sp]]; pin <- b[[sp]]
    validation[[sp]] <- camera_validate_reference(list(object = ref), sp, b$tissue, core)
    if (!identical(ref$feature_genes, unlist(pin$ordered_features, use.names = FALSE)))
      camera_abort("FEATURE_ORDER_MISMATCH", paste(sp, "ordered native features differ from the pin."))
    if (!identical(ref$cell_type_ids, unlist(pin$ordered_cell_type_ids, use.names = FALSE)) ||
        !identical(ref$cell_type_names, unlist(pin$ordered_labels, use.names = FALSE)))
      camera_abort("LABEL_ORDER_MISMATCH", paste(sp, "native cell-type identity/order differs."))
  }
  required <- c("tissue", "tissue_id", "shared_cell_type_ids", "human_index", "mouse_index", "T1", "T2",
                "n1", "n2", "weight_raw", "weight", "lambda", "R_human_to_mouse", "R_mouse_to_human",
                "human_reference_path", "mouse_reference_path")
  if (!is.list(map) || !all(required %in% names(map))) camera_abort("MAPPING_INCOMPLETE", "Required mapping/anchor fields are missing.")
  if (!identical(map$tissue, b$tissue) || !identical(map$tissue_id, bundle$human$tissue_id) || !identical(map$tissue_id, bundle$mouse$tissue_id))
    camera_abort("MAPPING_CONTEXT_MISMATCH", "Mapping tissue identity disagrees with native references.")
  if (!identical(map$lambda, 0.1) || isTRUE(map$centered) ||
      (!is.null(map$method) && !identical(map$method, "linear_raw")) ||
      (!is.null(map$mapping_method) && !identical(map$mapping_method, "linear_raw")) ||
      !identical(b$mapping_parameters$method, "linear_raw") || !identical(b$mapping_parameters$penalty_target, "zero"))
    camera_abort("MAPPING_PARAMETERS_MISMATCH", "Only pinned uncentered zero-target ridge lambda=0.1 mappings are supported.")
  anchors <- core$match_shared_cell_types(bundle$human, bundle$mouse)
  if (!identical(map$shared_cell_type_ids, anchors$cell_type_id) ||
      !identical(as.integer(map$human_index), anchors$human_index) || !identical(as.integer(map$mouse_index), anchors$mouse_index) ||
      !identical(as.numeric(map$n1), as.numeric(anchors$human_n)) || !identical(as.numeric(map$n2), as.numeric(anchors$mouse_n)))
    camera_abort("ANCHOR_MISMATCH", "Shared identities, indices or native counts disagree.")
  weights <- core$compute_crossspecies_weights(anchors$human_n, anchors$mouse_n)
  if (!is.numeric(map$weight) || !is.numeric(map$weight_raw) || length(map$weight) != nrow(anchors) ||
      length(map$weight_raw) != nrow(anchors) || any(!is.finite(c(map$weight, map$weight_raw))) ||
      max(abs(map$weight - weights$weight)) > 1e-12 || max(abs(map$weight_raw - weights$weight_raw)) > 1e-8)
    camera_abort("ANCHOR_WEIGHT_MISMATCH", "Stored weights do not match the native counts and original weighting rule.")
  for (sp in c("human", "mouse")) {
    ref <- bundle[[sp]]; expected <- ref$reference_coords[anchors[[paste0(sp, "_index")]], , drop = FALSE]
    rownames(expected) <- anchors$cell_type_id
    actual <- map[[if (sp == "human") "T1" else "T2"]]
    if (!is.matrix(actual) || !identical(dimnames(actual), dimnames(expected)) || !identical(dim(actual), dim(expected)) ||
        any(!is.finite(actual)) || max(abs(actual - expected)) > 1e-10)
      camera_abort("ANCHOR_COORDINATES_MISMATCH", paste(sp, "saved anchors do not match native coordinates."))
  }
  residuals <- list()
  for (direction in c("human_to_mouse", "mouse_to_human")) {
    source <- if (direction == "human_to_mouse") bundle$human else bundle$mouse
    target <- if (direction == "human_to_mouse") bundle$mouse else bundle$human
    R <- map[[paste0("R_", direction)]]
    if (!is.matrix(R) || !is.numeric(R) || any(!is.finite(R)) ||
        !identical(dim(R), c(ncol(source$U), ncol(target$U))) ||
        !identical(rownames(R), colnames(source$U)) || !identical(colnames(R), colnames(target$U)))
      camera_abort("MAPPING_DIMENSIONS_MISMATCH", paste(direction, "matrix axes disagree with native bases."))
    X <- if (direction == "human_to_mouse") map$T1 else map$T2
    Y <- if (direction == "human_to_mouse") map$T2 else map$T1
    # Read-only residual of the saved zero-target ridge solution. No solve/SVD/refit.
    A <- crossprod(X, sweep(X, 1L, map$weight, "*")) + map$lambda * diag(ncol(X))
    B <- crossprod(X, sweep(Y, 1L, map$weight, "*"))
    residuals[[direction]] <- norm(A %*% R - B, "F") / max(norm(B, "F"), .Machine$double.eps)
    if (!is.finite(residuals[[direction]]) || residuals[[direction]] > 1e-8)
      camera_abort("MAPPING_NUMERICAL_MISMATCH", "Saved mapping fails its zero-target ridge normal-equation check.")
  }
  list(compatible = TRUE, native_validation = validation, n_anchors = nrow(anchors),
       normal_equation_relative_residuals = residuals, mapping_fitted_during_inference = FALSE,
       fingerprint_scope = "Step 4 observed pinned bytes; not a fabricated historical build fingerprint")
}
camera_s_feature_coverage <- function(counts, source) {
  matched <- source$feature_genes[source$feature_genes %in% rownames(counts)]
  list(n_source_features = length(source$feature_genes), n_matched_features = length(matched),
       fraction = length(matched) / length(source$feature_genes), complete = length(matched) == length(source$feature_genes),
       ordered_used_features = unname(as.list(matched)), missing_features = unname(as.list(setdiff(source$feature_genes, matched))),
       native_basis_compatible = length(matched) == length(source$feature_genes), reference_only_basis_adaptation = FALSE)
}
