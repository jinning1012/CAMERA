camera_validate_reference <- function(resolved, species, tissue, core) {
  ref <- resolved$object
  tryCatch(core$.validate_reference(ref), error = function(e) camera_abort("INVALID_REFERENCE", conditionMessage(e)))
  if (!identical(ref$species, species) || !identical(ref$tissue, tissue))
    camera_abort("REFERENCE_CONTEXT_MISMATCH", "Object context differs from its development manifest.")
  if (!is.null(ref$leaveout) || !is.null(ref$held_out_cohort_name) || !is.null(ref$leaveout_cohort_name))
    camera_abort("REFERENCE_INELIGIBLE", "Leave-out object cannot be used as an independent full development reference.")
  delta <- max(abs(t(ref$Z) %*% ref$U - ref$reference_coords))
  orth <- max(abs(crossprod(ref$U) - diag(ncol(ref$U))))
  if (!is.finite(delta) || delta > 1e-8 || !is.finite(orth) || orth > 1e-8)
    camera_abort("INVALID_REFERENCE", "Reference coordinate/basis consistency failed the development 1e-8 absolute check.")
  list(schema_valid = TRUE, projection_max_abs_error = delta, orthogonality_max_abs_error = orth,
       numeric_validation_tolerance = 1e-8, n_features = length(ref$feature_genes),
       n_reference_types = ncol(ref$Z), rank = ref$rank)
}
