camera_load_core <- function() {
  path <- camera_internal_path("core/02_metatf_functions.R")
  expected <- "b880e52e6d0ec347905c480fd4b0f1075d2b4f67bfc125982622aeafc9fe953d"
  if (!file.exists(path))
    camera_abort("CORE_CHECKSUM_MISMATCH", "Original CAMERA core is missing or changed from the reviewed version.")
  expr <- parse(path)
  definitions <- vapply(expr, function(x) is.call(x) && as.character(x[[1]]) %in% c("=", "<-") &&
    is.symbol(x[[2]]) && is.call(x[[3]]) && identical(x[[3]][[1]], as.name("function")), logical(1))
  if (!all(definitions)) camera_abort("UNSAFE_CORE_SOURCE", "Reviewed core must contain only function definitions.")
  # No dependency on caller/global variables or attached packages.
  env <- new.env(parent = baseenv())
  env$setNames <- stats::setNames; env$is.leaf <- stats::is.leaf; env$head <- utils::head
  # Original sparse projection expects the Matrix transpose generic to be visible.
  env$t <- Matrix::t
  for (x in expr) eval(x, envir = env)
  lockEnvironment(env, bindings = TRUE)
  list(functions = env, path = path, sha256 = camera_sha256(path))
}
camera_resolve_reference <- function(reference_id, species, tissue, config_file, limits, expected_config_checksum=NULL) {
  if (is.null(reference_id)) camera_abort("REFERENCE_SELECTION_REQUIRED", "Select an explicit development reference_id; no defaults are activated.")
  camera_scalar_string(reference_id, "reference_id")
  snapshot <- camera_read_pinned_json(config_file,expected_checksum=expected_config_checksum)
  registry <- snapshot$value
  entries <- registry$references
  matches <- Filter(function(x) identical(x$reference_id, reference_id), entries)
  if (!length(matches)) camera_abort("REFERENCE_NOT_FOUND", "Unknown development reference ID; paths cannot be used as IDs.")
  if (length(matches) != 1) camera_abort("AMBIGUOUS_REFERENCE", "More than one eligible entry has that ID; explicit resolution is required.")
  selected <- matches[[1]]
  if (!identical(selected$release_status, "development_only") || !identical(selected$data_scope, "full_declared_inputs") ||
      !identical(selected$resource_role, "independent_reference") || !"CAMERA" %in% unlist(selected$supported_methods))
    camera_abort("REFERENCE_INELIGIBLE", "Only explicit non-LOO independent development references are allowed.")
  if (!identical(species, selected$species)) camera_abort("REFERENCE_SPECIES_MISMATCH", "Species does not match selected reference.")
  if (!identical(tissue, selected$tissue)) camera_abort("UNSUPPORTED_TISSUE", "Context does not match selected reference; no organ/region fallback exists.")
  path <- camera_require_internal_absolute(selected$reference_file)
  if (!is.character(path) || length(path) != 1 || !file.exists(path) || dir.exists(path)) camera_abort("REFERENCE_NOT_FOUND", "Pinned reference file is missing.")
  if (grepl("cardiac_atlas|reference_loo|reference_crossspecies_loo|region_loo_reference", path))
    camera_abort("REFERENCE_INELIGIBLE", "Cardiac integration and benchmark references are disabled in Step 3.")
  if (file.info(path)$size > limits$max_reference_bytes) camera_abort("RESOURCE_LIMIT", "Reference exceeds the trusted compact-reference limit.")
  selected$file_checksum <- paste0("sha256:",camera_sha256(path))
  obj <- tryCatch(readRDS(path), error = function(e) camera_abort("INVALID_REFERENCE", "Cannot read pinned reference."))
  list(object = obj, manifest = selected, registry_checksum = snapshot$checksum)
}
