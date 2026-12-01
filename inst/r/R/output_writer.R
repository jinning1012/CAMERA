camera_write_outputs <- function(job, context, prediction = NULL, error = NULL) {
  success <- is.null(error)
  elapsed <- as.numeric(difftime(Sys.time(), job$started, units = "secs"))
  ann <- data.frame(cell_id = character(), predicted_label = character(), method = character(), stringsAsFactors = FALSE)
  if (success) {
    original <- prediction$annotation
    if (!identical(as.character(original$cell_id), context$cell_ids) ||
        !identical(names(prediction$labels), context$cell_ids)) camera_abort("OUTPUT_ALIGNMENT_FAILED", "Original prediction IDs differ from input order.")
    ann <- data.frame(cell_id = original$cell_id, predicted_label = original$cell_type,
                      method = rep(context$method, nrow(original)), stringsAsFactors = FALSE)
    # Original status has a clear meaning; distance/purity are kept in the complete RDS only.
    ann$annotation_status <- original$status
    if(identical(context$method,"CAMERA-T")) for(n in setdiff(names(original),c("cell_id","cell_type","status"))) ann[[n]] <- original[[n]]
  }
  counts <- if (success) as.data.frame(table(ann$predicted_label), stringsAsFactors = FALSE) else data.frame(Var1 = character(), Freq = integer())
  names(counts) <- c("predicted_label", "n_cells")
  counts$proportion_of_input <- if (nrow(ann)) counts$n_cells / nrow(ann) else numeric()
  assigned <- if (success) sum(!is.na(ann$predicted_label) & nzchar(ann$predicted_label) & ann$predicted_label != "unassigned") else 0L
  ref <- context[["reference"]]
  status <- list(job_id = job$job_id, status = if (success) "succeeded" else "failed",
                 error = error, started_at = job$started_at, finished_at = camera_time(), runtime_seconds = elapsed)
  summary <- list(job_id = job$job_id, method = context$method, species = context$species, tissue = context$tissue,
                  n_input_cells = context$n_cells, n_input_genes = context$n_genes,
                  n_successfully_annotated_cells = assigned, n_output_cells = nrow(ann),
                  n_unassigned_cells = if (success) nrow(ann) - assigned else NULL,
                  cell_type_counts = counts, proportions_denominator = "all input cells, including unassigned",
                  reference_id = if (!is.null(ref)) ref$reference_id else context$reference_id,
                  reference_checksum = if (!is.null(ref)) ref$file_checksum else NULL,
                  used_parameters = context$parameters, execution_status = status$status,
                  runtime_seconds = elapsed, warnings = unname(as.list(context$warnings)), error = error)
  if (identical(context$method, "CAMERA-S")) {
    for (n in names(context$cross_species)) summary[[n]] <- context$cross_species[[n]]
    summary$n_annotated_cells <- assigned
  }
  if (identical(context$method, "CAMERA-A")) {
    for (n in names(context$camera_a)) summary[[n]] <- context$camera_a[[n]]
  }
  if(identical(context$method,"CAMERA-T")) summary$camera_t <- context$camera_t
  if (!is.null(context$registry_selection)) {
    summary$registry_selection <- context$registry_selection
    summary$reference_family <- context$registry_selection$entry$reference_family
    summary$feature_profile <- context$registry_selection$entry$feature_profile
    summary$reference_version <- ref$reference_version
    summary$anatomical_region <- context$registry_selection$anatomical_region
  }
  camera_atomic(file.path(job$output_dir, "annotations.csv"), function(p) utils::write.csv(ann, p, row.names = FALSE, na = ""))
  camera_atomic(file.path(job$output_dir, "predictions.rds"), function(p)
    saveRDS(if (success) prediction else list(status = "failed", error = error, prediction = NULL), p))
  camera_json(summary, file.path(job$output_dir, "summary.json"))
  camera_log(job, if (success) "INFO" else "ERROR", if (success) "Annotation completed; final outputs committed." else paste(error$code, error$message))
  # Prepare terminal status before the manifest, but commit status last as the completion marker.
  status_tmp <- tempfile(".status.final.", tmpdir = job$output_dir)
  jsonlite::write_json(status, status_tmp, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA)
  output_names <- c("annotations.csv", "summary.json", "predictions.rds", "run.log", "status.json")
  output_files <- lapply(output_names, function(n) {
    p <- if (n == "status.json") status_tmp else file.path(job$output_dir, n)
    list(name = n, bytes = unname(file.info(p)$size), checksum = paste0("sha256:", camera_sha256(p)))
  })
  diag <- if (success) prediction$diagnostics else NULL
  features <- if (success) list(n_reference_features = context$reference_validation$n_features,
    n_matched_features = length(diag$genes_used), coverage = diag$gene_fraction,
    ordered_used_features = unname(as.list(diag$genes_used)), missing_features = unname(as.list(diag$missing_reference_genes)),
    ordered_features_hash = paste0("sha256_R_serialized_v3:", camera_object_hash(diag$genes_used)),
    basis_source = diag$basis_source, reference_only_basis_adaptation = identical(diag$basis_source, "recomputed_on_matched_features"),
    adaptation_parameters = context$parameters$algorithm[c("svd_tol", "min_feature_fraction")],
    prototype_training_from_query = FALSE, original_reference_written = FALSE) else NULL
  if (success && identical(context$method, "CAMERA-S")) {
    features$basis_source <- "stored_source_native_basis"
    features$reference_only_basis_adaptation <- FALSE
    features$adaptation_parameters <- list()
    features$compatibility_status <- "complete_source_native_profile_verified"
  }
  if (identical(context$method, "CAMERA-A")) {
    if (success) {
      features$reference_only_basis_adaptation <- FALSE
      features$adaptation_parameters <- list()
    } else features <- context$camera_a$feature_coverage
  }
  if(identical(context$method,"CAMERA-T")) {
    if(success) {features$reference_only_basis_adaptation<-FALSE;features$adaptation_parameters<-list()} else features<-context$camera_t$feature_coverage
  }
  code_files <- c(file.path(context$runtime_root, "main.R"), list.files(file.path(context$runtime_root, "R"), "\\.R$", full.names = TRUE))
  manifest <- list(schema_version = "camera-runtime-development-1", job_id = job$job_id,
    execution_mode = "development", release_status = "no_production_release_or_activation",
    method = context$method, species = context$species, tissue = context$tissue, status = status$status, error = error,
    input = context$input_identity, parameters = context$parameters, reference = ref,
    reference_validation = context$reference_validation, development_registry_checksum = context$registry_checksum,
    source_core = context$core_identity, features = features,
    normalization = list(input_contract = "raw integer counts only", formula = "log1p(10000 * counts / all_original_input_gene_library_size)",
      scale_factor = 10000, library_size_gene_scope = "all original input genes before feature matching",
      zero_library_policy = "reject whole job; never discard cells", normalized_twice = FALSE,
      library_sizes_hash = context$library_sizes_hash),
    score_semantics = "No calibrated probabilities exported. Original RDS retains node Euclidean distances, distance margins, reference purity and compactness; these are not probabilities.",
    software = list(R = R.version.string, platform = R.version$platform,
      packages = lapply(c("Matrix", "jsonlite", "digest"), function(p) list(package = p, version = as.character(utils::packageVersion(p)))),
      numerical_libraries = as.list(extSoftVersion()), session_info = paste(utils::capture.output(utils::sessionInfo()), collapse = "\n")),
    runtime_code = lapply(code_files, function(p) list(file = p, sha256 = camera_sha256(p))),
    started_at = job$started_at, finished_at = status$finished_at, runtime_seconds = elapsed,
    warnings = unname(as.list(context$warnings)), outputs = output_files,
    self_identity = list(file = "job_manifest.json", checksum_policy = "Self checksum intentionally omitted to avoid a circular checksum; all five other outputs are hashed."))
  if (identical(context$method, "CAMERA-S")) {
    for (n in names(context$cross_species)) manifest[[n]] <- context$cross_species[[n]]
    manifest$n_input_cells <- context$n_cells
    manifest$n_annotated_cells <- assigned
  }
  if (identical(context$method, "CAMERA-A")) {
    for (n in names(context$camera_a)) manifest[[n]] <- context$camera_a[[n]]
    manifest$n_input_cells <- context$n_cells
    manifest$n_annotated_cells <- assigned
  }
  if(identical(context$method,"CAMERA-T")) {
    manifest$camera_t<-context$camera_t
    manifest$score_semantics<-"Unthresholded Euclidean nearest-consensus state assignment. Distance margins are not calibrated confidence. No unknown-state detector or query clustering."
  }
  for(n in c("registry_selection","reference_family","feature_profile","reference_version","anatomical_region"))
    if(!is.null(summary[[n]])) manifest[[n]] <- summary[[n]]
  camera_json(manifest, file.path(job$output_dir, "job_manifest.json"))
  if (!file.rename(status_tmp, file.path(job$output_dir, "status.json"))) camera_abort("OUTPUT_WRITE_FAILED", "Cannot commit final job status.")
  list(ok = success, status = status$status, job_id = job$job_id, output_dir = job$output_dir,
       error = error, summary = summary, prediction = prediction)
}
