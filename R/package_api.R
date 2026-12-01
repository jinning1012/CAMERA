# Separate runtime namespace prevents legacy imports from changing reference inference.
.camera_runtime_cache <- new.env(parent = emptyenv())
.camera_package_runtime <- function() {
  root <- system.file("r", package = "CAMERA", mustWork = TRUE)
  if (!identical(.camera_runtime_cache$root, root)) {
    env <- new.env(parent = baseenv())
    env$.camera_engine_entry <- file.path(root, "R", "camera_engine.R")
    sys.source(env$.camera_engine_entry, envir = env, keep.source = FALSE)
    .camera_runtime_cache$engine <- env
    .camera_runtime_cache$root <- root
  }
  .camera_runtime_cache$engine
}

# Same public signature and result contract as the website runtime.
run_camera <- function(count_matrix, method, species, tissue, output_dir,
                       parameters = list(), reference_id = NULL) {
  .camera_package_runtime()$run_camera(count_matrix = count_matrix, method = method,
    species = species, tissue = tissue, output_dir = output_dir,
    parameters = parameters, reference_id = reference_id)
}

# Exposes available reference IDs without opening the private implementation environment.
get_supported_options <- function() {
  .camera_package_runtime()$get_supported_options()
}

# Thin wrapper: preserve all legacy defaults, input handling and return values.
camera_marker <- function(object, cluster.id, sample.id = NULL, markers = NULL,
                          similar.gene = 20, similar.pct = 0.9, lfc = 0.1,
                          min.ccells = 10, max.cellsp = NULL, max.genes = 50,
                          mod = "combine", up.thr = 0.9, num.core = 10,
                          ntop = NULL, verbose = TRUE) {
  camera(object = object, cluster.id = cluster.id, sample.id = sample.id,
    markers = markers, similar.gene = similar.gene, similar.pct = similar.pct,
    lfc = lfc, min.ccells = min.ccells, max.cellsp = max.cellsp,
    max.genes = max.genes, mod = mod, up.thr = up.thr, num.core = num.core,
    ntop = ntop, verbose = verbose)
}
