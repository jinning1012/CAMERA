#!/usr/bin/env Rscript
# Noninteractive CLI. Configurations are trusted local developer/operator files.
exit_code <- tryCatch({
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L || !identical(args[1], "--config")) stop("Usage: Rscript main.R --config /absolute/path/job_config.json")
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) != 1L) stop("Cannot determine main.R path.")
  entry_arg <- sub("^--file=", "", file_arg)
  if (!file.exists(entry_arg)) entry_arg <- gsub("~+~", " ", entry_arg, fixed=TRUE)
  entry <- normalizePath(entry_arg,mustWork=TRUE)
  locator <- new.env(parent=baseenv())
  sys.source(file.path(dirname(entry),"R/camera_home.R"),envir=locator)
  root <- locator$resolve_camera_home(entry)
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Installed jsonlite is required; no automatic installation is performed.")
  if (!file.exists(args[2])) stop("Config must be an existing path.")
  args[2] <- normalizePath(args[2], mustWork = TRUE)
  if (file.info(args[2])$size > 1024^2) stop("Config exceeds 1 MiB.")
  config <- jsonlite::read_json(args[2], simplifyVector = FALSE)
  required <- c("job_id", "method", "species", "tissue", "input", "output_dir")
  if (!identical(config$method, "CAMERA")) required <- c(required, "reference_id")
  if (!is.list(config) || anyDuplicated(names(config)) || !all(required %in% names(config)) ||
      length(setdiff(names(config), c(required, "reference_id", "parameters", "reference_species", "mapping_direction", "anatomical_region")))) stop("Config has missing, duplicate or unknown fields.")
  for (n in unique(c(setdiff(required, "input"), if ("reference_id" %in% names(config)) "reference_id"))) if (!is.character(config[[n]]) || length(config[[n]]) != 1L ||
      is.na(config[[n]]) || !nzchar(config[[n]])) stop("Config field must be a nonempty string: ", n)
  params <- config$parameters
  if (is.null(params)) params <- list()
  if (!is.list(params) || "job_id" %in% names(params)) stop("Use job_id at the top level only.")
  for (field in c("reference_species", "mapping_direction")) if (!is.null(config[[field]])) {
    if (!identical(config$method, "CAMERA-S")) stop("Cross-species top-level fields require method CAMERA-S.")
    if (!is.null(params[[field]]) && !identical(params[[field]], config[[field]])) stop("Conflicting top-level and parameters value for ", field)
    params[[field]] <- config[[field]]
  }
  if (!is.null(config$anatomical_region)) {
    if (!config$method %in% c("CAMERA", "CAMERA-A")) stop("Top-level anatomical_region requires CAMERA or CAMERA-A.")
    if (!is.null(params$anatomical_region) && !identical(params$anatomical_region, config$anatomical_region)) stop("Conflicting anatomical_region values.")
    params$anatomical_region <- config$anatomical_region
  }
  params$job_id <- config$job_id
  engine <- new.env(parent = baseenv())
  source(file.path(root, "R/camera_engine.R"), local = engine)
  result <- engine$run_camera(config$input, config$method, config$species, config$tissue,
                             config$output_dir, params, config$reference_id)
  cat(jsonlite::toJSON(result[c("ok", "status", "job_id", "output_dir", "error")], auto_unbox = TRUE, null = "null"), "\n")
  if (isTRUE(result$ok)) 0L else 1L
}, error = function(e) {
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    cat(jsonlite::toJSON(list(ok = FALSE, status = "failed", error = list(code = "CLI_CONFIG_ERROR", message = conditionMessage(e))),
                        auto_unbox = TRUE), "\n", file = stderr())
  } else cat(conditionMessage(e), "\n", file = stderr())
  2L
})
quit(save = "no", status = exit_code, runLast = FALSE)
