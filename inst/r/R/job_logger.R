# Utilities shared by the isolated development runtime.
camera_abort <- function(code, message) {
  stop(structure(list(message = message, call = NULL, code = code),
                 class = c("camera_error", "error", "condition")))
}
camera_scalar_string <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x))
    camera_abort("INVALID_ARGUMENT", paste(name, "must be one nonempty string."))
  x
}
camera_time <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC")
camera_sha256 <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
camera_object_hash <- function(x) digest::digest(x, algo = "sha256", serialize = TRUE, serializeVersion = 3L)
camera_log <- function(job, level, message) {
  # Keep each event on one line; no count values, biological labels or metadata.
  cat(camera_time(), level, gsub("[\r\n]", " ", message), "\n",
      file = file.path(job$output_dir, "run.log"), append = TRUE)
}
camera_atomic <- function(path, writer) {
  tmp <- tempfile(pattern = paste0(".", basename(path), "."), tmpdir = dirname(path))
  writer(tmp)
  if (!file.rename(tmp, path)) camera_abort("OUTPUT_WRITE_FAILED", paste("Cannot commit", basename(path)))
  invisible(path)
}
camera_json <- function(x, path) camera_atomic(path, function(p)
  jsonlite::write_json(x, p, auto_unbox = TRUE, pretty = TRUE, null = "null",
                      na = "null", digits = NA, dataframe = "rows"))
camera_inside <- function(path, root) identical(path, root) || startsWith(path, paste0(root, "/"))
camera_create_job <- function(output_dir, job_id, root) {
  camera_scalar_string(output_dir, "output_dir")
  output_dir <- camera_user_path(output_dir)
  if (!startsWith(output_dir, "/")) camera_abort("OUTPUT_PATH_INVALID", "output_dir must be absolute.")
  output_dir <- sub("/+$", "", output_dir)
  link_target <- Sys.readlink(output_dir)
  if (file.exists(output_dir) || dir.exists(output_dir) || (!is.na(link_target) && nzchar(link_target)))
    camera_abort("OUTPUT_EXISTS", "Output path already exists; existing results are never reused or overwritten.")
  parent <- dirname(output_dir)
  if (!dir.exists(parent)) camera_abort("OUTPUT_PATH_INVALID", "Output parent must be an existing writable directory outside the installed package.")
  parent <- normalizePath(parent, mustWork = TRUE)
  if (camera_inside(parent, root)) camera_abort("OUTPUT_PATH_INVALID", "Package resources are read-only; choose an output directory outside the installed package.")
  # Portable CLI/R caller may explicitly select an external writable output parent.
  leaf <- basename(output_dir)
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$", leaf) || leaf %in% c(".", ".."))
    camera_abort("OUTPUT_PATH_INVALID", "Output directory name must be a simple job name.")
  if (is.null(job_id)) job_id <- leaf
  camera_scalar_string(job_id, "job_id")
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$", job_id)) camera_abort("INVALID_ARGUMENT", "Invalid job_id.")
  target <- file.path(parent, leaf)
  if (!dir.create(target, showWarnings = FALSE)) camera_abort("OUTPUT_EXISTS", "Cannot exclusively create a new job directory.")
  job <- list(job_id = job_id, output_dir = target, started_at = camera_time(), started = Sys.time())
  camera_log(job, "INFO", "Job created; development-only runtime.")
  camera_json(list(job_id = job_id, status = "running", started_at = job$started_at), file.path(target, "status.json"))
  job
}

# Read a configuration snapshot once and retain the checksum of those exact bytes.
# Atomic registry replacement during a job either yields one coherent snapshot or fails closed.
camera_read_pinned_json <- function(path, simplifyVector=FALSE, expected_checksum=NULL) {
  path <- camera_require_internal_absolute(path)
  if(!file.exists(path)||dir.exists(path))camera_abort('REGISTRY_NOT_FOUND','Required registry/configuration file is absent.')
  before<-paste0('sha256:',camera_sha256(path))
  value<-tryCatch(jsonlite::read_json(path,simplifyVector=simplifyVector),error=function(e)camera_abort('INVALID_REGISTRY','Cannot parse registry/configuration JSON.'))
  after<-paste0('sha256:',camera_sha256(path))
  if(!identical(before,after))camera_abort('REGISTRY_CHANGED','Registry/configuration changed while reading; retry as a new job.')
  value <- camera_resolve_configuration_paths(value)
  list(value=value,checksum=before)
}
