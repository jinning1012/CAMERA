# Single installation-root resolver. No cwd fallback and no server-specific location.
resolve_camera_home <- function(anchor) {
  requested <- '' # Installed package owns its pinned runtime; ignore web deployment environment.
  candidate <- if(nzchar(requested)) requested else {
    p <- normalizePath(anchor,mustWork=TRUE)
    if(basename(dirname(p)) %in% c('R','scripts','tests')) dirname(dirname(p)) else dirname(p)
  }
  if(!startsWith(candidate,'/') || !dir.exists(candidate)) stop('INSTALLATION_ERROR: CAMERA_HOME must be an existing absolute installation directory.')
  root <- normalizePath(candidate,mustWork=TRUE)
  required <- c('PACKAGE.json','R/camera_engine.R','R/camera_home.R','core/02_metatf_functions.R','configs/development_registry.json')
  if(!all(file.exists(file.path(root,required)))) stop('INSTALLATION_ERROR: incompatible CAMERA_HOME; required installation files are absent. No fallback attempted.')
  if(!requireNamespace('jsonlite',quietly=TRUE))stop('INSTALLATION_ERROR: jsonlite is required; install the declared environment.')
  marker<-jsonlite::read_json(file.path(root,'PACKAGE.json'))
  if(!identical(marker$schema,'camera-portable-1') || !identical(marker$name,'CAMERA-WebTools'))stop('INSTALLATION_ERROR: incompatible package marker.')
  root
}
# Internal paths can never escape the installation, including through symlinks.
camera_internal_path <- function(path) {
  if(!is.character(path) || length(path)!=1L || is.na(path) || !nzchar(path) || startsWith(path,'/') || any(strsplit(path,'/',fixed=TRUE)[[1]] %in% c('..','.')) || grepl('\\\\',path))
    stop('INSTALLATION_PATH_INVALID: internal resource must be a safe installation-relative path.')
  joined<-file.path(runtime_root,path)
  if(file.exists(joined)) {
    real<-normalizePath(joined,mustWork=TRUE)
    if(!startsWith(real,paste0(runtime_root,'/')))stop('INSTALLATION_PATH_INVALID: internal resource symlink escapes installation.')
    real
  } else joined
}
camera_resolve_configuration_paths <- function(x) {
  # Only explicit resource prefixes are operational. Historical strings are metadata.
  if(is.list(x))return(lapply(x,camera_resolve_configuration_paths))
  if(is.character(x)) {
    take<-grepl('^(references|configs|core|registry)/',x)
    if(any(take))x[take]<-vapply(x[take],camera_internal_path,character(1))
  }
  x
}
camera_require_internal_absolute <- function(path) {
  if(!is.character(path) || length(path)!=1L || !startsWith(path,paste0(runtime_root,'/')))
    stop('INSTALLATION_PATH_INVALID: resolved resource is outside this installation.')
  relative<-substring(path,nchar(runtime_root)+2L)
  camera_internal_path(relative)
}
camera_user_path <- function(path) {
  if(!is.character(path) || length(path)!=1L || is.na(path))return(path)
  if(startsWith(path,'/'))path else camera_internal_path(path)
}
