args0<-grep('^--file=',commandArgs(FALSE),value=TRUE)
entry_arg<-sub('^--file=','',args0[[1]]);if(!file.exists(entry_arg))entry_arg<-gsub('~+~',' ',entry_arg,fixed=TRUE)
entry<-normalizePath(entry_arg,mustWork=TRUE)
locator<-new.env(parent=baseenv());sys.source(file.path(dirname(dirname(entry)),'R/camera_home.R'),locator)
root<-locator$resolve_camera_home(entry)
for(p in c('Matrix','jsonlite','digest'))if(!requireNamespace(p,quietly=TRUE))stop('INSTALLATION_ERROR: missing R package ',p)
source(file.path(root,'R/camera_engine.R'))
e<-environment(run_camera);core<-e$camera_load_core()$functions
# Validate live models and configurations; historical hashes are not acceptance gates.
r<-e$camera_registry_read(file.path(root,'configs/development_registry.json'));checks<-list()
for(s in r$references) {
 if(s$availability_status!='available')next
 species<-unlist(s$species,use.names=FALSE)[[1]]
 region<-c(s[['anatomical_region']],unlist(s$anatomical_regions,use.names=FALSE));region<-if(length(region))region[[1]] else NULL
 pars<-if(s$execution_adapter %in% c('camera_a','camera_a_brain'))list(anatomical_region=region) else if(s$execution_adapter=='camera_t')list(endothelial_only=TRUE) else if(s$execution_adapter=='camera_s')list(reference_species='mouse',mapping_direction='human_to_mouse') else list()
 selection<-resolve_camera_reference(unlist(s$supported_methods)[[1]],species,s$tissue,region,pars$reference_species,s$reference_id,pars$mapping_direction)
 if(s$execution_adapter=='camera_a') {
  pp<-e$camera_a_parameters(pars,core,species,s$tissue);b<-e$camera_a_resolve_bundle(s$reference_id,pp,s$backend_config,e$camera_registry_backend_pin(selection));e$camera_registry_check_loaded(selection,b$manifest);e$camera_a_validate_bundle(b$object)
 } else if(s$execution_adapter=='camera_a_brain') {
  pp<-e$camera_a_parameters(pars,core,species,s$tissue);e$camera_a_brain_load(selection,pp$limits)
 } else if(s$execution_adapter=='camera_s') {
  pp<-e$camera_s_parameters(pars,core,species);b<-e$camera_s_resolve_bundle(s$reference_id,species,s$tissue,pp,s$backend_config,e$camera_registry_backend_pin(selection));e$camera_registry_check_loaded(selection,b$manifest);e$camera_s_validate_bundle(b,core)
 } else if(s$execution_adapter=='camera_t') {
  pp<-e$camera_t_parameters(pars,core,species);e$camera_t_load(selection,pp$limits)
 } else {
  b<-e$camera_registry_load_standard(selection,species,s$tissue,e$camera_parameters(list(),core)$limits);e$camera_validate_reference(b,species,if(is.null(s$reference_tissue))s$tissue else s$reference_tissue,core)
 }
 checks[[length(checks)+1L]]<-list(reference_id=s$reference_id,passed=TRUE)
}
options<-get_supported_options();stopifnot(length(options$contexts)>0L,all(vapply(options$contexts,`[[`,logical(1),'development_available')))
args<-commandArgs(TRUE);report<-if(length(args))args[[1]] else tempfile('camera-installation-',fileext='.json')
stopifnot(dir.exists(dirname(report)),!file.exists(report))
jsonlite::write_json(list(ok=TRUE,package_root=root,reference_checks=checks,available_contexts=length(options$contexts),production_available=FALSE,R=R.version.string,packages=lapply(c('Matrix','jsonlite','digest'),function(p)list(name=p,version=as.character(utils::packageVersion(p)))),writable_report=report),report,pretty=TRUE,auto_unbox=TRUE)
cat('INSTALLATION_OK',length(checks),'available references;','report:',report,'\n')
