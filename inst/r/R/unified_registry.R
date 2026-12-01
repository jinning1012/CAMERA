# Shared selection policy. Existing method adapters retain their scientific calculations.
camera_registry_verify_file <- function(d, missing_code = 'MISSING_DEPENDENCY') {
  p <- camera_require_internal_absolute(d$file_path)
  if (!is.character(p) || length(p)!=1L || !file.exists(p) || dir.exists(p)) camera_abort(missing_code, paste('Missing pinned resource:',p))
  invisible(TRUE)
}
camera_registry_read <- function(registry_file) {
  snapshot <- camera_read_pinned_json(registry_file)
  r <- snapshot$value
  attr(r,'file_checksum') <- snapshot$checksum
  if (!identical(r$schema_version,'camera-unified-development-1') || !identical(r$production_activation,FALSE) || !is.null(r$development_default)) camera_abort('INVALID_REGISTRY','Only explicit development selections are supported.')
  camera_registry_verify_file(r$vocabulary)
  if(!is.list(r$references) || !length(r$references)) camera_abort('INVALID_REGISTRY','Registry has no resource records.')
  required <- c('reference_id','reference_version','species','tissue','context_level','reference_family','resource_role',
    'supported_methods','file_path','feature_profile','validation_status','availability_status','release_status','data_scope','execution_adapter')
  for(s in r$references) {
    if(!all(required %in% names(s)) || !identical(s$release_status,'development_only') ||
       !s$availability_status %in% c('available','unavailable')) camera_abort('INVALID_REGISTRY','Incomplete or nondevelopment resource record.')
  }
  r
}
camera_standard_parameters <- function(parameters,core,species,tissue) {
  if (!is.list(parameters)) camera_abort("INVALID_PARAMETERS", "parameters must be a uniquely named list.")
  if (!is.null(parameters$anatomical_region)) camera_abort('UNKNOWN_ANATOMICAL_REGION','Standard CAMERA selects regions through tissue; omit anatomical_region.')
  camera_parameters(parameters,core)
}
resolve_camera_reference <- function(method,species,tissue,anatomical_region=NULL,reference_species=NULL,reference_id=NULL,
                                     mapping_direction=NULL,registry_file=file.path(runtime_root,'configs/development_registry.json'),
                                     mapping_mode='auto',unseen_region=FALSE) {
  for(n in c('method','species','tissue')) camera_scalar_string(get(n),n)
  if(!method %in% c('CAMERA','CAMERA-A','CAMERA-S','CAMERA-T')) camera_abort('INVALID_METHOD','Unknown method.')
  if(!species %in% c('human','mouse')) camera_abort('UNSUPPORTED_SPECIES','Species must be human or mouse.')
  r<-camera_registry_read(registry_file)
  candidates<-Filter(function(x) method %in% unlist(x$supported_methods) && species %in% unlist(x$species) && (identical(tissue,x$tissue) || (method=='CAMERA-T' && identical(x$tissue_scope,'user_metadata_only'))) &&
    (is.null(anatomical_region) || anatomical_region %in% c(x[["anatomical_region"]],unlist(x$anatomical_regions))),r$references)
  if(is.null(reference_id)) {
    if(length(candidates)>1L) camera_abort('AMBIGUOUS_REFERENCE','Multiple resources match; select an explicit reference_id.')
    if(method=='CAMERA' && length(candidates)==1L) reference_id<-candidates[[1]]$reference_id
    else camera_abort(if(method=='CAMERA' && !length(candidates))'REFERENCE_NOT_FOUND' else if(method=='CAMERA-A')'REFERENCE_REQUIRED' else 'REFERENCE_SELECTION_REQUIRED','No unique standard species/tissue reference, or explicit reference_id required for this method.')
  }
  camera_scalar_string(reference_id,'reference_id')
  selected<-Filter(function(x)identical(x$reference_id,reference_id),r$references)
  if(!length(selected)) camera_abort(if(method=='CAMERA-S')'BUNDLE_NOT_FOUND' else 'REFERENCE_NOT_FOUND','Unknown registered reference ID.')
  if(length(selected)!=1L) camera_abort('AMBIGUOUS_REFERENCE','Duplicate reference identity.')
  s<-selected[[1]]
  if(!method %in% unlist(s$supported_methods)) camera_abort('REFERENCE_INELIGIBLE','Selected resource does not support requested method.')
  if(!species %in% unlist(s$species)) camera_abort('REFERENCE_SPECIES_MISMATCH','Query species differs from selected resource.')
  if(!identical(tissue,s$tissue) && !(method=='CAMERA-T' && identical(s$tissue_scope,'user_metadata_only'))) camera_abort('UNSUPPORTED_TISSUE','Tissue differs from selected resource; no fallback.')
  regions<-c(s[["anatomical_region"]],unlist(s$anatomical_regions))
  if(length(regions)) {
    if(is.null(anatomical_region)) camera_abort('ANATOMICAL_REGION_REQUIRED','An exact anatomical region is required.')
    camera_scalar_string(anatomical_region,'anatomical_region')
    if(method=='CAMERA-A') {if(s$execution_adapter=='camera_a_brain') camera_a_brain_region_context(anatomical_region,regions,mapping_mode,unseen_region) else camera_a_region_context(anatomical_region,regions,mapping_mode,unseen_region)}
    else if(!anatomical_region %in% regions) camera_abort('UNKNOWN_ANATOMICAL_REGION','Region is unknown or differs from selected reference.')
  } else if(!is.null(anatomical_region)) camera_abort('UNKNOWN_ANATOMICAL_REGION','Selected resource has no anatomical-region selector.')
  if(method=='CAMERA-S') {
    if(is.null(reference_species) || !reference_species %in% c('human','mouse') || identical(species,reference_species) ||
       !identical(mapping_direction,paste(species,reference_species,sep='_to_'))) camera_abort('UNSUPPORTED_SPECIES_PAIR','Explicit opposite reference species and matching direction required.')
  } else if(!is.null(reference_species) || !is.null(mapping_direction)) camera_abort('UNSUPPORTED_SPECIES_PAIR','Cross-species parameters require CAMERA-S.')
  if(!identical(s$release_status,'development_only') || !camera_registry_scope_allowed(s) || !identical(s$availability_status,'available')) camera_abort(if(method=='CAMERA-S')'BUNDLE_INELIGIBLE' else 'REFERENCE_INELIGIBLE',paste('Resource unavailable:',s$unavailable_reason))
  expected<-switch(s$execution_adapter,legacy_standard='native_METATF',cardiac_standard='within_region_METATF',brain_standard='within_region_METATF',camera_a='cross_region_common_METATF',camera_a_brain='cross_region_common_METATF',camera_s='paired_native_METATF',camera_t='EC323_complete_METATF',NULL)
  if(is.null(expected) || !identical(s$feature_profile,expected)) camera_abort('INVALID_FEATURE_PROFILE','Resource feature profile is incompatible with its adapter.')
  camera_registry_verify_file(s,'REFERENCE_NOT_FOUND')
  s$file_checksum <- paste0('sha256:',camera_sha256(s$file_path)) # Observed provenance, never an acceptance pin.
  list(entry=s,registry_version=r$registry_version,registry_checksum=attr(r,'file_checksum'),anatomical_region=anatomical_region)
}
camera_registry_load_standard <- function(selection,species,tissue,limits) {
  s<-selection$entry
  if(s$execution_adapter=='legacy_standard') {
    resolved<-camera_resolve_reference(s$reference_id,species,if(is.null(s$reference_tissue))tissue else s$reference_tissue,s$backend_config,limits,camera_registry_backend_pin(selection))
    camera_registry_check_loaded(selection,resolved$manifest)
    return(resolved)
  }
  if(s$execution_adapter=='brain_standard') {
    if(file.info(s$file_path)$size>limits$max_reference_bytes) camera_abort('RESOURCE_LIMIT','Brain reference exceeds limit.')
    obj<-readRDS(s$file_path);camera_registry_verify_file(s)
    if(!identical(obj$reference_id,s$reference_id) || !identical(obj$reference_version,s$reference_version) ||
       !identical(obj$species,species) || !identical(obj$tissue,s$reference_tissue) ||
       !identical(obj$anatomical_region,s$reference_anatomical_region) || !identical(obj$data_scope,s$data_scope) ||
       !identical(obj$projection_profile,'within_region_METATF') || !identical(obj$feature_genes,obj$within_region_METATF) ||
       !identical(obj$feature_genes,unlist(s$ordered_features,use.names=FALSE)) ||
       !identical(obj$cell_type_names,unlist(s$ordered_labels,use.names=FALSE)) ||
       !identical(obj$cell_type_ids,unlist(s$cell_type_ids,use.names=FALSE))) camera_abort('INVALID_REFERENCE','Brain regional identity/profile/order mismatch.')
    s$reference_file<-s$file_path
    return(list(object=obj,manifest=s,registry_checksum=selection$registry_checksum))
  }
  if(file.info(s$file_path)$size>limits$max_reference_bytes) camera_abort('RESOURCE_LIMIT','Compact regional reference exceeds memory limit.')
  obj<-readRDS(s$file_path);camera_registry_verify_file(s)
  if(!identical(obj$reference_id,s$reference_id) || !identical(obj$reference_version,s$reference_version) ||
     !identical(obj$region_key,s$reference_anatomical_region) || !identical(obj$derived_reference,s$derived) ||
     !identical(obj$feature_profile,'within_region_METATF') || !identical(obj$feature_genes,obj$within_region_METATF) ||
     !identical(obj$feature_genes,unlist(s$ordered_features,use.names=FALSE)) ||
     !identical(obj$cell_type_names,unlist(s$ordered_labels,use.names=FALSE)) ||
     !identical(obj$cell_type_ids,unlist(s$cell_type_ids,use.names=FALSE)) || !isTRUE(obj$no_leave_out)) camera_abort('INVALID_REFERENCE','Frozen regional identity/profile/order differs from registry.')
  s$reference_file<-s$file_path
  list(object=obj,manifest=s,registry_checksum=selection$registry_checksum)
}
get_supported_options <- function(registry_file=file.path(runtime_root,'configs/development_registry.json')) {
  r<-camera_registry_read(registry_file)
  vocabulary<-camera_read_pinned_json(r$vocabulary$file_path,expected_checksum=r$vocabulary$file_checksum)$value
  options<-list(); checked<-new.env(parent=emptyenv())
  for(s in r$references) {
    reason<-s$unavailable_reason
    if(identical(s$availability_status,'available')) reason<-tryCatch({
      expected<-switch(s$execution_adapter,legacy_standard='native_METATF',cardiac_standard='within_region_METATF',brain_standard='within_region_METATF',camera_a='cross_region_common_METATF',camera_a_brain='cross_region_common_METATF',camera_s='paired_native_METATF',camera_t='EC323_complete_METATF',NULL)
      if(is.null(expected) || !identical(s$feature_profile,expected) || !camera_registry_scope_allowed(s)) camera_abort('REFERENCE_INELIGIBLE','Invalid profile or data scope.')
      for(d in list(s)) {
        key<-d$file_path
        if(!exists(key,checked,inherits=FALSE)) {camera_registry_verify_file(d);assign(key,TRUE,checked)}
      };NULL
    },error=function(e)conditionMessage(e))
    regions<-c(s[["anatomical_region"]],unlist(s$anatomical_regions));if(!length(regions))regions<-NA_character_
    for(method in unlist(s$supported_methods)) for(species in unlist(s$species)) for(region in regions) {
      v<-Filter(function(x)identical(x$key,region),vocabulary$regions);v<-if(length(v))v[[1]] else NULL
      required<-c(if(method=='CAMERA')c('species','tissue') else 'reference_id',if(!is.na(region))'anatomical_region',if(method=='CAMERA-S')c('reference_species','mapping_direction'),if(method=='CAMERA-T')'endothelial_only')
      target<-if(method=='CAMERA-S')setdiff(c('human','mouse'),species) else NULL
      options[[length(options)+1L]]<-list(method=method,species=species,tissue=s$tissue,anatomical_region=if(is.na(region))NULL else region,
        display_label=if(s$execution_adapter=='camera_a_brain')region else if(is.null(v))s$tissue else v$display_label,derived=if(is.null(v))NULL else v$derived,
        reference_id=s$reference_id,reference_version=s$reference_version,reference_family=s$reference_family,feature_profile=s$feature_profile,
        tissue_scope=s$tissue_scope,training_tissues=s$training_tissues,externally_tested_tissues=s$externally_tested_tissues,input_requirements=s$input_requirements,
        reference_species=target,mapping_direction=if(!is.null(target))paste(species,target,sep='_to_') else NULL,
        required_parameters=as.list(required),runtime_implemented=TRUE,development_available=is.null(reason) && s$availability_status=='available',production_available=FALSE,
        scientifically_validated=FALSE,scientific_validation_status='external_predictive_validation_incomplete',
        validation_evidence=s$validation_status,reference_release_status=s$release_status,data_scope=s$data_scope,converged=s$converged,nonconvergence_acceptance=s$nonconvergence_acceptance,
        training_tissue_partition_count=if(method=='CAMERA-T')22L else NULL,retained_training_tissue_count=if(method=='CAMERA-T')length(s$training_tissues) else NULL,
        training_source_evaluation=s$training_source_evaluation,unavailable_reason=reason,known_limitations=s$known_limitations)
    }
  }
  list(schema_version=r$schema_version,registry_version=r$registry_version,registry_checksum=attr(r,'file_checksum'),
    methods=lapply(c('CAMERA','CAMERA-A','CAMERA-S','CAMERA-T'),function(m) {available<-any(vapply(options,function(o)identical(o$method,m)&&isTRUE(o$development_available),logical(1)));list(method=m,runtime_implemented=TRUE,development_available=available,production_available=FALSE,scientifically_validated=FALSE,scientific_validation_status='external_predictive_validation_incomplete',unavailable_reason=if(!available)'No verified development resource available' else NULL)}),
    camera_a_unseen_capabilities=lapply(Filter(function(s)s$execution_adapter %in% c('camera_a','camera_a_brain'),r$references),function(s) list(
      method='CAMERA-A',species=s$species,tissue=s$tissue,reference_id=s$reference_id,
      supports_unseen_region=any(vapply(options,function(o)identical(o$reference_id,s$reference_id)&&isTRUE(o$development_available),logical(1))),
      mapping_modes=c('auto','fitted','unseen_identity'),unseen_mapping_mode='unseen_identity',requires_explicit_unseen_selection=TRUE,
      established_unseen_regions=if(s$execution_adapter=='camera_a_brain')setdiff(c('amygdala','basal_forebrain','cerebellum','frontal_cortex','hippocampus','hypothalamus','limbic_cortex','medulla_oblongata','midbrain','occipital_cortex','olfactory_cortex','parietal_cortex','pituitary_gland','pons','temporal_cortex','thalamus'),unlist(s$anatomical_regions)) else c('sinoatrial_node','iliac_artery'),custom_region_declaration='mapping_mode=unseen_identity or auto plus unseen_region=true; caller confirms anatomical context for the selected tissue; canonical key, not alias/typo',
      candidate_policy=if(s$execution_adapter=='camera_a_brain')'historical brain region_restrict_rule; no neighboring-region substitution' else 'historical cardiac global exclusion; iliac vascular exclusion; no neighboring-region substitution',
      development_only=TRUE,production_available=FALSE,scientifically_validated=FALSE)),
    contexts=options,anatomical_vocabulary=vocabulary,unavailable_contexts=list())
}

# Adapter configurations are dependencies of the unified selection, not a second mutable selection.
camera_registry_backend_pin <- function(selection) NULL
camera_registry_check_loaded <- function(selection,manifest) {
  s<-selection$entry
  if(s$execution_adapter=='camera_s') {
    if(!identical(manifest$bundle_id,s$reference_id))camera_abort('REFERENCE_IDENTITY_MISMATCH','Loaded S bundle ID differs from selection.')
  } else if(!identical(manifest$reference_id,s$reference_id)||!identical(manifest$reference_version,s$reference_version))
    camera_abort('REFERENCE_IDENTITY_MISMATCH','Loaded reference/version differs from selection.')
  invisible(TRUE)
}

camera_registry_scope_allowed <- function(s) {
  identical(s$data_scope,'full_declared_inputs') || (identical(s$execution_adapter,'brain_standard') && identical(s$data_scope,'curated_verified_subset') && identical(s$validation_status,'validated_development')) || (identical(s$execution_adapter,'camera_a_brain') && identical(s$tissue,'brain') && (identical(s$data_scope,'curated_verified_subset') || (identical(s$data_scope,'full16_verified_and_user_authorized_sources') && identical(s$reference_family,'brain_sample_balanced_full16') && length(s$anatomical_regions)==16L)) && s$validation_status %in% c('validated_development','validated_algebra_user_accepted_nonconvergence'))
}
