# Frozen brain CAMERA-A inference. No fitting and no common-space reconstruction.
camera_a_brain_region_context <- function(region, known, mapping_mode='auto', unseen_region=FALSE) {
  camera_scalar_string(region,'anatomical_region')
  if(!mapping_mode %in% c('auto','fitted','unseen_identity'))camera_abort('INVALID_MAPPING_MODE','Invalid brain mapping mode.')
  if(!is.logical(unseen_region) || length(unseen_region)!=1L || is.na(unseen_region))camera_abort('INVALID_UNSEEN_DECLARATION','unseen_region must be boolean.')
  if(region %in% known) {
    if(mapping_mode=='unseen_identity' || isTRUE(unseen_region)) camera_abort('REGION_MODE_CONFLICT','A fitted brain region cannot be declared unseen.')
    return(list(is_unseen_region=FALSE,region_status='fitted_region',requested_mapping_mode=mapping_mode,resolved_mapping_mode='fitted',fitted_alignment_applied=TRUE))
  }
  if(mapping_mode=='fitted') camera_abort('REGION_MAPPING_UNAVAILABLE','No saved brain mapping for this region.')
  if(mapping_mode!='unseen_identity' && !isTRUE(unseen_region)) camera_abort('UNKNOWN_ANATOMICAL_REGION','Explicit unseen_identity or auto with unseen_region=true is required.')
  canonical <- c('amygdala','basal_forebrain','cerebellum','frontal_cortex','hippocampus','hypothalamus','limbic_cortex','medulla_oblongata','midbrain','occipital_cortex','olfactory_cortex','parietal_cortex','pituitary_gland','pons','temporal_cortex','thalamus')
  if(!grepl('^[a-z][a-z0-9]*(_[a-z0-9]+)*$',region) || nchar(region)>80L || region %in% c('brain','cortex','forebrain','hindbrain','fc','pfc'))
    camera_abort('AMBIGUOUS_ANATOMICAL_REGION','Use a precise canonical lowercase underscore brain region, not a broad region or alias.')
  if(grepl('(^|_)(heart|cardiac|aorta|artery|atrium|ventricle|sinoatrial|lung|liver|kidney)(_|$)',region)) camera_abort('UNSUPPORTED_CAMERA_A_CONTEXT','A brain bundle cannot annotate a nonbrain context.')
  if(!region %in% canonical && any(utils::adist(region,unique(c(known,canonical)))<=2L)) camera_abort('AMBIGUOUS_ANATOMICAL_REGION','Region resembles a known brain key; correct spelling before unseen inference.')
  list(is_unseen_region=TRUE,region_status=if(region %in% canonical)'known_anatomy_without_mapping' else 'explicitly_declared_unseen',requested_mapping_mode=mapping_mode,resolved_mapping_mode='unseen_identity',fitted_alignment_applied=FALSE)
}
camera_a_brain_validate <- function(b, entry) {
  check<-camera_a_require;s<-b$space;a<-b$alignment;g<-s$metatf_union;d<-s$rank
  check(identical(b$reference_id,entry$reference_id) && identical(b$reference_version,entry$reference_version) && identical(s$species,entry$species) && identical(s$tissue,'brain') && isTRUE(s$no_leave_out) && identical(b$data_scope,entry$data_scope) && b$data_scope %in% c('curated_verified_subset','full16_verified_and_user_authorized_sources') && identical(b$release_status,'staged') && !isTRUE(b$release_certified),'Brain identity or scope mismatch.')
  if(identical(b$data_scope,'full16_verified_and_user_authorized_sources')) {
    expected_regions<-c('amygdala','basal_forebrain','cerebellum','frontal_cortex','hippocampus','hypothalamus','limbic_cortex','medulla_oblongata','midbrain','occipital_cortex','olfactory_cortex','parietal_cortex','pituitary_gland','pons','temporal_cortex','thalamus')
    check(identical(b$reference_family,'brain_sample_balanced_full16') && identical(b$source_regions,expected_regions) && isTRUE(b$normalization_provenance$full_region_coverage) && isTRUE(b$normalization_provenance$all_used_caches_replayed),'Incomplete full16 brain bundle or provenance record.')
    check(all(vapply(a$region_models,function(m)m$n_anchor>=2L && identical(m$mapping_mode,'centered_linear'),logical(1))),'Full16 model contains an unfitted fallback mapping.')
  }
  check(identical(b$source_regions,unlist(entry$anatomical_regions,use.names=FALSE)) && identical(names(a$region_models),b$source_regions),'Brain fitted region membership differs.')
  check(identical(g,unlist(entry$ordered_features,use.names=FALSE)) && identical(rownames(s$U),g) && identical(names(s$feature_weights),g) && !anyDuplicated(g) && s$method=='weighted_union' && s$rho==0.5 && s$svd_tol==1e-8,'Brain ordered profile mismatch.')
  finite<-function(x,nr,nc)is.matrix(x) && is.numeric(x) && identical(dim(x),as.integer(c(nr,nc))) && all(is.finite(x))
  cmp<-colnames(s$U);meta<-s$column_metadata
  check(finite(s$U,length(g),d) && finite(s$Z_brain,length(g),nrow(meta)) && finite(s$T_brain,nrow(meta),d) && identical(rownames(s$T_brain),meta$column_id) && identical(colnames(s$Z_brain),meta$column_id) && identical(colnames(s$T_brain),cmp),'Invalid brain basis/prototype dimensions.')
  check(finite(a$H,length(a$cell_types),d) && finite(a$H_fit_target,length(a$cell_types),d) && identical(rownames(a$H),a$cell_types) && identical(dimnames(a$H),dimnames(a$H_fit_target)) && identical(colnames(a$H),cmp),'Invalid brain consensus.')
  check(a$max_iter==2000L && a$tol==1e-6 && a$lambda==0.1 && a$min_anchor_types==2L && a$anchor_weight_mode=='equal','Brain scientific configuration mismatch.')
  delta<-norm(a$H-a$H_fit_target,'F')/max(norm(a$H_fit_target,'F'),.Machine$double.eps)
  check(identical(a$converged,delta<a$tol) && a$n_iter<=a$max_iter && nrow(a$convergence_history)==a$n_iter && abs(utils::tail(a$convergence_history$delta,1)-delta)<1e-12,'Brain stopping record differs.')
  if(!isTRUE(a$converged)) check(identical(s$species,'human') && a$n_iter==2000L && isTRUE(entry$nonconvergence_acceptance$accepted),'Unconverged brain bundle lacks exact user acceptance.')
  weights<-0.5+0.5*rowMeans(s$marker_membership)
  check(identical(rownames(s$marker_membership),g) && max(abs(weights-s$feature_weights))<1e-12,'Brain recurrence weights differ.')
  orth<-max(abs(crossprod(s$U)-diag(d)));zw<-sweep(s$Z_brain,1,sqrt(s$feature_weights),'*')
  projection<-max(abs(crossprod(zw,s$U)-s$T_brain))
  check(orth<1e-8 && projection<1e-8,'Brain saved geometry mismatch.')
  mapped<-s$T_brain;maxeq<-0;maxcenter<-0
  shared<-names(which(table(meta$cell_type)>=2L))
  for(key in b$source_regions) {
    m<-a$region_models[[key]];idx<-which(meta$brain_region==key);T<-s$T_brain[idx,,drop=FALSE];rownames(T)<-meta$cell_type[idx]
    anchors<-rownames(T)[rownames(T)%in%shared];w<-m$anchor_weights
    check(finite(m$R,d,d) && identical(dimnames(m$R),list(cmp,cmp)) && identical(names(m$source_center),cmp) && identical(names(m$target_center),cmp) && all(is.finite(c(m$source_center,m$target_center))) && identical(anchors,m$anchor_cell_types) && m$n_anchor==length(anchors),'Invalid brain mapping axes or anchors.')
    if(length(anchors)) {
      check(length(w)==length(anchors) && max(abs(w-1/length(w)))<1e-12,'Invalid brain anchor weights.')
      X0<-T[anchors,,drop=FALSE];Y0<-a$H_fit_target[anchors,,drop=FALSE]
      ce<-max(abs(colSums(sweep(X0,1,w,'*'))-m$source_center),abs(colSums(sweep(Y0,1,w,'*'))-m$target_center));maxcenter<-max(maxcenter,ce)
      if(length(anchors)>=2L) {
        X<-sweep(X0,2,m$source_center,'-');Y<-sweep(Y0,2,m$target_center,'-')
        lhs<-crossprod(X,sweep(X,1,w,'*'))+a$lambda*diag(d);rhs<-crossprod(X,sweep(Y,1,w,'*'))+a$lambda*diag(d)
        eq<-max(abs(lhs%*%m$R-rhs))/max(1,max(abs(rhs)));maxeq<-max(maxeq,eq)
      } else check(max(abs(m$R-diag(d)))<1e-12,'Translation map must be identity linear part.')
    } else check(max(abs(m$R-diag(d)))<1e-12 && all(m$source_center==0) && all(m$target_center==0),'Invalid zero-anchor identity map.')
    mapped[idx,]<-sweep(sweep(T,2,m$source_center,'-')%*%m$R,2,m$target_center,'+')
  }
  he<-max(vapply(a$cell_types,function(ct)max(abs(colMeans(mapped[meta$cell_type==ct,,drop=FALSE])-a$H[ct,])),numeric(1)))
  check(maxcenter<1e-8 && maxeq<1e-8 && he<1e-8,'Brain mapping equations or final consensus mismatch.')
  list(n_features=length(g),rank=d,n_consensus_types=nrow(a$H),n_fitted_regions=length(b$source_regions),orthogonality_error=orth,projection_error=projection,normal_equation_error=maxeq,centering_error=maxcenter,consensus_error=he,converged=a$converged,final_delta=delta,nonconvergence_accepted=!a$converged && isTRUE(entry$nonconvergence_acceptance$accepted))
}
camera_a_brain_load <- function(selection, limits) {
  s<-selection$entry
  if(file.info(s$file_path)$size>limits$max_reference_bytes)camera_abort('RESOURCE_LIMIT','Brain bundle exceeds file limit.')
  camera_registry_verify_file(s);b<-readRDS(s$file_path);camera_registry_verify_file(s)
  if(as.numeric(utils::object.size(b))>limits$max_estimated_bytes)camera_abort('RESOURCE_LIMIT','Brain bundle exceeds memory limit.')
  list(object=b,validation=camera_a_brain_validate(b,s))
}
camera_a_brain_candidates <- function(b,region) {
  rule<-b$region_rules
  restricted<-unique(rule$cell_type);allowed<-rule$cell_type[rule$region==region]
  setdiff(rownames(b$alignment$H),setdiff(restricted,allowed))
}
camera_a_brain <- function(normalized,b,parameters,core) {
  s<-b$space;a<-b$alignment;key<-parameters$anatomical_region
  X<-normalized[s$metatf_union,,drop=FALSE]
  coords<-as.matrix(Matrix::t(Matrix::Diagonal(x=sqrt(s$feature_weights))%*%X)%*%s$U)
  dimnames(coords)<-list(colnames(X),colnames(s$U))
  unseen<-identical(parameters$resolved_mapping_mode,'unseen_identity')
  m<-if(unseen)NULL else a$region_models[[key]]
  mapped<-if(unseen)coords else sweep(sweep(coords,2,m$source_center,'-')%*%m$R,2,m$target_center,'+')
  labels<-camera_a_brain_candidates(b,key)
  if(!length(labels))camera_abort('NO_CANDIDATE_LABELS','Brain anatomy restrictions leave no candidates.')
  H<-a$H[labels,,drop=FALSE]
  result<-do.call(core$annotate_from_coords,c(list(query_coords=mapped,reference_coords=H,reference_labels=labels,has_signal=as.numeric(Matrix::colSums(X))>0 & rowSums(coords^2)>.Machine$double.eps^2),parameters$algorithm))
  result$projected_embedding<-coords;result$mapped_embedding<-mapped
  result$diagnostics$genes_used<-s$metatf_union;result$diagnostics$missing_reference_genes<-character();result$diagnostics$gene_fraction<-1
  result$diagnostics$basis_source<-'stored_brain_camera_a_common_space';result$diagnostics$candidate_policy<-'historical_brain_region_restrict_rule'
  result$diagnostics$candidate_labels<-labels;result$diagnostics$excluded_prediction_types<-setdiff(rownames(a$H),labels)
  result$diagnostics$resolved_mapping_mode<-parameters$resolved_mapping_mode;result$diagnostics$fitted_alignment_applied<-!unseen
  result
}
