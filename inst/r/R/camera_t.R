# CAMERA-T inference only: no SVD, solve, fitting, tissue selection or EC classifier.
camera_t_parameters <- function(parameters,core,species) {
  if(!is.list(parameters))camera_abort('INVALID_PARAMETERS','parameters must be a named list.')
  if(!identical(species,'human'))camera_abort('UNSUPPORTED_CAMERA_T_CONTEXT','This frozen Model2 supports human EC-only input.')
  if(!identical(parameters$endothelial_only,TRUE))camera_abort('EC_ONLY_INPUT_REQUIRED','Supply preselected endothelial cells and parameters.endothelial_only=true; the runtime does not select ECs.')
  if(!is.null(parameters$algorithm) && (!is.list(parameters$algorithm)||length(parameters$algorithm)))camera_abort('INVALID_PARAMETERS','CAMERA-T Model2 parameters are frozen; annotation or fitting overrides are not accepted.')
  p<-parameters;p$endothelial_only<-NULL
  p<-camera_parameters(p,core);p$algorithm<-list();p$endothelial_only<-TRUE
  p
}
camera_t_load <- function(selection,limits) {
  s<-selection$entry
  if(file.info(s$file_path)$size>limits$max_reference_bytes)camera_abort('RESOURCE_LIMIT','Model2 bundle exceeds configured compact reference limit.')
  b<-readRDS(s$file_path);camera_registry_verify_file(s)
  if(!identical(b$bundle_id,s$reference_id)||!identical(b$reference_version,s$reference_version))camera_abort('INVALID_CAMERA_T_BUNDLE','Bundle identity differs from registry.')
  camera_t_validate(b)
  b
}
camera_t_validate <- function(b) {
  fail<-function(message)camera_abort('INVALID_CAMERA_T_BUNDLE',message)
  if(!identical(b$schema_version,'camera-t-model2-1')||!identical(b$feature_profile,'EC323_complete_METATF')||
     !identical(b$release_status,'development_only')||!identical(b$species,'human'))fail('Unsupported Model2 schema/profile.')
  g<-b$genes;meta<-b$prototype_metadata;k<-b$lookup$cluster;d<-b$parameters$rank
  if(!is.character(g)||anyDuplicated(g)||length(g)!=1091L||!identical(dim(b$U),c(1091L,323L))||
     !identical(dim(b$R),c(323L,323L))||!identical(dim(b$H),c(68L,323L))||!identical(dim(b$Z),c(1091L,323L))||
     !identical(dim(b$T),c(323L,323L))||d!=323L||length(b$source_center)!=d||length(b$target_center)!=d)fail('Invalid feature, coefficient, center or consensus dimensions.')
  if(!identical(rownames(b$U),g)||!identical(rownames(b$Z),g)||!identical(colnames(b$Z),meta$prototype_id)||
     !identical(rownames(b$T),meta$prototype_id)||!identical(rownames(b$H),k)||anyDuplicated(k)||
     !identical(k,as.character(sort(as.numeric(unique(meta$cluster)))))||
     !identical(b$lookup$subclass,as.character(meta$subclass[match(k,meta$cluster)])))fail('Invalid ordered identities or subclass lookup.')
  if(!identical(b$parameters$lambda,0.001)||!identical(b$parameters$regularization,'identity')||
     !identical(b$parameters$centering,'global_weighted')||!identical(b$parameters$normalization,'log1p(10000 * counts / all-gene library size)'))fail('Model2 parameters changed.')
  for(n in c('Z','U','T','H','R','source_center','target_center'))if(!all(is.finite(b[[n]])))fail('Nonfinite model component.')
  if(max(abs(t(b$Z)%*%b$U-b$T))>1e-9||max(abs(crossprod(b$U)-diag(d)))>1e-9)fail('Projection coupling failed.')
  invisible(TRUE)
}
camera_t <- function(normalized,b,tissue) {
  Q<-as.matrix(Matrix::t(normalized[b$genes,,drop=FALSE]) %*% b$U)
  mapped<-sweep(sweep(Q,2L,b$source_center,'-')%*%b$R,2L,b$target_center,'+')
  n<-nrow(Q);nc<-nrow(b$H)
  distances<-matrix(NA_real_,n,nc,dimnames=list(rownames(Q),rownames(b$H)))
  nearest<-second<-integer(n);tie<-logical(n)
  for(i in seq_len(n)) {
    distances[i,]<-sqrt(rowSums(sweep(b$H,2L,as.numeric(mapped[i,]),'-')^2))
    ordered<-order(distances[i,],seq_len(nc),method='radix')
    nearest[i]<-ordered[1L];second[i]<-ordered[2L]
    tie[i]<-sum(distances[i,]==distances[i,nearest[i]])>1L
  }
  idx<-cbind(seq_len(n),nearest);idx2<-cbind(seq_len(n),second)
  # Public display labels; the frozen reference lookup and numerical model remain unchanged.
  label<-paste0('EC cluster ',b$lookup$cluster[nearest])
  signal<-as.numeric(Matrix::colSums(normalized[b$genes,,drop=FALSE]))>0
  ann<-data.frame(cell_id=rownames(Q),cell_type=label,status='nearest_consensus_unthresholded',
    predicted_cluster_id=b$lookup$cluster[nearest],predicted_cluster_label=label,predicted_subclass=b$lookup$subclass[nearest],
    nearest_consensus_distance=distances[idx],next_nearest_consensus_distance=distances[idx2],distance_margin=distances[idx2]-distances[idx],
    nearest_distance_tie=tie,has_reference_feature_signal=signal,query_tissue=tissue,reference_context='EC323 cross-tissue states',stringsAsFactors=FALSE)
  list(labels=stats::setNames(label,rownames(Q)),annotation=ann,predicted_cluster=stats::setNames(ann$predicted_cluster_id,rownames(Q)),
    predicted_subclass=stats::setNames(ann$predicted_subclass,rownames(Q)),projected_embedding=Q,mapped_embedding=mapped,
    reference_coordinates=b$H,cell_consensus_distances=distances,
    diagnostics=list(genes_used=b$genes,gene_fraction=1,missing_reference_genes=character(),basis_source='stored_EC323_full_training_basis',rank=b$parameters$rank,
      rule='unthresholded per-cell nearest ordinary consensus; stable first-min tie rule',distance_semantics='Euclidean distances and margins, not probabilities or calibrated confidence',tissue_role='metadata_only',n_zero_reference_feature_signal=sum(!signal)))
}
