# Load with source('/absolute/path/runtime/R/camera_engine.R').
# Public inference and registry interfaces share a private implementation environment.
run_camera <- (function(source_path) {
  locator <- new.env(parent=baseenv())
  sys.source(file.path(dirname(source_path),"camera_home.R"),envir=locator)
  root <- locator$resolve_camera_home(source_path)
  engine <- new.env(parent = baseenv())
  for (package in c("Matrix", "jsonlite", "digest")) {
    if (!requireNamespace(package, quietly = TRUE)) stop("Missing installed dependency: ", package, "; no automatic installation is performed.")
  }
  for (module in c("camera_home.R", "job_logger.R", "input_validation.R", "input_reader.R", "query_preprocessing.R",
                   "reference_resolver.R", "reference_validator.R", "camera_standard.R", "camera_s_parameters.R", "camera_s_bundle.R", "camera_s.R", "camera_a_parameters.R", "camera_a_bundle.R", "camera_a.R", "camera_a_brain.R", "output_writer.R", "unified_registry.R", "camera_t.R"))
    sys.source(file.path(root, "R", module), envir = engine)
  engine$runtime_root <- root
  engine$camera_run <- eval(quote(function(count_matrix, method, species, tissue, output_dir,
                                          parameters = list(), reference_id = NULL) {
    job <- NULL
    context <- list(runtime_root = runtime_root, method = method, species = species, tissue = tissue,
                    reference_id = reference_id, warnings = character())
    # Invalid caller objects must not leak into JSON while reporting argument errors.
    for (n in c("method", "species", "tissue", "reference_id")) {
      value <- context[[n]]
      if (!is.character(value) || length(value) != 1L || is.na(value)) context[n] <- list(NULL)
    }
    tryCatch({
      job_id <- if (is.list(parameters)) parameters$job_id else NULL
      job <- camera_create_job(output_dir, job_id, runtime_root)
      withCallingHandlers({
        camera_scalar_string(method, "method"); camera_scalar_string(species, "species"); camera_scalar_string(tissue, "tissue")
        if (!method %in% c("CAMERA", "CAMERA-S", "CAMERA-A", "CAMERA-T")) camera_abort("INVALID_METHOD", "Unknown method.")
        if (!species %in% c("human", "mouse")) camera_abort("UNSUPPORTED_SPECIES", "Species must be explicit human or mouse.")
        core <- camera_load_core()
        context$core_identity <- list(file = core$path, sha256 = core$sha256,
                                      reused = c("annotate_metatf", "project_query_to_space", "annotate_from_coords"))
        context$parameters <- if (method == "CAMERA-T") camera_t_parameters(parameters, core$functions, species) else if (method == "CAMERA-S") camera_s_parameters(parameters, core$functions, species) else if (method == "CAMERA-A") camera_a_parameters(parameters, core$functions, species, tissue) else camera_standard_parameters(parameters, core$functions, species, tissue)
        selection <- resolve_camera_reference(method, species, tissue, context$parameters$anatomical_region,
          context$parameters$reference_species, reference_id, context$parameters$mapping_direction,
          mapping_mode=if(method=="CAMERA-A")context$parameters$mapping_mode else "auto",
          unseen_region=if(method=="CAMERA-A")context$parameters$unseen_region else FALSE)
        context$registry_selection <- selection
        if (method == "CAMERA") {reference_id <- selection$entry$reference_id; context$reference_id <- reference_id}
        read <- camera_read_input(count_matrix, context$parameters, runtime_root)
        context$input_identity <- read$identity
        validated <- if (method %in% c("CAMERA-A", "CAMERA-T") || (method == "CAMERA" && selection$entry$execution_adapter == "cardiac_standard")) camera_validate_counts(read$matrix, context$parameters,
          symbol_pattern = "^([A-Za-z0-9][A-Za-z0-9_.-]*(\\([A-Za-z0-9_.-]+\\)[A-Za-z0-9_.-]*)*|THRA1/BTR)$") else if (method == "CAMERA-S") camera_validate_counts(read$matrix, context$parameters,
          symbol_pattern = "^[A-Za-z0-9][A-Za-z0-9_.-]*(\\([A-Za-z0-9_.-]+\\)[A-Za-z0-9_.-]*)*$") else camera_validate_counts(read$matrix, context$parameters)
        context$n_cells <- validated$n_cells; context$n_genes <- validated$n_genes
        context$cell_ids <- colnames(validated$matrix)
        context$library_sizes_hash <- paste0("sha256_R_serialized_v3:", camera_object_hash(validated$library_sizes))
        camera_log(job, "INFO", paste("Validated", validated$n_genes, "genes and", validated$n_cells, "cells."))
        if (method == "CAMERA-T") {
          p <- context$parameters
          b <- camera_t_load(selection,p$limits)
          context$reference <- selection$entry; context$registry_checksum <- selection$registry_checksum
          context$reference_validation <- list(n_features=length(b$genes),rank=b$parameters$rank,component_hashes_verified=FALSE,reference_validation_policy="structural_and_numerical")
          present <- b$genes %in% rownames(validated$matrix)
          coverage <- list(n_required=length(b$genes),n_matched=sum(present),fraction=mean(present),complete=all(present),missing_features=as.list(b$genes[!present]),feature_policy="strict_complete")
          context$camera_t <- list(feature_coverage=coverage,model_parameters=b$parameters,input_contract=b$input_contract,
            training_tissues=as.list(b$training_tissues),query_tissue=tissue,query_tissue_seen_in_training=tissue %in% b$training_tissues,
            input_population="user_preselected_endothelial_cells",inference_fitting=FALSE,external_accuracy_validated=FALSE)
          if(any(b$genes %in% colnames(validated$matrix)))camera_abort("INVALID_ORIENTATION","Reference genes occur on cell axis.")
          if(!all(present))camera_abort("INSUFFICIENT_CAMERA_T_FEATURES",paste("All",length(b$genes),"EC323 features required; missing",sum(!present),". No zero fill, basis adaptation or fitting."))
          if(96*validated$nnz+32*validated$n_cells*(b$parameters$rank+nrow(b$H))+as.numeric(utils::object.size(b))>p$limits$max_estimated_bytes)camera_abort("RESOURCE_LIMIT","Model2 projection and distance memory exceed limit.")
          normalized<-camera_normalize_query(validated)
          context$core_identity$reused<-character()
          warning("Development CAMERA-T: per-cell extension of prototype Model2; nearest states are unthresholded, not validated external accuracy or calibrated confidence. Input must already be EC-only.")
          camera_log(job,"INFO","Applying frozen EC323 projection, saved global Model2 mapping and nearest consensus; tissue is metadata only.")
          prediction<-camera_t(normalized,b,tissue)
        } else if (method == "CAMERA-A" && tissue == "brain") {
          p <- context$parameters
          loaded <- camera_a_brain_load(selection,p$limits); bundle <- loaded$object
          context$core_identity$reused <- "annotate_from_coords"
          context$reference <- selection$entry;context$reference$reference_file <- selection$entry$file_path
          context$registry_checksum <- selection$registry_checksum;context$reference_validation <- loaded$validation
          rc <- camera_a_brain_region_context(p$anatomical_region,bundle$source_regions,p$mapping_mode,p$unseen_region)
          p$resolved_mapping_mode <- rc$resolved_mapping_mode;p$candidate_policy <- "historical_brain_region_restrict_rule"
          context$parameters <- p
          labels <- camera_a_brain_candidates(bundle,p$anatomical_region)
          context$camera_a <- c(rc,list(anatomical_region=p$anatomical_region,bundle_id=reference_id,
            bundle_checksum=selection$entry$file_checksum,common_space_checksum=camera_object_hash(bundle$space),
            consensus_version=bundle$reference_version,consensus_sha256=camera_object_hash(bundle$alignment$H),
            candidate_policy=p$candidate_policy,candidate_labels=labels,
            excluded_prediction_types=setdiff(rownames(bundle$alignment$H),labels),inference_fitting=FALSE,
            data_scope=bundle$data_scope,fitted_regions=bundle$source_regions,
            converged=bundle$alignment$converged,offline_max_iter=bundle$alignment$max_iter,offline_n_iter=bundle$alignment$n_iter,
            final_delta=loaded$validation$final_delta,nonconvergence_accepted=loaded$validation$nonconvergence_accepted))
          if(rc$is_unseen_region) {
            context$camera_a["mapping_id"] <- list(NULL);context$camera_a["mapping_sha256"] <- list(NULL)
            context$camera_a$mapping_type <- "unseen_identity"
            context$camera_a$mapping_parameters <- list(mode="identity_unseen_region",centering="none",fitted=FALSE)
            warning("Unseen brain region: saved common-space coordinates are used directly; no neighboring map or query fitting. External accuracy is not established.")
          } else {
            model <- bundle$alignment$region_models[[p$anatomical_region]]
            context$camera_a$mapping_id <- paste(reference_id,p$anatomical_region,sep="::")
            context$camera_a$mapping_sha256 <- camera_object_hash(model);context$camera_a$mapping_type <- "original"
            context$camera_a$mapping_parameters <- list(lambda=bundle$alignment$lambda,mode=model$mapping_mode,target_role="H_fit_target",anchor_types=model$anchor_cell_types)
          }
          if(identical(bundle$reference_family,"brain_sample_balanced_full16")) {
            context$camera_a$normalization_provenance <- bundle$normalization_provenance
            warning("Development brain CAMERA-A covers 16 fitted regions. Source coverage is curated; documented user-authorized normalization provenance exceptions apply. External predictive accuracy is unvalidated.")
          } else warning("Development brain CAMERA-A uses reduced-source experimental references, not the complete 16-region atlas.")
          if(!bundle$alignment$converged) warning("Human brain model did not converge at 2000 iterations; this exact experimental result was explicitly accepted by the user. converged remains FALSE.")
          coverage <- camera_a_coverage(validated$matrix,bundle);context$camera_a$feature_coverage <- coverage
          if(any(bundle$space$metatf_union %in% colnames(validated$matrix))) camera_abort("INVALID_ORIENTATION","Reference genes occur on query cell axis.")
          if(!coverage$complete) camera_abort("INSUFFICIENT_COMMON_SPACE_FEATURES",paste("All",length(bundle$space$metatf_union),"stored brain features required; no zero fill or adaptation."))
          if(32*validated$n_cells*(bundle$space$rank+nrow(bundle$alignment$H))+as.numeric(utils::object.size(bundle))+96*validated$nnz+16*validated$n_cells^2>p$limits$max_estimated_bytes)camera_abort("RESOURCE_LIMIT","Brain projection/annotation memory exceeds limit.")
          normalized <- camera_normalize_query(validated)
          camera_log(job,"INFO","Applying frozen brain common basis and saved mapping or explicit unseen identity; no fitting.")
          prediction <- camera_a_brain(normalized,bundle,p,core$functions)
        } else if (method == "CAMERA-A") {
          p <- context$parameters
          context$core_identity$reused <- "annotate_from_coords"
          context$camera_a <- list(anatomical_region = p$anatomical_region, bundle_id = reference_id,
            candidate_policy = p$candidate_policy, inference_fitting = FALSE)
          resolved <- camera_a_resolve_bundle(reference_id, p, selection$entry$backend_config, camera_registry_backend_pin(selection))
          camera_registry_check_loaded(selection, resolved$manifest)
          bundle <- resolved$object
          context$reference <- resolved$manifest; context$registry_checksum <- resolved$registry_checksum
          context$reference_validation <- camera_a_validate_bundle(bundle)
          key <- p$anatomical_region; derived <- bundle$region_membership$derived[match(key, bundle$region_membership$key)]
          region_context <- camera_a_region_context(key,bundle$region_membership$key,p$mapping_mode,p$unseen_region)
          unseen <- region_context$is_unseen_region
          p$resolved_mapping_mode <- region_context$resolved_mapping_mode
          if (unseen) p$candidate_policy <- if(key=="iliac_artery") "historical_unseen_cardiac_global_and_vascular_exclusions" else "historical_unseen_cardiac_global_exclusion"
          context$parameters <- p
          for(n in names(region_context)) context$camera_a[[n]] <- region_context[[n]]
          context$camera_a$candidate_policy <- p$candidate_policy
          model <- if (unseen) NULL else if (derived) bundle$derived_models[[key]] else bundle$alignment$region_models[[key]]
          context$camera_a$bundle_checksum <- resolved$manifest$file_checksum
          context$camera_a$common_space_checksum <- bundle$common_space_sha256
          context$camera_a$consensus_version <- bundle$reference_version
          context$camera_a$consensus_sha256 <- camera_object_hash(bundle$alignment$H)
          if (!unseen) {
          context$camera_a$mapping_id <- paste(reference_id, key, sep = "::")
          context$camera_a$mapping_type <- if (derived) "derived" else "original"
          context$camera_a$mapping_sha256 <- camera_object_hash(model)
          context$camera_a$mapping_parameters <- list(lambda = bundle$alignment$lambda, mode = model$mapping_mode,
            anchor_types = model$anchor_cell_types, anchor_weights = model$anchor_weights,
            target_role = if (derived) "H_final" else "H_fit_target",
            offline_max_iter = bundle$alignment$max_iter, offline_n_iter = bundle$alignment$n_iter)
          } else {
            context$camera_a["mapping_id"] <- list(NULL)
            context$camera_a["mapping_sha256"] <- list(NULL)
            context$camera_a$mapping_type <- "unseen_identity"
            context$camera_a$mapping_parameters <- list(mode="identity_unseen_region",centering="none",fitted=FALSE)
            warning("Unseen cardiac region: common-space coordinates used without fitted regional alignment; external accuracy is not established.")
          }
          coverage <- camera_a_coverage(validated$matrix, bundle)
          context$camera_a$feature_coverage <- coverage
          if (any(bundle$space$metatf_union %in% colnames(validated$matrix)))
            camera_abort("INVALID_ORIENTATION", "Reference genes occur on the query cell axis.")
          if (!coverage$complete) camera_abort("INSUFFICIENT_COMMON_SPACE_FEATURES", paste("All 1653 common-space features required; missing", length(coverage$missing_features), "; no adaptation permitted."))
          extra <- 32 * validated$n_cells * (bundle$space$rank + nrow(bundle$alignment$H))
          if (extra + as.numeric(utils::object.size(bundle)) + 96 * validated$nnz + 16 * validated$n_cells^2 > p$limits$max_estimated_bytes)
            camera_abort("RESOURCE_LIMIT", "Estimated bundle/projection/annotation memory exceeds limit.")
          normalized <- camera_normalize_query(validated)
          camera_log(job, "INFO", if(unseen) "Applying saved CAMERA-A common basis; mapped_query=query_coords; no centering, SVD or fitting." else "Applying saved CAMERA-A common basis and saved regional map; no model fitting.")
          if (!unseen) warning("Development candidate: unrestricted 30-type consensus; anatomy-specific candidate restrictions have not been approved for external inference.")
          prediction <- camera_a(normalized, bundle, p, core$functions)
        } else if (method == "CAMERA-S") {
          p <- context$parameters
          context$core_identity$reused <- c("annotate_metatf_crossspecies", "project_query_to_space", "map_crossspecies_coords", "annotate_from_coords")
          context$cross_species <- list(query_species = species, reference_species = p$reference_species,
            mapping_direction = p$mapping_direction, tissue = tissue, bundle_id = reference_id)
          bundle <- camera_s_resolve_bundle(reference_id, species, tissue, p,
            selection$entry$backend_config, camera_registry_backend_pin(selection))
          camera_registry_check_loaded(selection, bundle$manifest)
          compatibility <- camera_s_validate_bundle(bundle, core$functions)
          source <- bundle[[species]]; target <- bundle[[p$reference_species]]
          context$registry_checksum <- bundle$registry_checksum
          context$reference <- bundle$manifest[[p$reference_species]]
          context$reference_validation <- compatibility$native_validation[[species]]
          context$reference_validation$validation_scope <- "source_native; both native validations in cross-species compatibility"
          context$cross_species$human_reference_id <- bundle$manifest$human$reference_id
          context$cross_species$mouse_reference_id <- bundle$manifest$mouse$reference_id
          context$cross_species$mapping_id <- bundle$manifest$mapping$mapping_id
          context$cross_species$reference_checksums <- list(human = bundle$manifest$human$file_checksum, mouse = bundle$manifest$mouse$file_checksum)
          context$cross_species$mapping_checksum <- bundle$manifest$mapping$file_checksum
          context$cross_species$mapping_parameters <- bundle$manifest$mapping_parameters
          context$cross_species$bundle_provenance <- bundle$manifest
          context$cross_species$bundle_compatibility <- compatibility
          coverage <- camera_s_feature_coverage(validated$matrix, source)
          context$cross_species$feature_coverage <- coverage
          if (!coverage$complete) camera_abort("INSUFFICIENT_SOURCE_FEATURES", paste("CAMERA-S requires all", coverage$n_source_features, "source-native features; present:", coverage$n_matched_features, ". No basis adaptation or refit is allowed."))
          guards <- p; guards$algorithm$min_feature_fraction <- 1
          camera_check_query_axes(validated$matrix, source, guards)
          extra <- 32 * validated$n_cells * (target$rank + ncol(target$Z)) +
            if (p$algorithm$return_projected) 16 * nrow(target$Z) * validated$n_cells else 0
          if (extra + 96 * validated$nnz + 16 * validated$n_cells^2 > p$limits$max_estimated_bytes)
            camera_abort("RESOURCE_LIMIT", "Estimated cross-species target projection/annotation memory exceeds limit.")
          normalized <- camera_normalize_query(validated)
          camera_log(job, "INFO", "Validated both native bases and saved maps; fixed-source projection with no fit or adaptation.")
          prediction <- camera_s(normalized, bundle, p, species, core$functions)
        } else {
        resolved <- camera_registry_load_standard(selection, species, tissue, context$parameters$limits)
        context$reference <- resolved$manifest; context$registry_checksum <- resolved$registry_checksum
        context$reference_validation <- camera_validate_reference(resolved, species, if(is.null(selection$entry$reference_tissue)) tissue else selection$entry$reference_tissue, core$functions)
        camera_check_query_axes(validated$matrix, resolved$object, context$parameters)
        normalized <- camera_normalize_query(validated)
        camera_log(job, "INFO", "Normalized using all original input genes; invoking unchanged CAMERA functions.")
        prediction <- camera_standard(normalized, resolved$object, context$parameters, core$functions)
        }
        camera_write_outputs(job, context, prediction)
      }, warning = function(w) {
        context$warnings <<- c(context$warnings, conditionMessage(w))
        camera_log(job, "WARNING", conditionMessage(w)); invokeRestart("muffleWarning")
      }, message = function(msg) {
        camera_log(job, "INFO", conditionMessage(msg)); invokeRestart("muffleMessage")
      })
    }, error = function(e) {
      err <- list(code = if (inherits(e, "camera_error")) e$code else "EXECUTION_FAILED", message = conditionMessage(e))
      if (is.null(job)) return(list(ok = FALSE, status = "failed", error = err, output_dir = NULL, job_id = NULL))
      tryCatch(camera_write_outputs(job, context, error = err), error = function(write_error)
        list(ok = FALSE, status = "failed", job_id = job$job_id, output_dir = job$output_dir,
             error = list(code = "OUTPUT_WRITE_FAILED", message = conditionMessage(write_error), original_error = err)))
    })
  }), envir = engine)
  lockEnvironment(engine, bindings = TRUE)
  engine$camera_run
})(normalizePath(if (exists(".camera_engine_entry", inherits = FALSE)) .camera_engine_entry else utils::tail(Filter(Negate(is.null), lapply(sys.frames(), function(f) f[["ofile"]])), 1L)[[1L]], mustWork = TRUE))

resolve_camera_reference <- environment(run_camera)$resolve_camera_reference
get_supported_options <- environment(run_camera)$get_supported_options
