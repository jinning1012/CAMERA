camera_a_parameters <- function(parameters, core, species, tissue) {
  if (!is.list(parameters) || (length(parameters) && (is.null(names(parameters)) || anyDuplicated(names(parameters)))))
    camera_abort("INVALID_PARAMETERS", "parameters must be a uniquely named list.")
  mode <- parameters$mapping_mode
  if (is.null(mode)) mode <- "auto"
  if (!is.character(mode) || length(mode)!=1L || is.na(mode) || !mode %in% c("auto","fitted","unseen_identity"))
    camera_abort("INVALID_MAPPING_MODE", "CAMERA-A mapping_mode must be auto, fitted or unseen_identity.")
  declared <- parameters$unseen_region
  if (is.null(declared)) declared <- FALSE
  if (!is.logical(declared) || length(declared)!=1L || is.na(declared))
    camera_abort("INVALID_UNSEEN_DECLARATION", "unseen_region must be boolean; true declares anatomical provenance for the selected tissue.")
  region <- parameters$anatomical_region
  if (!is.character(region) || length(region) != 1L || is.na(region) || !nzchar(region))
    camera_abort("ANATOMICAL_REGION_REQUIRED", "CAMERA-A requires an exact anatomical_region key; heart is not a region.")
  if (!((identical(species, "human") && identical(tissue, "heart")) || (species %in% c("human","mouse") && identical(tissue,"brain"))))
    camera_abort("UNSUPPORTED_CAMERA_A_CONTEXT", "CAMERA-A supports human heart and human/mouse brain in development.")
  allowed <- setdiff(names(formals(core$annotate_from_coords)),
                    c("query_coords", "reference_coords", "reference_labels", "has_signal"))
  if (length(setdiff(names(parameters$algorithm), allowed)))
    camera_abort("INVALID_PARAMETERS", "Only annotation parameters are accepted; no fitting, iteration, SVD, feature or candidate-label overrides.")
  out <- camera_parameters(parameters[setdiff(names(parameters), c("anatomical_region","mapping_mode","unseen_region"))], core)
  out$algorithm <- out$algorithm[allowed]
  out$anatomical_region <- region
  out$mapping_mode <- mode
  out$unseen_region <- declared
  out$feature_policy <- "complete_stored_common_space_profile"
  out$candidate_policy <- "unrestricted_saved_consensus_30_types"
  out
}

# Context validation only; never fits a model or modifies the 24-region vocabulary.
camera_a_region_context <- function(region, known, mapping_mode="auto", unseen_region=FALSE) {
  camera_scalar_string(region,"anatomical_region")
  if (!mapping_mode %in% c("auto","fitted","unseen_identity")) camera_abort("INVALID_MAPPING_MODE","Invalid CAMERA-A mapping mode.")
  seen <- region %in% known
  if (seen) {
    if (mapping_mode=="unseen_identity" || isTRUE(unseen_region))
      camera_abort("REGION_MODE_CONFLICT","A saved fitted region cannot be declared unseen.")
    return(list(is_unseen_region=FALSE,region_status="fitted_region",requested_mapping_mode=mapping_mode,
      resolved_mapping_mode="fitted",fitted_alignment_applied=TRUE))
  }
  if (mapping_mode=="fitted") camera_abort("REGION_MAPPING_UNAVAILABLE","No saved mapping for this region; fitted mode cannot proceed.")
  if (mapping_mode!="unseen_identity" && !isTRUE(unseen_region))
    camera_abort("UNKNOWN_ANATOMICAL_REGION","Unknown fitted region. Explicitly select unseen_identity or auto with unseen_region=true.")
  if (region %in% c("heart","atrium","left_atrium","right_atrium","ventricle","apex","rca","lca","san"))
    camera_abort("AMBIGUOUS_ANATOMICAL_REGION","Ambiguous alias; use its exact canonical key.")
  established <- c("sinoatrial_node","iliac_artery")
  if (!grepl("^[a-z][a-z0-9]*(_[a-z0-9]+)*$",region) || nchar(region)>80L)
    camera_abort("AMBIGUOUS_ANATOMICAL_REGION","Use a canonical lowercase underscore region key; aliases are not accepted.")
  if (!region %in% established && any(utils::adist(region,c(known,established))<=2L))
    camera_abort("AMBIGUOUS_ANATOMICAL_REGION","Region resembles a known key; correct its spelling instead of using unseen fallback.")
  if (grepl("(^|_)(brain|lung|liver|kidney|cortex|cerebellum|hippocampus)(_|$)",region))
    camera_abort("UNSUPPORTED_CAMERA_A_CONTEXT","This is a cardiac bundle, not a cross-tissue/brain model.")
  list(is_unseen_region=TRUE,region_status=if(region %in% established)"known_anatomy_without_mapping" else "explicitly_declared_unseen",
    requested_mapping_mode=mapping_mode,resolved_mapping_mode="unseen_identity",fitted_alignment_applied=FALSE)
}
