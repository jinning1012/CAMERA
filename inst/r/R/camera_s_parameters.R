camera_s_parameters <- function(parameters, core, species) {
  if (!is.list(parameters) || (length(parameters) && (is.null(names(parameters)) || anyDuplicated(names(parameters)))))
    camera_abort("INVALID_PARAMETERS", "parameters must be a uniquely named list.")
  target <- parameters$reference_species
  direction <- parameters$mapping_direction
  if (!is.character(target) || length(target) != 1L || is.na(target) ||
      !is.character(direction) || length(direction) != 1L || is.na(direction))
    camera_abort("CROSS_SPECIES_PARAMETERS_REQUIRED", "CAMERA-S requires explicit reference_species and mapping_direction in parameters.")
  if (!species %in% c("human", "mouse") || !target %in% c("human", "mouse") || identical(target, species))
    camera_abort("UNSUPPORTED_SPECIES_PAIR", "CAMERA-S supports only human-to-mouse or mouse-to-human.")
  if (!identical(direction, paste0(species, "_to_", target)))
    camera_abort("MAPPING_DIRECTION_MISMATCH", "Explicit mapping direction disagrees with query and reference species.")
  allowed <- setdiff(names(formals(core$annotate_metatf_crossspecies)),
                     c("query_matrix", "source_reference", "target_reference", "mapping_result", "direction"))
  if (length(setdiff(names(parameters$algorithm), allowed)))
    camera_abort("INVALID_PARAMETERS", "CAMERA-S accepts original annotation parameters only; no lambda, SVD or feature-adaptation override is permitted.")
  shared <- parameters[setdiff(names(parameters), c("reference_species", "mapping_direction"))]
  out <- camera_parameters(shared, core)
  out$algorithm <- out$algorithm[allowed]
  out$reference_species <- target; out$mapping_direction <- direction
  out$feature_policy <- "complete_source_native_profile; no adaptation or zero filling"
  out
}
