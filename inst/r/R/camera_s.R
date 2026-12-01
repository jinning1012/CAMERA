camera_s <- function(normalized, bundle, parameters, species, core) {
  # Entire original procedure, including native projection, saved map and target annotation.
  do.call(core$annotate_metatf_crossspecies, c(list(query_matrix = normalized,
    source_reference = bundle[[species]], target_reference = bundle[[parameters$reference_species]],
    mapping_result = bundle$mapping, direction = parameters$mapping_direction), parameters$algorithm))
}
