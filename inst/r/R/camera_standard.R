camera_standard <- function(normalized, reference, parameters, core) {
  # Direct reuse: annotate_metatf invokes the original project_query_to_space and
  # annotate_from_coords. No replacement SVD, distance, clustering or stopping rule.
  do.call(core$annotate_metatf, c(list(query_matrix = normalized,
                                      reference_result = reference), parameters$algorithm))
}
