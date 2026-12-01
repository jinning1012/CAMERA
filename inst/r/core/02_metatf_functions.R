# CAMERA UltraFast reusable functions.
# source() only defines functions. It does not read data, write files, or run analyses.
# Query expression must be a normalized, log-transformed gene x cell matrix:
# log1p(10000 * counts / all-gene library size), matching 01_build_reference.R.

.reduced_svd = function(Z, svd_tol = 1e-8) {
  if (!is.matrix(Z) || !is.numeric(Z) || any(dim(Z) == 0L) ||
      any(!is.finite(Z)) || any(Z < 0)) stop("Z must be a finite nonnegative numeric matrix.")
  if (length(svd_tol) != 1L || !is.finite(svd_tol) || svd_tol <= 0 || svd_tol >= 1) {
    stop("svd_tol must be in (0, 1).")
  }
  z_svd = svd(Z, nu = min(dim(Z)), nv = min(dim(Z)))
  keep = z_svd$d > max(z_svd$d) * svd_tol
  if (!any(keep)) stop("Z has zero or no effective rank.")
  U = z_svd$u[, keep, drop = FALSE]
  V = z_svd$v[, keep, drop = FALSE]
  component_names = paste0("component_", seq_len(ncol(U)))
  dimnames(U) = list(rownames(Z), component_names)
  dimnames(V) = list(colnames(Z), component_names)
  list(U = U, D = z_svd$d[keep], V = V, rank = ncol(U))
}

.validate_reference = function(reference_result) {
  required = c("species", "tissue", "feature_genes", "cell_type_ids",
               "cell_counts", "Z", "U", "rank", "reference_coords")
  if (!is.list(reference_result) || !all(required %in% names(reference_result))) {
    stop("reference_result lacks required fields: ",
         paste(setdiff(required, names(reference_result)), collapse = ", "))
  }
  Z = reference_result$Z
  U = reference_result$U
  reference_coords = reference_result$reference_coords
  feature_genes = as.character(reference_result$feature_genes)
  cell_type_ids = as.character(reference_result$cell_type_ids)
  cell_counts = as.numeric(reference_result$cell_counts)
  if (!is.matrix(Z) || !is.numeric(Z) || any(dim(Z) == 0L) ||
      any(!is.finite(Z)) || any(Z < 0) || is.null(rownames(Z)) ||
      is.null(colnames(Z)) || anyNA(rownames(Z)) || anyNA(colnames(Z)) ||
      any(!nzchar(rownames(Z))) || any(!nzchar(colnames(Z))) ||
      anyDuplicated(rownames(Z)) || anyDuplicated(colnames(Z))) {
    stop("reference_result$Z is invalid.")
  }
  if (!identical(feature_genes, rownames(Z)) || length(cell_type_ids) != ncol(Z) ||
      length(cell_counts) != ncol(Z)) {
    stop("Reference features, cell-type IDs, counts, and Z are not aligned.")
  }
  valid_ids = cell_type_ids[!is.na(cell_type_ids) & nzchar(cell_type_ids)]
  if (anyDuplicated(valid_ids) || any(!is.finite(cell_counts)) || any(cell_counts < 0)) {
    stop("Reference cell-type IDs or cell counts are invalid.")
  }
  if (!is.matrix(U) || nrow(U) != nrow(Z) || ncol(U) < 1L ||
      !identical(rownames(U), rownames(Z)) || any(!is.finite(U)) ||
      is.null(colnames(U)) || anyNA(colnames(U)) || any(!nzchar(colnames(U))) ||
      anyDuplicated(colnames(U)) ||
      !identical(as.integer(reference_result$rank), as.integer(ncol(U)))) {
    stop("Reference U/rank is invalid or not aligned with Z.")
  }
  if (!is.matrix(reference_coords) || nrow(reference_coords) != ncol(Z) ||
      ncol(reference_coords) != ncol(U) || any(!is.finite(reference_coords)) ||
      !identical(rownames(reference_coords), colnames(Z)) ||
      !identical(colnames(reference_coords), colnames(U))) {
    stop("reference_coords is invalid or not aligned with U.")
  }
  if (!is.null(reference_result$cell_type_names) &&
      !identical(as.character(reference_result$cell_type_names), colnames(Z))) {
    stop("cell_type_names must match the columns of Z exactly.")
  }
  invisible(TRUE)
}

project_query_to_space = function(query_matrix, reference_result,
                                   svd_tol = 1e-8,
                                   min_feature_fraction = 0.5,
                                   missing_feature_policy = c("recompute", "error")) {
  if (!requireNamespace("Matrix", quietly = TRUE)) stop("Please install Matrix.")
  missing_feature_policy = match.arg(missing_feature_policy)
  .validate_reference(reference_result)
  if (length(svd_tol) != 1L || !is.finite(svd_tol) || svd_tol <= 0 || svd_tol >= 1) {
    stop("svd_tol must be in (0, 1).")
  }
  if (!(is.matrix(query_matrix) || inherits(query_matrix, "Matrix")) ||
      length(dim(query_matrix)) != 2L || any(dim(query_matrix) == 0L) ||
      is.complex(query_matrix)) stop("query_matrix must be a nonempty gene x cell matrix.")
  if (is.null(rownames(query_matrix)) || is.null(colnames(query_matrix)) ||
      anyNA(rownames(query_matrix)) || anyNA(colnames(query_matrix)) ||
      any(!nzchar(rownames(query_matrix))) || any(!nzchar(colnames(query_matrix))) ||
      anyDuplicated(rownames(query_matrix)) || anyDuplicated(colnames(query_matrix))) {
    stop("Query gene names and cell IDs must be unique and nonempty.")
  }
  value_range = range(query_matrix)
  if (any(!is.finite(value_range)) || value_range[1L] < 0) {
    stop("query_matrix must contain finite nonnegative normalized log expression; scale.data cannot be used.")
  }
  if (length(min_feature_fraction) != 1L || !is.finite(min_feature_fraction) ||
      min_feature_fraction < 0 || min_feature_fraction > 1) {
    stop("min_feature_fraction must be in [0, 1].")
  }
  reference_features = as.character(reference_result$feature_genes)
  matched_features = reference_features[reference_features %in% rownames(query_matrix)]
  missing_features = setdiff(reference_features, matched_features)
  feature_fraction = length(matched_features) / length(reference_features)
  if (!length(matched_features) || feature_fraction < min_feature_fraction) {
    stop("Insufficient shared-feature coverage: ", length(matched_features), "/",
         length(reference_features), "; check gene symbols and species.")
  }
  if (length(missing_features) && missing_feature_policy == "error") {
    stop("Query is missing ", length(missing_features),
         " reference features. A fixed cross-species mapping requires the complete native basis. First missing: ",
         paste(head(missing_features, 10L), collapse = ", "))
  }
  X = query_matrix[matched_features, , drop = FALSE]
  Z_used = reference_result$Z[matched_features, , drop = FALSE]
  if (!length(missing_features)) {
    U_used = reference_result$U
    reference_coords = reference_result$reference_coords
    basis_source = "stored_reference_basis"
  } else {
    # Validated legacy behavior: missing genes are not filled with zeros.
    # Recompute the basis and reference coordinates on the observed feature subset.
    warning("Using shared features only: ", length(matched_features), "/",
            length(reference_features), "; recomputing query-specific SVD and reference coordinates.")
    space = .reduced_svd(Z_used, svd_tol = svd_tol)
    U_used = space$U
    reference_coords = as.matrix(t(Z_used) %*% U_used)
    dimnames(reference_coords) = list(colnames(Z_used), colnames(U_used))
    basis_source = "recomputed_on_matched_features"
  }
  if (nrow(X) != nrow(U_used)) stop("Aligned query and U have incompatible feature counts.")
  query_coords = as.matrix(t(X) %*% U_used)
  dimnames(query_coords) = list(colnames(X), colnames(U_used))
  if (nrow(query_coords) != ncol(X) || ncol(query_coords) != ncol(U_used) ||
      any(!is.finite(query_coords))) stop("Query projection failed dimension/value checks.")
  has_signal = as.numeric(Matrix::colSums(X)) > 0 &
    rowSums(query_coords^2) > .Machine$double.eps^2
  list(coords = query_coords, reference_coords = reference_coords,
       U_used = U_used, matched_features = matched_features,
       missing_features = missing_features, feature_fraction = feature_fraction,
       n_cells = ncol(X), has_signal = has_signal, basis_source = basis_source)
}

annotate_from_coords = function(query_coords, reference_coords, reference_labels,
                                 has_signal = NULL,
                                 max_hclust_cells = 20000L,
                                 min_node_cells = 20L,
                                 min_reference_purity = 0.95,
                                 max_compactness = 0.50,
                                 compactness_quantile = 0.90) {
  if (!is.matrix(query_coords) || !is.numeric(query_coords) || any(dim(query_coords) == 0L) ||
      any(!is.finite(query_coords)) || !is.matrix(reference_coords) ||
      !is.numeric(reference_coords) || any(dim(reference_coords) == 0L) ||
      any(!is.finite(reference_coords)) || ncol(query_coords) != ncol(reference_coords)) {
    stop("Query and reference coordinates must be finite matrices with equal reduced dimensions.")
  }
  cell_ids = rownames(query_coords)
  types = as.character(reference_labels)
  if (is.null(cell_ids) || anyNA(cell_ids) || any(!nzchar(cell_ids)) ||
      anyDuplicated(cell_ids) || length(types) != nrow(reference_coords) ||
      anyNA(types) || any(!nzchar(types)) || anyDuplicated(types)) {
    stop("Query cell IDs and reference labels must be unique, nonempty, and aligned.")
  }
  if (is.null(colnames(query_coords)) || is.null(colnames(reference_coords)) ||
      !identical(colnames(query_coords), colnames(reference_coords))) {
    stop("Query and reference component names/order must be identical.")
  }
  if (is.null(has_signal)) has_signal = rowSums(query_coords^2) > .Machine$double.eps^2
  if (!is.logical(has_signal) || length(has_signal) != nrow(query_coords) || anyNA(has_signal)) {
    stop("has_signal must provide one logical value per query cell.")
  }
  if (length(max_hclust_cells) != 1L || !is.finite(max_hclust_cells) || max_hclust_cells < 1 ||
      length(min_node_cells) != 1L || !is.finite(min_node_cells) || min_node_cells < 1 ||
      min_node_cells != floor(min_node_cells) ||
      length(min_reference_purity) != 1L || !is.finite(min_reference_purity) ||
      min_reference_purity < 0 || min_reference_purity > 1 ||
      length(max_compactness) != 1L || !is.finite(max_compactness) || max_compactness <= 0 ||
      length(compactness_quantile) != 1L || !is.finite(compactness_quantile) ||
      compactness_quantile <= 0 || compactness_quantile > 1) {
    stop("Invalid adaptive-tree parameter.")
  }
  T = query_coords
  reference_coordinates = reference_coords
  rownames(reference_coordinates) = types
  active = which(has_signal)
  if (length(active) > max_hclust_cells) {
    stop("Number of cells with signal (", length(active), ") exceeds max_hclust_cells=",
         max_hclust_cells, ". hclust distance memory is O(n^2).")
  }

  ## 3. 预计算每个 active cell 最近的 reference，仅用于 purity ----------
  # 这不是最终 annotation；最终 annotation 仍然以 terminal tree node 为单位。
  provisional_cell_label = setNames(rep("unassigned", length(cell_ids)), cell_ids)
  provisional_cell_distance = setNames(rep(NA_real_, length(cell_ids)), cell_ids)

  distance_matrix = NULL
  if (length(active)) {
    Ta = T[active, , drop = FALSE]
    t_norm = rowSums(Ta^2)
    r_norm = rowSums(reference_coordinates^2)
    d2 = outer(t_norm, r_norm, "+") - 2 * (Ta %*% t(reference_coordinates))
    d2[d2 < 0 & d2 > -1e-10] = 0
    if (any(d2 < 0)) stop("Squared distances contain substantially negative values; please check numerical stability.")
    distance_matrix = sqrt(d2)
    rownames(distance_matrix) = cell_ids[active]
    colnames(distance_matrix) = types

    best_idx = max.col(-distance_matrix, ties.method = "first")
    best_dist = distance_matrix[cbind(seq_len(nrow(distance_matrix)), best_idx)]
    tie_tol = 1e-10 * pmax(1, best_dist)
    tied = rowSums(abs(distance_matrix - best_dist) <= tie_tol) > 1L

    tmp_label = types[best_idx]
    tmp_label[tied] = "unassigned"
    provisional_cell_label[active] = tmp_label
    provisional_cell_distance[active] = best_dist
  }

  ## 4. Helper：评估任意 tree node --------------------------------------
  evaluate_members = function(members, forced_label = NULL) {
    if (!length(members)) stop("Internal error: node contains no cells.")

    centroid = colMeans(T[members, , drop = FALSE])
    distances = sqrt(rowSums(sweep(reference_coordinates, 2L, centroid, "-")^2))
    names(distances) = types
    ordering = order(distances, seq_along(distances))
    best = ordering[1L]
    best_label = types[best]
    best_distance = distances[best]
    margin = if (length(types) > 1L) distances[ordering[2L]] - best_distance else NA_real_
    tied = if (length(types) > 1L) {
      margin <= 1e-10 * max(1, best_distance)
    } else {
      FALSE
    }
    nearest_label = if (tied) "unassigned" else best_label

    assigned_label = if (is.null(forced_label)) nearest_label else forced_label
    if (!assigned_label %in% c(types, "unassigned")) {
      stop("Internal error: forced_label is not among the reference types.")
    }

    if (assigned_label == "unassigned") {
      purity = 0
      compactness_radius = NA_real_
      reference_separation = NA_real_
      compactness = Inf
      assigned_distance = NA_real_
    } else {
      purity = mean(provisional_cell_label[cell_ids[members]] == assigned_label)
      assigned_distance = distances[assigned_label]

      centered = sweep(T[members, , drop = FALSE], 2L, centroid, "-")
      cell_radius = sqrt(rowSums(centered^2))
      compactness_radius = as.numeric(stats::quantile(
        cell_radius, probs = compactness_quantile, names = FALSE, type = 8
      ))

      if (length(types) == 1L) {
        reference_separation = Inf
        compactness = 0
      } else {
        assigned_coord = reference_coordinates[assigned_label, , drop = FALSE]
        other_types = setdiff(types, assigned_label)
        ref_dist = sqrt(rowSums(
          sweep(reference_coordinates[other_types, , drop = FALSE],
                2L, as.numeric(assigned_coord), "-")^2
        ))
        reference_separation = min(ref_dist)
        compactness = if (is.finite(reference_separation) && reference_separation > 0) {
          compactness_radius / reference_separation
        } else {
          Inf
        }
      }
    }

    list(
      centroid = centroid,
      distances = distances,
      nearest_label = nearest_label,
      assigned_label = assigned_label,
      nearest_distance = best_distance,
      assigned_distance = assigned_distance,
      margin = margin,
      tied = tied,
      purity = purity,
      compactness_radius = compactness_radius,
      reference_separation = reference_separation,
      compactness = compactness
    )
  }

  ## 5. 自适应 top-down tree traversal -----------------------------------
  annotation = data.frame(
    cell_id = cell_ids,
    cluster = NA_integer_,
    cell_type = "unassigned",
    nearest_cell_type = NA_character_,
    reference_distance = NA_real_,
    distance_margin = NA_real_,
    reference_purity = NA_real_,
    compactness = NA_real_,
    status = "no_signal",
    stringsAsFactors = FALSE
  )

  tree = NULL
  dend = NULL
  terminal_nodes = list()
  decision_rows = list()
  decision_counter = 0L

  add_terminal = function(members, label = NULL, depth, stop_reason,
                          child_min_purity = NA_real_, child_max_compactness = NA_real_) {
    eval = evaluate_members(members, forced_label = label)
    final_label = eval$assigned_label
    status = if (final_label == "unassigned") {
      "ambiguous_reference"
    } else if (!identical(final_label, eval$nearest_label)) {
      "assigned_child_consensus"
    } else {
      "assigned"
    }
    terminal_nodes[[length(terminal_nodes) + 1L]] <<- list(
      members = members,
      label = final_label,
      nearest_label = eval$nearest_label,
      assigned_distance = eval$assigned_distance,
      nearest_distance = eval$nearest_distance,
      margin = eval$margin,
      purity = eval$purity,
      compactness = eval$compactness,
      compactness_radius = eval$compactness_radius,
      reference_separation = eval$reference_separation,
      depth = depth,
      stop_reason = stop_reason,
      child_min_purity = child_min_purity,
      child_max_compactness = child_max_compactness,
      distances = eval$distances
    )
    invisible(NULL)
  }

  if (length(active) == 1L) {
    add_terminal(active, depth = 0L, stop_reason = "single_active_cell")
  } else if (length(active) > 1L) {
    if (length(active) <= 65536L) {
      tree = stats::hclust(stats::dist(T[active, , drop = FALSE]), method = "ward.D2")
    } else {
      if (!requireNamespace("fastcluster", quietly = TRUE)) {
        stop("More than 65536 active cells require the fastcluster package.")
      }
      # Vector Ward uses the same criterion as Euclidean ward.D2 without
      # allocating the full distance matrix; retain the hclust interface.
      tree = fastcluster::hclust.vector(
        T[active, , drop = FALSE], method = "ward")
      tree$labels = cell_ids[active]
    }
    dend = stats::as.dendrogram(tree)
    active_name_to_index = setNames(active, cell_ids[active])

    recurse_node = function(node, depth = 0L) {
      node_labels = labels(node)
      members = unname(active_name_to_index[node_labels])
      if (anyNA(members)) stop("Internal error: dendrogram leaf labels could not be matched to cell IDs.")

      # 技术性停止：node 太小或已是叶节点。
      if (length(members) <= min_node_cells || is.leaf(node)) {
        add_terminal(
          members = members,
          depth = depth,
          stop_reason = if (is.leaf(node)) "leaf" else "min_node_cells"
        )
        return(invisible(NULL))
      }

      if (length(node) != 2L) stop("Internal error: the hclust dendrogram is expected to be a binary tree.")
      left = node[[1L]]
      right = node[[2L]]
      left_members = unname(active_name_to_index[labels(left)])
      right_members = unname(active_name_to_index[labels(right)])

      left_eval = evaluate_members(left_members)
      right_eval = evaluate_members(right_members)

      same_clear_label =
        left_eval$assigned_label != "unassigned" &&
        right_eval$assigned_label != "unassigned" &&
        identical(left_eval$assigned_label, right_eval$assigned_label)

      purity_ok =
        left_eval$purity >= min_reference_purity &&
        right_eval$purity >= min_reference_purity

      compactness_ok =
        left_eval$compactness <= max_compactness &&
        right_eval$compactness <= max_compactness

      collapse = same_clear_label && purity_ok && compactness_ok

      decision_counter <<- decision_counter + 1L
      decision_rows[[decision_counter]] <<- data.frame(
        decision_id = decision_counter,
        depth = depth,
        n_parent = length(members),
        n_left = length(left_members),
        n_right = length(right_members),
        left_label = left_eval$assigned_label,
        right_label = right_eval$assigned_label,
        left_purity = left_eval$purity,
        right_purity = right_eval$purity,
        left_compactness = left_eval$compactness,
        right_compactness = right_eval$compactness,
        same_clear_label = same_clear_label,
        purity_ok = purity_ok,
        compactness_ok = compactness_ok,
        action = if (collapse) "collapse_parent" else "keep_split",
        stringsAsFactors = FALSE
      )

      if (collapse) {
        common_label = left_eval$assigned_label
        add_terminal(
          members = members,
          label = common_label,
          depth = depth,
          stop_reason = "same_label_high_purity_compact_children",
          child_min_purity = min(left_eval$purity, right_eval$purity),
          child_max_compactness = max(left_eval$compactness, right_eval$compactness)
        )
      } else {
        recurse_node(left, depth + 1L)
        recurse_node(right, depth + 1L)
      }
      invisible(NULL)
    }

    recurse_node(dend, depth = 0L)
  }

  ## 6. 整理 terminal clusters 与逐 cell annotation ----------------------
  n_final_clusters = length(terminal_nodes)
  cluster_annotation = data.frame(
    cluster = integer(),
    n_cells = integer(),
    cell_type = character(),
    nearest_cell_type = character(),
    reference_distance = numeric(),
    nearest_reference_distance = numeric(),
    distance_margin = numeric(),
    reference_purity = numeric(),
    compactness = numeric(),
    compactness_radius = numeric(),
    reference_separation = numeric(),
    tree_depth = integer(),
    stop_reason = character(),
    child_min_purity = numeric(),
    child_max_compactness = numeric(),
    status = character(),
    stringsAsFactors = FALSE
  )

  cluster_distances = matrix(
    NA_real_, n_final_clusters, length(types),
    dimnames = list(as.character(seq_len(n_final_clusters)), types)
  )

  if (n_final_clusters > 0L) {
    for (k in seq_len(n_final_clusters)) {
      term = terminal_nodes[[k]]
      members = term$members
      label = term$label
      status = if (label == "unassigned") {
        "ambiguous_reference"
      } else if (!identical(label, term$nearest_label)) {
        "assigned_child_consensus"
      } else {
        "assigned"
      }

      annotation$cluster[members] = k
      annotation$cell_type[members] = label
      annotation$nearest_cell_type[members] = if (term$nearest_label == "unassigned") NA_character_ else term$nearest_label
      annotation$reference_distance[members] = term$assigned_distance
      annotation$distance_margin[members] = term$margin
      annotation$reference_purity[members] = term$purity
      annotation$compactness[members] = term$compactness
      annotation$status[members] = status

      cluster_distances[k, ] = term$distances
      cluster_annotation[k, ] = list(
        k,
        length(members),
        label,
        if (term$nearest_label == "unassigned") NA_character_ else term$nearest_label,
        term$assigned_distance,
        term$nearest_distance,
        term$margin,
        term$purity,
        term$compactness,
        term$compactness_radius,
        term$reference_separation,
        term$depth,
        term$stop_reason,
        term$child_min_purity,
        term$child_max_compactness,
        status
      )
    }
  }

  hierarchy_decisions = if (length(decision_rows)) {
    do.call(rbind, decision_rows)
  } else {
    data.frame(
      decision_id = integer(), depth = integer(), n_parent = integer(),
      n_left = integer(), n_right = integer(), left_label = character(),
      right_label = character(), left_purity = numeric(), right_purity = numeric(),
      left_compactness = numeric(), right_compactness = numeric(),
      same_clear_label = logical(), purity_ok = logical(), compactness_ok = logical(),
      action = character(), stringsAsFactors = FALSE
    )
  }

  list(
    cluster = setNames(annotation$cluster, cell_ids),
    labels = setNames(annotation$cell_type, cell_ids),
    annotation = annotation,
    cluster_annotation = cluster_annotation,
    cluster_reference_distances = cluster_distances,
    hierarchy_decisions = hierarchy_decisions,
    hclust = tree,
    dendrogram = dend,
    embedding = T,
    reference_coordinates = reference_coordinates,
    diagnostics = list(
      rank = ncol(T), n_reference_types = length(types),
      n_final_clusters = n_final_clusters, n_cells = length(cell_ids),
      n_active_cells = length(active), n_no_signal = sum(!has_signal),
      min_node_cells = min_node_cells, min_reference_purity = min_reference_purity,
      max_compactness = max_compactness,
      compactness_quantile = compactness_quantile,
      label_rule = paste0("adaptive hclust: collapse parent only when both children have the same clear nearest reference, purity >= ",
                          min_reference_purity, ", and compactness <= ", max_compactness),
      clustering = "Euclidean distance; ward.D2; no fixed n_clusters; no centering/scaling"
    )
  )
}

annotate_metatf = function(query_matrix, reference_result,
                            svd_tol = 1e-8,
                            min_feature_fraction = 0.5,
                            max_hclust_cells = 20000L,
                            min_node_cells = 20L,
                            min_reference_purity = 0.95,
                            max_compactness = 0.50,
                            compactness_quantile = 0.90,
                            return_projected = FALSE,
                            verbose = TRUE) {
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.")
  }
  if (isTRUE(verbose)) {
    message("[CAMERA Annotation] Step 1/3: Validating the query and single-species reference inputs.")
  }
  .validate_reference(reference_result)
  if (!is.logical(return_projected) || length(return_projected) != 1L || is.na(return_projected)) {
    stop("return_projected must be TRUE or FALSE.")
  }
  projection = project_query_to_space(
    query_matrix, reference_result, svd_tol = svd_tol,
    min_feature_fraction = min_feature_fraction,
    missing_feature_policy = "recompute")
  if (isTRUE(verbose)) {
    message(
      "[CAMERA Annotation] Step 2/3: Query projection completed: ",
      nrow(projection$coords), " cells, ",
      length(projection$matched_features), "/", length(reference_result$feature_genes),
      " reference features, rank ", ncol(projection$coords),
      " (", projection$basis_source, ")."
    )
    message("[CAMERA Annotation] Step 3/3: Running adaptive hierarchical clustering and reference-guided annotation.")
  }
  reference_labels = if (!is.null(reference_result$cell_type_names)) {
    as.character(reference_result$cell_type_names)
  } else as.character(reference_result$cell_type_ids)
  result = annotate_from_coords(
    projection$coords, projection$reference_coords, reference_labels,
    has_signal = projection$has_signal, max_hclust_cells = max_hclust_cells,
    min_node_cells = min_node_cells, min_reference_purity = min_reference_purity,
    max_compactness = max_compactness, compactness_quantile = compactness_quantile)
  result$projected_expression = NULL
  if (isTRUE(return_projected)) {
    result$projected_expression = projection$U_used %*% t(projection$coords)
    dimnames(result$projected_expression) = list(projection$matched_features,
                                                 rownames(projection$coords))
  }
  result$diagnostics$genes_used = projection$matched_features
  result$diagnostics$missing_reference_genes = projection$missing_features
  result$diagnostics$gene_fraction = projection$feature_fraction
  result$diagnostics$basis_source = projection$basis_source
  if (isTRUE(verbose)) {
    assigned_cells = sum(!is.na(result$labels) & nzchar(result$labels) &
                           result$labels != "unassigned")
    message(
      "[CAMERA Annotation] Single-species annotation completed: ",
      length(result$labels), " cells, ", result$diagnostics$n_final_clusters,
      " terminal clusters, ", assigned_cells, " assigned cells, ",
      length(result$labels) - assigned_cells, " unassigned/no-signal cells."
    )
  }
  result
}

match_shared_cell_types = function(human_reference, mouse_reference) {
  .validate_reference(human_reference)
  .validate_reference(mouse_reference)
  human_ids = as.character(human_reference$cell_type_ids)
  mouse_ids = as.character(mouse_reference$cell_type_ids)
  valid_human = !is.na(human_ids) & nzchar(human_ids) & human_reference$cell_counts > 0
  valid_mouse = !is.na(mouse_ids) & nzchar(mouse_ids) & mouse_reference$cell_counts > 0
  if (anyDuplicated(human_ids[valid_human]) || anyDuplicated(mouse_ids[valid_mouse])) {
    stop("Valid Cell Ontology IDs must be unique within each reference.")
  }
  shared_ids = intersect(human_ids[valid_human], mouse_ids[valid_mouse])
  if (!length(shared_ids)) stop("No positive-cell-count standardized cell types are shared.")
  human_index = match(shared_ids, human_ids)
  mouse_index = match(shared_ids, mouse_ids)
  if (!identical(human_ids[human_index], mouse_ids[mouse_index])) {
    stop("Shared cell-type anchor order is inconsistent.")
  }
  data.frame(cell_type_id = shared_ids, human_index = human_index,
             mouse_index = mouse_index,
             human_n = as.numeric(human_reference$cell_counts[human_index]),
             mouse_n = as.numeric(mouse_reference$cell_counts[mouse_index]),
             stringsAsFactors = FALSE)
}

compute_crossspecies_weights = function(n1, n2, tolerance = 1e-12) {
  n1 = as.numeric(n1)
  n2 = as.numeric(n2)
  if (!length(n1) || length(n1) != length(n2) || any(!is.finite(n1)) ||
      any(!is.finite(n2)) || any(n1 <= 0) || any(n2 <= 0)) {
    stop("n1 and n2 must be equal-length positive finite cell counts.")
  }
  weight_raw = 1 / (1 / n1 + 1 / n2)
  weight = weight_raw / sum(weight_raw)
  if (any(!is.finite(weight)) || any(weight <= 0) ||
      abs(sum(weight) - 1) >= tolerance) stop("Normalized cross-species weights are invalid.")
  list(weight_raw = weight_raw, weight = weight)
}

fit_linear_mapping = function(source_coords, target_coords, weight, lambda = 0.1) {
  if (!is.matrix(source_coords) || !is.numeric(source_coords) ||
      !is.matrix(target_coords) || !is.numeric(target_coords) ||
      nrow(source_coords) != nrow(target_coords) || !nrow(source_coords) ||
      any(!is.finite(source_coords)) || any(!is.finite(target_coords))) {
    stop("source_coords and target_coords must be finite matrices with equal rows.")
  }
  weight = as.numeric(weight)
  if (length(weight) != nrow(source_coords) || any(!is.finite(weight)) ||
      any(weight <= 0) || abs(sum(weight) - 1) >= 1e-10) {
    stop("weight must be positive, aligned to anchor rows, and sum to one.")
  }
  if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0 || lambda > 1) {
    stop("lambda must be in [0, 1].")
  }
  source_weighted = sweep(source_coords, 1L, sqrt(weight), `*`)
  target_weighted = sweep(target_coords, 1L, sqrt(weight), `*`)
  if (lambda == 0) {
    if (qr(source_weighted)$rank < ncol(source_weighted)) {
      stop("lambda=0 requires full column rank in weighted source coordinates.")
    }
    mapping = qr.solve(source_weighted, target_weighted)
  } else {
    augmented_source = rbind(source_weighted, sqrt(lambda) * diag(ncol(source_coords)))
    augmented_target = rbind(target_weighted,
                             matrix(0, ncol(source_coords), ncol(target_coords)))
    mapping = qr.solve(augmented_source, augmented_target)
  }
  matrix(mapping, nrow = ncol(source_coords), ncol = ncol(target_coords),
         dimnames = list(colnames(source_coords), colnames(target_coords)))
}

.weighted_coord_center = function(coords, weight) {
  if (!is.matrix(coords) || !is.numeric(coords) || !nrow(coords) ||
      any(!is.finite(coords))) {
    stop("coords must be a nonempty finite numeric matrix.")
  }
  weight = as.numeric(weight)
  if (length(weight) != nrow(coords) || any(!is.finite(weight)) ||
      any(weight < 0) || sum(weight) <= 0) {
    stop("weight must be finite, nonnegative, aligned to coordinate rows, and have positive sum.")
  }
  weight = weight / sum(weight)
  as.numeric(crossprod(weight, coords))
}

fit_crossspecies_mapping = function(T1, T2, weight, lambda = 0.1,
                                    method = "linear_raw") {
  method = match.arg(method, c("linear_raw", "linear_centered"))
  if (!is.matrix(T1) || !is.numeric(T1) ||
      !is.matrix(T2) || !is.numeric(T2) ||
      nrow(T1) != nrow(T2) || !nrow(T1) ||
      any(!is.finite(T1)) || any(!is.finite(T2))) {
    stop("T1 and T2 must be finite matrices with equal rows.")
  }

  human_center = NULL
  mouse_center = NULL
  T1_fit = T1
  T2_fit = T2
  if (method == "linear_centered") {
    human_center = .weighted_coord_center(T1, weight)
    mouse_center = .weighted_coord_center(T2, weight)
    T1_fit = sweep(T1, 2L, human_center, `-`)
    T2_fit = sweep(T2, 2L, mouse_center, `-`)
  }

  list(
    method = method,
    centered = identical(method, "linear_centered"),
    human_center = human_center,
    mouse_center = mouse_center,
    R_mouse_to_human = fit_linear_mapping(
      T2_fit, T1_fit, weight, lambda),
    R_human_to_mouse = fit_linear_mapping(
      T1_fit, T2_fit, weight, lambda))
}

map_crossspecies_coords = function(coords, mapping_result,
                                    direction = c("mouse_to_human", "human_to_mouse"),
                                    method = NULL) {
  direction = match.arg(direction)
  if (!is.list(mapping_result)) stop("mapping_result must be a list.")
  if (is.null(method)) {
    if (!is.null(mapping_result$mapping_method)) {
      method = as.character(mapping_result$mapping_method)
    } else if (!is.null(mapping_result$method) &&
               mapping_result$method %in% c("linear_raw", "linear_centered")) {
      method = as.character(mapping_result$method)
    } else {
      method = "linear_raw"
    }
  }
  method = match.arg(method, c("linear_raw", "linear_centered"))
  mapping_name = paste0("R_", direction)
  if (is.null(mapping_result[[mapping_name]])) {
    stop("mapping_result lacks ", mapping_name, ".")
  }
  mapping = mapping_result[[mapping_name]]
  if (!is.matrix(coords) || !is.numeric(coords) || any(!is.finite(coords)) ||
      !is.matrix(mapping) || ncol(coords) != nrow(mapping)) {
    stop("Coordinates and cross-species mapping have incompatible dimensions.")
  }
  coords_to_map = coords
  if (method == "linear_centered") {
    source_center_name = if (direction == "mouse_to_human") {
      "mouse_center"
    } else {
      "human_center"
    }
    target_center_name = if (direction == "mouse_to_human") {
      "human_center"
    } else {
      "mouse_center"
    }
    source_center = mapping_result[[source_center_name]]
    target_center = mapping_result[[target_center_name]]
    if (is.null(source_center) || is.null(target_center) ||
        !is.numeric(source_center) || !is.numeric(target_center) ||
        length(source_center) != ncol(coords) ||
        length(target_center) != ncol(mapping) ||
        any(!is.finite(source_center)) || any(!is.finite(target_center))) {
      stop("Centered mapping has missing, nonfinite, or incompatible anchor centers.")
    }
    coords_to_map = sweep(coords, 2L, source_center, `-`)
  }
  mapped = as.matrix(coords_to_map %*% mapping)
  if (method == "linear_centered") {
    mapped = sweep(mapped, 2L, target_center, `+`)
  }
  dimnames(mapped) = list(rownames(coords), colnames(mapping))
  mapped
}

annotate_metatf_crossspecies = function(query_matrix, source_reference,
                                         target_reference, mapping_result,
                                         direction = c("mouse_to_human", "human_to_mouse"),
                                         max_hclust_cells = 20000L,
                                         min_node_cells = 20L,
                                         min_reference_purity = 0.95,
                                         max_compactness = 0.50,
                                         compactness_quantile = 0.90,
                                         return_projected = FALSE,
                                         verbose = TRUE) {
  direction = match.arg(direction)
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.")
  }
  if (isTRUE(verbose)) {
    message("[CAMERA Annotation] Step 1/4: Validating the query, source reference, target reference, and mapping inputs.")
  }
  .validate_reference(source_reference)
  .validate_reference(target_reference)
  if (!is.logical(return_projected) || length(return_projected) != 1L || is.na(return_projected)) {
    stop("return_projected must be TRUE or FALSE.")
  }
  expected = if (direction == "mouse_to_human") c("mouse", "human") else c("human", "mouse")
  observed = tolower(c(as.character(source_reference$species),
                       as.character(target_reference$species)))
  if (!identical(observed, expected)) stop("Reference species do not match direction ", direction, ".")
  # R is fitted in the complete stored native bases. Recomputing an SVD after
  # feature loss would invalidate R, so cross-species transfer fails explicitly.
  projection = project_query_to_space(query_matrix, source_reference,
                                       missing_feature_policy = "error")
  if (isTRUE(verbose)) {
    message(
      "[CAMERA Annotation] Step 2/4: Query projection into the ", expected[1L],
      " native META-TF space completed: ", nrow(projection$coords),
      " cells, ", length(projection$matched_features), " features, rank ",
      ncol(projection$coords), "."
    )
    message(
      "[CAMERA Annotation] Step 3/4: Mapping coordinates from the ", expected[1L],
      " space to the ", expected[2L], " space (", direction, ")."
    )
  }
  mapped = map_crossspecies_coords(projection$coords, mapping_result, direction)
  if (ncol(mapped) != ncol(target_reference$reference_coords) ||
      !identical(colnames(mapped), colnames(target_reference$reference_coords))) {
    stop("Mapped query does not match the target reference coordinate system.")
  }
  if (isTRUE(verbose)) {
    message(
      "[CAMERA Annotation] Cross-species mapping completed: ", nrow(mapped),
      " cells x ", ncol(mapped), " target-space dimensions."
    )
    message(
      "[CAMERA Annotation] Step 4/4: Running adaptive hierarchical clustering and reference-guided annotation against the ",
      expected[2L], " reference."
    )
  }
  reference_labels = if (!is.null(target_reference$cell_type_names)) {
    as.character(target_reference$cell_type_names)
  } else as.character(target_reference$cell_type_ids)
  has_signal = projection$has_signal & rowSums(mapped^2) > .Machine$double.eps^2
  result = annotate_from_coords(
    mapped, target_reference$reference_coords, reference_labels,
    has_signal = has_signal, max_hclust_cells = max_hclust_cells,
    min_node_cells = min_node_cells, min_reference_purity = min_reference_purity,
    max_compactness = max_compactness, compactness_quantile = compactness_quantile)
  result$native_embedding = projection$coords
  result$projected_expression = NULL
  if (isTRUE(return_projected)) {
    result$projected_expression = target_reference$U %*% t(mapped)
    dimnames(result$projected_expression) = list(target_reference$feature_genes,
                                                 rownames(mapped))
  }
  result$diagnostics$genes_used = projection$matched_features
  result$diagnostics$missing_reference_genes = projection$missing_features
  result$diagnostics$gene_fraction = projection$feature_fraction
  result$diagnostics$mapping_direction = direction
  result$diagnostics$lambda = mapping_result$lambda
  if (isTRUE(verbose)) {
    assigned_cells = sum(!is.na(result$labels) & nzchar(result$labels) &
                           result$labels != "unassigned")
    message(
      "[CAMERA Annotation] Cross-species annotation completed: ",
      length(result$labels), " cells, ", result$diagnostics$n_final_clusters,
      " terminal clusters, ", assigned_cells, " assigned cells, ",
      length(result$labels) - assigned_cells, " unassigned/no-signal cells."
    )
  }
  result
}
