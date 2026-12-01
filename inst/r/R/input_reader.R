camera_bounded_lines <- function(path, limits) {
  if (!file.exists(path) || dir.exists(path)) camera_abort("INPUT_NOT_FOUND", "A required input file is missing.")
  size <- file.info(path)$size
  if (!is.finite(size) || size > limits$max_input_bytes) camera_abort("RESOURCE_LIMIT", "Input file exceeds the byte limit.")
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rb") else file(path, "rb")
  on.exit(close(con))
  bytes <- tryCatch(readBin(con, "raw", n = limits$max_expanded_bytes + 1),
                    error = function(e) camera_abort("CORRUPT_INPUT", "Cannot decompress/read input file."),
                    warning = function(w) camera_abort("CORRUPT_INPUT", "Decompression/read warning: input integrity cannot be established."))
  if (length(bytes) > limits$max_expanded_bytes) camera_abort("RESOURCE_LIMIT", "Expanded input exceeds the byte limit.")
  if (any(bytes == as.raw(0))) camera_abort("CORRUPT_INPUT", "Text input contains NUL bytes.")
  text <- tryCatch(rawToChar(bytes), error = function(e) camera_abort("CORRUPT_INPUT", "Invalid text input."))
  if (!validUTF8(text)) camera_abort("CORRUPT_INPUT", "Text input must be UTF-8.")
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  list(lines = sub("\r$", "", lines), bytes = length(bytes), sha256 = camera_sha256(path))
}
camera_read_input <- function(input, params, root) {
  if (is.matrix(input) || inherits(input, "Matrix"))
    return(list(matrix = input, identity = list(format = "in_memory", trust = "local_R_caller",
      checksum = paste0("sha256_R_serialized_v3:", camera_object_hash(input)))))
  if (!is.list(input) || is.null(names(input)) || anyDuplicated(names(input)) ||
      length(setdiff(names(input), c("format", "path", "trusted"))))
    camera_abort("INVALID_INPUT_DESCRIPTOR", "Provide a matrix or list(format, path[, trusted]).")
  camera_scalar_string(input$format, "input.format"); camera_scalar_string(input$path, "input.path")
  input$path <- camera_user_path(input$path)
  if (!startsWith(input$path, "/")) camera_abort("INVALID_INPUT_DESCRIPTOR", "Input path must be absolute.")
  if (!file.exists(input$path)) camera_abort("INPUT_NOT_FOUND", "Input path does not exist.")
  path <- normalizePath(input$path, mustWork = TRUE)
  if (identical(input$format, "rds")) {
    trusted_root <- normalizePath(file.path(root, "tests/fixtures"), mustWork = FALSE)
    if (!isTRUE(input$trusted) || !camera_inside(path, trusted_root))
      camera_abort("UNTRUSTED_RDS", "RDS is restricted to explicitly trusted local fixtures inside runtime/tests/fixtures.")
    if (file.info(path)$size > params$limits$max_input_bytes) camera_abort("RESOURCE_LIMIT", "Trusted RDS exceeds byte limit.")
    before <- camera_sha256(path)
    x <- tryCatch(readRDS(path), error = function(e) camera_abort("CORRUPT_INPUT", "Cannot read trusted fixture RDS."))
    if (!identical(before, camera_sha256(path))) camera_abort("INPUT_CHANGED", "Input changed during reading.")
    return(list(matrix = x, identity = list(format = "rds", trust = "explicit_internal_fixture",
      path = path, checksum = paste0("sha256:", before))))
  }
  if (!identical(input$format, "10x_mtx") || !dir.exists(path))
    camera_abort("UNSUPPORTED_INPUT_FORMAT", "Supported formats are 10x_mtx directories and explicitly trusted internal matrix RDS.")
  names <- c("matrix.mtx", "features.tsv", "barcodes.tsv")
  paths <- vapply(names, function(n) {
    candidates <- file.path(path, c(n, paste0(n, ".gz")))
    present <- candidates[file.exists(candidates) & !dir.exists(candidates)]
    if (length(present) != 1) camera_abort("AMBIGUOUS_INPUT_FILES", paste("Exactly one plain or gzip", n, "is required."))
    present
  }, character(1))
  contents <- vector("list", 3L)
  remaining <- params$limits$max_expanded_bytes
  for (k in seq_along(paths)) {
    limits <- params$limits
    limits$max_expanded_bytes <- remaining
    contents[[k]] <- camera_bounded_lines(paths[k], limits)
    remaining <- remaining - contents[[k]]$bytes
    if (remaining < 0) camera_abort("RESOURCE_LIMIT", "Combined expanded input exceeds limit.")
  }
  if (length(contents[[2]]$lines) > params$limits$max_genes || length(contents[[3]]$lines) > params$limits$max_cells)
    camera_abort("RESOURCE_LIMIT", "Feature/barcode metadata exceeds dimension limits.")
  expanded <- sum(vapply(contents, `[[`, numeric(1), "bytes"))
  if (expanded > params$limits$max_expanded_bytes) camera_abort("RESOURCE_LIMIT", "Combined expanded input exceeds limit.")
  features <- strsplit(contents[[2]]$lines, "\t", fixed = TRUE)
  if (!length(features) || any(!lengths(features) %in% c(2L, 3L)) || length(unique(lengths(features))) != 1)
    camera_abort("CORRUPT_INPUT", "features.tsv must have two or three consistent tab-separated columns.")
  feature_ids <- vapply(features, `[[`, character(1), 1L)
  genes <- vapply(features, `[[`, character(1), 2L)
  if (any(!nzchar(feature_ids)) || anyDuplicated(feature_ids)) camera_abort("DUPLICATE_GENES", "Feature IDs must be unique and nonempty.")
  if (length(features[[1]]) == 3L && any(vapply(features, `[[`, character(1), 3L) != "Gene Expression"))
    camera_abort("UNSUPPORTED_FEATURE_TYPE", "Only Gene Expression features are accepted; mixed modalities are not silently filtered.")
  barcodes <- contents[[3]]$lines
  if (any(grepl("\t", barcodes))) camera_abort("CORRUPT_INPUT", "barcodes.tsv must contain one column.")
  lines <- contents[[1]]$lines
  if (!length(lines) || !lines[1] %in% c("%%MatrixMarket matrix coordinate integer general", "%%MatrixMarket matrix coordinate real general"))
    camera_abort("CORRUPT_INPUT", "Expected general coordinate integer/real Matrix Market format.")
  lines <- lines[-1]
  lines <- lines[!grepl("^%", lines)]
  if (!length(lines)) camera_abort("CORRUPT_INPUT", "Missing Matrix Market dimension header.")
  dims <- suppressWarnings(as.numeric(strsplit(trimws(lines[1]), "[[:space:]]+")[[1]]))
  if (length(dims) != 3 || any(!is.finite(dims)) || any(dims != floor(dims)) || dims[3] < 0)
    camera_abort("CORRUPT_INPUT", "Invalid Matrix Market dimensions/entry count.")
  camera_check_dimensions(dims[1], dims[2], dims[3], params$limits)
  if (dims[1] != length(genes) || dims[2] != length(barcodes)) camera_abort("INVALID_DIMENSIONS", "Matrix rows/columns do not match features/barcodes; no transpose is attempted.")
  if (16 * expanded + 96 * dims[3] > params$limits$max_estimated_bytes)
    camera_abort("RESOURCE_LIMIT", "Text parsing working-memory estimate exceeds limit.")
  entries <- lines[-1]
  if (length(entries) != dims[3]) camera_abort("CORRUPT_INPUT", "Matrix Market entry count differs from header.")
  numeric_pattern <- "^[[:space:]]*[0-9]+[[:space:]]+[0-9]+[[:space:]]+[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?[[:space:]]*$"
  if (any(!grepl(numeric_pattern, entries))) camera_abort("CORRUPT_INPUT", "Each matrix entry must contain two integer indices and one numeric value.")
  vals <- if (length(entries)) scan(text = paste(entries, collapse = "\n"), what = double(), quiet = TRUE) else numeric()
  triples <- matrix(vals, nrow = 3)
  i <- triples[1, ]; j <- triples[2, ]; x <- triples[3, ]
  if (any(!is.finite(vals)) || any(i < 1 | i > dims[1] | j < 1 | j > dims[2]))
    camera_abort("CORRUPT_INPUT", "Nonfinite value or out-of-bounds matrix index.")
  if (anyDuplicated(i + dims[1] * (j - 1))) camera_abort("DUPLICATE_COORDINATES", "Repeated matrix entries are not silently aggregated.")
  counts <- Matrix::sparseMatrix(i = i, j = j, x = x, dims = dims[1:2], dimnames = list(genes, barcodes))
  identities <- lapply(seq_along(paths), function(k) {
    if (!identical(contents[[k]]$sha256, camera_sha256(paths[k]))) camera_abort("INPUT_CHANGED", "Input changed during reading.")
    list(file = unname(paths[k]), sha256 = contents[[k]]$sha256, expanded_bytes = contents[[k]]$bytes)
  })
  list(matrix = counts, identity = list(format = "10x_mtx", path = path, files = identities,
       gene_field = "features.tsv column 2 (provided symbol; no conversion)", orientation = "genes_by_cells"))
}
