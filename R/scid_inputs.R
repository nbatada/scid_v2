# Matrix and Seurat interfaces for the published scID 2.2 method.
scid_numeric_expression <- function(target) {
  if (!is.matrix(target) && !inherits(target, "sparseMatrix")) {
    stop("Supply a dense numeric matrix or a Matrix sparse matrix with genes in rows.")
  }
  if (is.null(rownames(target)) || is.null(colnames(target)) ||
      anyNA(rownames(target)) || anyNA(colnames(target)) ||
      any(!nzchar(rownames(target))) || any(!nzchar(colnames(target))) ||
      anyDuplicated(rownames(target)) || anyDuplicated(colnames(target))) {
    stop("Expected unique, nonempty gene and cell IDs.")
  }
  if (nrow(target) < 2L || ncol(target) < 2L) stop("Expected at least two genes and cells.")
  values <- if (inherits(target, "sparseMatrix")) {
    if (!inherits(target, "dMatrix")) stop("Supply a numeric sparse Matrix.")
    target@x
  } else target
  if (!is.numeric(values) || any(!is.finite(values)) || any(values < 0)) {
    stop("The selected normalized expression must contain finite, nonnegative numbers.")
  }
  .scid_gene_ids(rownames(target), "Gene IDs")
}

scid_signature_weights <- function(signature_weights, gene_ids, allow_missing_genes) {
  if (!is.list(signature_weights) || !length(signature_weights) ||
      is.null(names(signature_weights)) || anyNA(names(signature_weights)) ||
      any(!nzchar(names(signature_weights))) || anyDuplicated(names(signature_weights)) ||
      "unassigned" %in% names(signature_weights)) {
    stop("Supply a named list of reference-population weights; 'unassigned' is reserved.")
  }
  lapply(signature_weights, function(w) {
    if (!is.numeric(w) || !length(w) || any(!is.finite(w)) || !any(w != 0) ||
        is.null(names(w)) || anyNA(names(w)) || any(!nzchar(names(w)))) {
      stop("Each population needs finite, named gene weights with a nonzero weight.")
    }
    canonical <- .scid_gene_ids(names(w), "Weight gene IDs")
    present <- canonical %in% gene_ids
    if (!allow_missing_genes && !all(present)) stop("Some signature genes are absent from the target.")
    if (!any(w[present] != 0)) stop("A population has no nonzero weights among effective genes.")
    setNames(as.numeric(w[present]), canonical[present])
  })
}

scid_score_matrix <- function(target, signature_weights, allow_missing_genes = FALSE,
                              seed = NULL) {
  gene_ids <- scid_numeric_expression(target)
  effective_genes <- if (allow_missing_genes) gene_ids[Matrix::rowSums(target) > 0] else gene_ids
  valid_weights <- scid_signature_weights(signature_weights, effective_genes, allow_missing_genes)
  selected <- unique(unlist(lapply(valid_weights, names), use.names = FALSE))
  if (length(selected) < 2L) stop("scID requires at least two distinct signature genes.")
  # Validate only the selected signature rows; do not convert the full assay to dense.
  block <- as.matrix(target[match(selected, gene_ids), , drop = FALSE])
  if (!allow_missing_genes && any(apply(block, 1L, function(row) min(row) == max(row)))) {
    stop("Some signature genes are constant in the selected target layer.")
  }
  marker_sets <- Map(function(w, label) {
    data.frame(gene = names(w), cluster = label, stringsAsFactors = FALSE)
  }, valid_weights, names(valid_weights))
  markers <- do.call(rbind, unname(marker_sets))
  # The 2.2 core cannot accept a sparse matrix directly (base rowSums).
  # In this precomputed-weights path it only scores the signature genes.
  # Pass just their dense block; all other assay rows remain sparse.
  rownames(block) <- selected
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || is.na(as.integer(seed)) || seed != as.integer(seed)) {
      stop("seed must be a single integer.")
    }
    old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
      else assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
  }
  result <- .scid_run_core(block, markers, valid_weights)
  cell_ids <- colnames(target)
  if (!identical(names(result$labels), cell_ids) ||
      !identical(colnames(result$scores), cell_ids)) {
    stop("The legacy engine did not retain target cell IDs and order.")
  }
  if (any(!is.finite(as.matrix(result$scores)))) stop("The legacy engine returned nonfinite scores.")
  result
}

.scid_run_core <- function(target, markers, weights) {
  upstream <- .scid_load_upstream()
  # The legacy dependency can open a graphics device even when no figure is
  # requested. Isolate it from the caller's plot and from the working directory.
  previous <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  on.exit({
    grDevices::dev.off(device)
    if (previous %in% grDevices::dev.list()) grDevices::dev.set(previous)
  }, add = TRUE)
  upstream$scid_multiclass(target_gem = target, markers = markers, weights = weights)
}

scid_score_seurat <- function(target, signature_weights, assay, layer,
                              allow_missing_genes = FALSE, seed = NULL) {
  scid_score_matrix(scid_seurat_layer(target, assay, layer), signature_weights,
                    allow_missing_genes = allow_missing_genes, seed = seed)
}

scid_fit_reference <- function(reference, reference_labels, log_fc = 0.5) {
  if (!requireNamespace("scID", quietly = TRUE) ||
      utils::packageVersion("scID") != "2.2") {
    stop("Reference fitting requires upstream scID 2.2. See the installation guide.")
  }
  if (is.null(rownames(reference)) || is.null(colnames(reference)) ||
      anyNA(rownames(reference)) || anyNA(colnames(reference)) ||
      any(!nzchar(rownames(reference))) || any(!nzchar(colnames(reference))) ||
      anyDuplicated(colnames(reference))) {
    stop("Expected unique, nonempty reference cell IDs and nonempty gene IDs.")
  }
  if (!is.character(reference_labels) || !identical(names(reference_labels), colnames(reference)) ||
      anyNA(reference_labels) || any(!nzchar(reference_labels)) ||
      "unassigned" %in% reference_labels || length(unique(reference_labels)) < 2L ||
      any(table(reference_labels) < 3L)) {
    stop("Provide complete reference labels aligned by cell ID (at least two groups, three cells per group); 'unassigned' is reserved.")
  }
  if (!is.numeric(log_fc) || length(log_fc) != 1L || !is.finite(log_fc) || log_fc < 0) {
    stop("log_fc must be a finite nonnegative threshold.")
  }
  values <- if (inherits(reference, "sparseMatrix")) reference@x else reference
  if (!is.numeric(values) || any(!is.finite(values)) ||
      any(values < 0) || any(values != trunc(values))) {
    stop("Select a raw, nonnegative integer count layer for the reference.")
  }
  gene_ids <- make.names(toupper(rownames(reference)))
  if (anyDuplicated(gene_ids)) stop("Reference gene IDs collide under scID's gene naming rules.")
  rownames(reference) <- gene_ids
  reference <- reference[Matrix::rowSums(reference) != 0, , drop = FALSE]
  if (nrow(reference) < 2L || any(Matrix::colSums(reference) == 0)) {
    stop("The reference count layer must have at least two expressed genes and no empty cells.")
  }

  # Native scID marker discovery uses Seurat LogNormalize and MAST before
  # calculating the reference-population Fisher weights.
  markers <- scID::find_markers(reference, reference_labels, log_fc,
                                only.pos = FALSE, normalize_reference = TRUE)
  populations <- unique(as.character(markers$cluster))
  if (!setequal(populations, unique(reference_labels))) {
    stop("Marker discovery yielded no signatures for one or more reference populations.")
  }
  genes <- unique(markers$gene)
  if (!all(genes %in% rownames(reference))) {
    stop("Marker IDs changed during Seurat normalization; use shared, unambiguous gene IDs.")
  }
  # The original reference-side weight calculation applies the per-gene
  # 99th-percentile transform to the raw marker counts.
  reference_signatures <- as.matrix(reference[genes, , drop = FALSE])
  normalized <- t(apply(reference_signatures, 1L, scID::normalize_gene))
  if (any(!is.finite(normalized))) stop("Some reference markers could not be scaled.")
  weights <- setNames(lapply(populations, function(population) {
    signature <- markers$gene[as.character(markers$cluster) == population]
    in_population <- names(reference_labels)[reference_labels == population]
    scID::scID_weight(normalized[signature, , drop = FALSE], in_population,
                      setdiff(names(reference_labels), in_population))
  }), populations)
  if (any(vapply(weights, function(w) any(!is.finite(w)) || !any(w != 0), logical(1)))) {
    stop("scID produced nonfinite or all-zero reference weights for a population.")
  }
  # Keep source evidence available; fitting does not look at the target.
  list(markers = markers, weights = weights)
}

scid_seurat_layer <- function(object, assay, layer) {
  if (!requireNamespace("SeuratObject", quietly = TRUE) ||
      utils::packageVersion("SeuratObject") < "5.0.0") {
    stop("The Seurat interface requires SeuratObject 5.0.0 or later.")
  }
  if (!inherits(object, "Seurat")) stop("Expected a Seurat object.")
  if (!is.character(assay) || length(assay) != 1L || is.na(assay) ||
      !assay %in% names(object@assays)) stop("Name an existing Seurat assay explicitly.")
  assay_object <- object[[assay]]
  if (!is.character(layer) || length(layer) != 1L || is.na(layer) ||
      !layer %in% SeuratObject::Layers(assay_object)) stop("Name an existing layer explicitly.")
  matrix <- SeuratObject::LayerData(assay_object, layer = layer)
  if (!identical(colnames(matrix), colnames(object))) {
    stop("The chosen layer must contain every target cell in object order; check split layers.")
  }
  matrix
}

scid_fit_seurat <- function(reference, label_key, assay, layer, log_fc = 0.5) {
  matrix <- scid_seurat_layer(reference, assay, layer)
  labels <- scid_seurat_labels(reference, label_key, colnames(matrix))
  scid_fit_reference(matrix, labels, log_fc)
}

scid_seurat_labels <- function(reference, label_key, cells) {
  metadata <- reference[[]]
  if (!is.character(label_key) || length(label_key) != 1L || is.na(label_key) ||
      !label_key %in% colnames(metadata)) stop("Choose an existing reference metadata label column.")
  labels <- metadata[cells, label_key, drop = TRUE]
  if (anyNA(labels)) stop("The reference label column has missing entries.")
  setNames(as.character(labels), cells)
}
