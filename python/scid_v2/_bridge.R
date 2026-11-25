# Internal transport for the AnnData interface.
args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("scidv2", quietly = TRUE) ||
    utils::packageVersion("scidv2") != "0.1.0") {
  stop("Install the paired scidv2 0.1.0 R package and make it visible to Rscript.")
}
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("Install the jsonlite R package to use the AnnData interface.")
}
directory <- args[[1L]]
request <- jsonlite::read_json(file.path(directory, "input.json"))
expression <- methods::as(Matrix::readMM(file.path(directory, "input.mtx")), "CsparseMatrix")
dimnames(expression) <- list(unlist(request$genes, use.names = FALSE),
                             unlist(request$cells, use.names = FALSE))
if (identical(request$operation, "fit")) {
  reference_labels <- setNames(unlist(request$labels, use.names = FALSE), colnames(expression))
  fit <- scidv2::scid_fit_reference(expression, reference_labels, request$log_fc)
  response <- list(
    weights = lapply(fit$weights, function(w) lapply(as.list(w), jsonlite::unbox)),
    markers = fit$markers
  )
} else if (identical(request$operation, "score")) {
  signature_weights <- lapply(request$weights, unlist)
  result <- scidv2::scid_score_matrix(expression, signature_weights,
                                      allow_missing_genes = request$allow_missing_genes,
                                      seed = request$seed)
  response <- list(labels = unname(result$labels), scores = unname(as.matrix(result$scores)),
                   populations = rownames(result$scores), cells = colnames(result$scores))
} else {
  stop("Unsupported scID operation.")
}
# Seventeen significant digits preserve binary64 values during JSON transport.
jsonlite::write_json(response, file.path(directory, "output.json"), digits = I(17))
