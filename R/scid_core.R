# Load the vendored scID 2.2 scoring functions in an isolated environment.

.scid_load_upstream <- local({
  loaded <- NULL
  function() {
    if (!is.null(loaded)) return(loaded)
    root <- system.file("upstream", "R", package = "scidv2", mustWork = TRUE)
    environment <- new.env(parent = asNamespace("stats"))
    for (file in c("normalization_functions.R", "fit_GMM.R", "scID.R")) {
      sys.source(file.path(root, file), envir = environment)
    }
    loaded <<- environment
    loaded
  }
})

.scid_gene_ids <- function(ids, what) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids))) stop(what, " must be nonempty strings.")
  canonical <- make.names(toupper(ids), unique = FALSE)
  if (anyDuplicated(canonical)) stop(what, " collide after scID gene-name normalization.")
  canonical
}
