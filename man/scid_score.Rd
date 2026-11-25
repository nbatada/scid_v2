\name{scid_score_matrix}
\alias{scid_score_matrix}
\alias{scid_score_seurat}
\title{Score query cells with signed scID signatures}
\usage{
scid_score_matrix(target, signature_weights, allow_missing_genes = FALSE,
  seed = NULL)
scid_score_seurat(target, signature_weights, assay, layer,
  allow_missing_genes = FALSE, seed = NULL)
}
\arguments{
  \item{target}{A dense numeric matrix, numeric sparse Matrix, or Seurat
    object as required by the entry point. Matrices have genes in rows
    and cells in columns.}
  \item{signature_weights}{A named list of populations. Each population has
    a named numeric vector of signed gene weights.}
  \item{assay, layer}{Explicit names of the Seurat assay and query layer.
    The layer must contain every cell in object order.}
  \item{allow_missing_genes}{Whether to use only signature genes that are
    present and expressed in the query. Each population must retain a
    nonzero weight and the signatures must span at least two genes.}
  \item{seed}{Optional integer seed for the mixture fits.}
}
\description{
Apply the scID 2.2 precomputed-weight scoring path. Supply linear
library-depth-normalized expression computed across the full RNA library.
By default all signature genes must be present and variable in the query.
Scores and labels can depend on the other cells submitted in the query.
}
\value{A list with labels named by cell ID, a population-by-cell score
table, markers, and weights. The scorer uses \code{unassigned} for cells
without a match.}
\references{Boufea, Seth and Batada (2020). iScience 23(3), 100914.
\doi{10.1016/j.isci.2020.100914}}
