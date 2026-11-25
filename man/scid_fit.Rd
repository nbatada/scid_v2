\name{scid_fit_reference}
\alias{scid_fit_reference}
\alias{scid_fit_seurat}
\title{Fit signed scID signatures from a labeled reference}
\usage{
scid_fit_reference(reference, reference_labels, log_fc = 0.5)
scid_fit_seurat(reference, label_key, assay, layer, log_fc = 0.5)
}
\arguments{
  \item{reference}{A dense or numeric sparse genes-by-cells matrix or a
    Seurat object. Supply raw nonnegative integer RNA counts.}
  \item{reference_labels}{A character vector of labels named in matrix cell
    order. Supply at least two groups with at least three cells each.
    The label \code{unassigned} is reserved.}
  \item{label_key}{Name of the Seurat metadata column containing the labels.}
  \item{assay, layer}{Explicit names of the Seurat assay and raw-count layer.
    The layer must contain every cell in object order.}
  \item{log_fc}{The upstream marker-discovery log fold-change threshold.}
}
\description{
Fit weights using the installed original scID 2.2 package. It discovers
signed markers from the counts using Seurat LogNormalize and MAST, then
fits Fisher weights using the native per-gene 99th-percentile transform of
raw marker counts. Reuse the weights with \code{scid_score_matrix}
or \code{scid_score_seurat}.
}
\value{A list containing the marker table and a named list of signed
gene weights by reference population.}
