# From BatadaLab/scID 2.2 by Katerina Boufea and Nizar N. Batada.
# GPL-3.0. See NOTICE.md for the source and modification details.
# Modified 2026-11-25 to retain only the gene transform used by the scorer.
#' Function to row-normalize a numerical vector by the 99th percentile 
#' 
#' @param x Numerical vector
#' 
#' @return Vector with normalized values
#' @export
normalize_gene <- function(x) {
  
  x <- x + 1 
  pctl <- quantile(x, 0.99, na.rm = TRUE)
  x_norm <- pmin(x / pctl, 1)
  
  x_norm
}
