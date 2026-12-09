library(scidv2)

check_graphics_devices <- function() {
  # Opening two devices makes a failure to restore the current one observable.
  pdf(NULL)
  first <- dev.cur()
  on.exit(dev.off(first), add = TRUE)
  pdf(NULL)
  second <- dev.cur()
  on.exit(dev.off(second), add = TRUE)
  devices <- dev.list()

  set.seed(23)
  x <- rbind(A = rpois(70, rep(c(22, 4), each = 35)),
             B = rpois(70, rep(c(4, 22), each = 35)))
  colnames(x) <- paste0("cell", seq_len(ncol(x)))
  weights <- list(group_A = c(A = 1, B = -0.5), group_B = c(A = -0.5, B = 1))
  scid_score_matrix(x, weights, seed = 1)
  restored_on_success <- identical(dev.cur(), second) && identical(dev.list(), devices)

  dev.set(second)
  # Both genes vary, but their contributions cancel. The mixture fit fails.
  x["B", ] <- x["A", ]
  error <- tryCatch(scid_score_matrix(x, list(group_A = c(A = 1, B = -1)), seed = 1),
                    error = identity)
  stopifnot(inherits(error, "error"), restored_on_success,
            identical(dev.cur(), second), identical(dev.list(), devices))
}

check_graphics_devices()
