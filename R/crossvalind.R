#' Generate Balanced Cross-Validation Fold Labels
#'
#' Return a random permutation of fold labels with as close to equal fold sizes
#' as possible.  This mirrors the original MATLAB \code{crossvalind('Kfold')}
#' helper and the Python implementation.
#'
#' @param N Number of observations.
#' @param kfold Number of folds.
#' @return An integer vector of fold labels of length \code{N}.
#' @export
#' @examples
#' set.seed(1)
#' table(crossvalind(23, 5))
crossvalind <- function(N, kfold) {
  N <- as.integer(N)
  kfold <- as.integer(kfold)
  if (N < 1 || kfold < 2 || kfold > N) {
    stop("require 2 <= kfold <= N")
  }
  remainder <- N %% kfold
  parts <- vector("list", 0)
  if (remainder > 0) {
    parts[[length(parts) + 1]] <- sample.int(kfold, remainder)
  }
  for (i in seq_len(N %/% kfold)) {
    parts[[length(parts) + 1]] <- sample.int(kfold, kfold)
  }
  sample(unlist(parts, use.names = FALSE))
}
