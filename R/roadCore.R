#' Core ROAD Coordinate-Descent Solver
#'
#' Fit the ROAD weight path by coordinate descent.  The objective is
#' \deqn{0.5 w' \Sigma w + \lambda ||w||_1 + 0.5 \gamma (Aw - b)'(Aw - b),}
#' solved along a decreasing penalty path with warm starts.
#'
#' @param A Numeric vector of mean half-differences (\code{mud}).
#' @param b Numeric scalar; the target of the augmented term (usually 1).
#' @param Sigma Numeric pooled covariance matrix.
#' @param lamList Numeric vector of penalties in decreasing order.
#' @param para Parameter list with \code{gamma}, \code{iterMax}, \code{epsCon},
#'   and optionally \code{outerMax}.
#' @return A list with the weight path \code{wPath} (one column per penalty)
#'   and the number of nonzero weights \code{num}.
#' @export
#' @examples
#' set.seed(1)
#' x <- rbind(matrix(rnorm(40), 20, 2), matrix(rnorm(40, 1), 20, 2))
#' y <- rep(0:1, each = 20)
#' s <- stat(x, y)
#' para <- list(gamma = 10, iterMax = 50, epsCon = 1e-2, outerMax = 20)
#' path <- roadCore(s$mud, 1, s$Sigma, logspace(-2, -1, 5), para)
#' dim(path$wPath)
roadCore <- function(A, b, Sigma, lamList, para) {
  A <- as.numeric(A)
  Sigma <- as.matrix(Sigma)
  p <- length(A)
  if (nrow(Sigma) != p || ncol(Sigma) != p) {
    stop("Sigma must be a square matrix with one row per element of A")
  }
  gamma <- as.numeric(para$gamma)
  iterMax <- as.integer(para$iterMax)
  epsCon <- as.numeric(para$epsCon)
  outerMax <- as.integer(if (is.null(para$outerMax)) 100 else para$outerMax)
  K <- length(lamList)

  A1 <- gamma * A
  cons <- A1^2 / gamma + diag(Sigma)
  cons[!is.finite(cons) | cons <= 0] <- 1

  wPath <- matrix(0, nrow = p, ncol = K)
  w0 <- numeric(p)
  num <- integer(K)

  coordinate_update <- function(w, j, lambda) {
    row <- Sigma[, j] + gamma * A[j] * A
    uHat <- A1[j] * b - sum(row * w) + cons[j] * w[j]
    soft_threshold(uHat, lambda) / cons[j]
  }

  for (i in seq_len(K)) {
    lambda <- lamList[i]

    # One full sweep.
    wlast <- w0
    for (j in seq_len(p)) {
      w0[j] <- coordinate_update(w0, j, lambda)
    }
    error <- sum(abs(w0 - wlast))

    outer <- 0L
    while (error > epsCon && outer < outerMax) {
      outer <- outer + 1L
      active <- which(w0 != 0)

      # Refine on the active set.
      inner <- 1L
      while (error > epsCon && inner < iterMax && length(active) > 0) {
        inner <- inner + 1L
        wlast <- w0
        for (j in active) {
          w0[j] <- coordinate_update(w0, j, lambda)
        }
        error <- sum(abs(w0 - wlast))
      }

      # Full sweep to refresh the active set.
      wlast <- w0
      for (j in seq_len(p)) {
        w0[j] <- coordinate_update(w0, j, lambda)
      }
      error <- sum(abs(w0 - wlast))
    }
    if (outer >= outerMax && error > epsCon) {
      warning(sprintf("roadCore did not converge at penalty index %d", i))
    }

    wPath[, i] <- w0
    num[i] <- sum(w0 != 0)
  }

  list(wPath = wPath, num = num)
}
