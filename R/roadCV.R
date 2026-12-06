#' Cross-Validation for ROAD
#'
#' Perform stratified k-fold cross-validation over the penalty path stored in a
#' fitted ROAD model.  The penalty with the smallest cross-validation error is
#' selected; ties are resolved in favour of the larger penalty index (the
#' sparser end of the path), matching the original implementation.
#'
#' @param x Numeric matrix of training predictors.
#' @param y Binary training labels.
#' @param fit A fitted model returned by \code{road}.
#' @param nfold Number of folds.  A value stored in \code{fit$para$nfold}
#'   takes precedence.
#' @param tracking If \code{1}, report fold progress.
#' @return A list with \code{error} (one value per penalty), \code{lamind}
#'   (selected index), \code{w} (selected weights), and \code{num} (number of
#'   nonzero weights).
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_road_data(p = 6, n = 25, s0 = 3, rho = 0.3, randSeed = 1)
#' fit <- road(sim$x, sim$y, para = list(K = 20, iterMax = 50))
#' cv <- roadCV(sim$x, sim$y, fit, nfold = 3)
#' cv$lamind
roadCV <- function(x, y, fit, nfold = 5, tracking = 0) {
  x <- as.matrix(x)
  y <- as.vector(y)
  para <- fit$para
  if (!is.null(para$nfold)) {
    nfold <- para$nfold
  }
  nfold <- as.integer(nfold)

  encoded <- encode_labels(y)
  ywork <- encoded$work
  if (para$sRoad != 0) {
    x <- x[, fit$para$sInd, drop = FALSE]
  }
  n <- nrow(x)
  K <- length(fit$lamList)
  if (n != length(ywork)) {
    stop("x and y have different numbers of observations")
  }

  x1 <- x[ywork == 1, , drop = FALSE]
  x2 <- x[ywork == 2, , drop = FALSE]
  n1 <- nrow(x1)
  n2 <- nrow(x2)
  nfold <- min(nfold, n1, n2)
  if (nfold < 2) {
    stop("not enough observations per class for cross-validation")
  }

  indices1 <- crossvalind(n1, nfold)
  indices2 <- crossvalind(n2, nfold)
  errorMat <- matrix(0, nrow = nfold, ncol = K)

  for (i in seq_len(nfold)) {
    if (tracking == 1) {
      message(sprintf("CV %d of %d", i, nfold))
    }
    test1 <- indices1 == i
    test2 <- indices2 == i
    x1train <- x1[!test1, , drop = FALSE]
    x2train <- x2[!test2, , drop = FALSE]
    x1test <- x1[test1, , drop = FALSE]
    x2test <- x2[test2, , drop = FALSE]
    n1train <- nrow(x1train)
    n2train <- nrow(x2train)
    if (n1train < 2 || n2train < 2) {
      next
    }

    mu1 <- colMeans(x1train)
    mu2 <- colMeans(x2train)
    mua <- (mu2 + mu1) / 2
    mud <- (mu2 - mu1) / 2
    Sigma <- (n1train * stats::cov(x1train) +
      n2train * stats::cov(x2train)) / (n1train + n2train)
    if (para$dRoad != 0) {
      Sigma <- diag(diag(Sigma))
    }

    path <- roadCore(mud, 1, Sigma, fit$lamList, para)
    wPath <- path$wPath

    dist1 <- center_matrix(x1test, mua) %*% wPath
    dist2 <- -center_matrix(x2test, mua) %*% wPath
    wNorm <- sqrt(colSums(wPath^2))
    wNorm[!is.finite(wNorm) | wNorm <= 0] <- 1
    dist1 <- sweep(dist1, 2, wNorm, "/")
    dist2 <- sweep(dist2, 2, wNorm, "/")

    errorMat[i, ] <- colSums(dist1 > 0) + colSums(dist2 > 0)
  }

  error <- colSums(errorMat) / n
  lamind <- max(which(error == min(error)))
  w <- fit$wPath[, lamind]
  list(
    error = error,
    lamind = lamind,
    w = w,
    num = sum(w != 0)
  )
}
