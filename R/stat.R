#' Compute ROAD Statistics
#'
#' Compute the class means, their average and half-difference, and the pooled
#' covariance matrix used by the ROAD algorithm.
#'
#' @param x Numeric matrix of predictors (observations in rows).
#' @param y Numeric labels coded as \code{0/1} or \code{1/2}.
#' @return A list with \code{x1}, \code{x2}, \code{n1}, \code{n2}, \code{mu1},
#'   \code{mu2}, \code{mua}, \code{mud}, and \code{Sigma}.
#' @export
#' @examples
#' set.seed(1)
#' x <- rbind(matrix(rnorm(40), 20, 2), matrix(rnorm(40, 1), 20, 2))
#' y <- rep(0:1, each = 20)
#' stat(x, y)$mud
stat <- function(x, y) {
  x <- as.matrix(x)
  y <- as.numeric(y)
  if (length(y) != nrow(x)) {
    stop("x and y have different numbers of observations")
  }
  if (min(y) == 0) {
    y <- y + 1
  }
  x1 <- x[y == 1, , drop = FALSE]
  x2 <- x[y == 2, , drop = FALSE]
  n1 <- nrow(x1)
  n2 <- nrow(x2)
  if (n1 < 2 || n2 < 2) {
    stop("each class needs at least two observations")
  }
  mu1 <- colMeans(x1)
  mu2 <- colMeans(x2)
  list(
    x1 = x1,
    x2 = x2,
    n1 = n1,
    n2 = n2,
    mu1 = mu1,
    mu2 = mu2,
    mua = (mu2 + mu1) / 2,
    mud = (mu2 - mu1) / 2,
    Sigma = (n1 * stats::cov(x1) + n2 * stats::cov(x2)) / (n1 + n2)
  )
}
