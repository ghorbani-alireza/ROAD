#' Simulate Data for ROAD Demonstration
#'
#' Generate two-class data following the ROAD example: a shared compound
#' symmetry covariance with unit variances and common correlation \code{rho},
#' and a mean shift of one in the first \code{s0} predictors for the second
#' class.
#'
#' @param p Number of predictors.
#' @param n Number of observations per class.
#' @param s0 Number of predictors whose mean differs between classes.
#' @param rho Common pairwise correlation, in
#'   \code{(-1 / (p - 1), 1)}.
#' @param randSeed Random seed.
#' @return A list with \code{x}, \code{y}, \code{xtest}, and \code{ytest}.
#' @export
#' @examples
#' sim_data <- simulate_road_data(p = 20, n = 50, s0 = 4, rho = 0.3,
#'   randSeed = 1)
#' dim(sim_data$x)
simulate_road_data <- function(p = 1000, n = 300, s0 = 10, rho = 0.5,
                               randSeed = 1) {
  p <- as.integer(p)
  n <- as.integer(n)
  s0 <- as.integer(s0)
  if (p < 1 || n < 2 || s0 < 0 || s0 > p) {
    stop("invalid p, n, or s0")
  }
  lower_bound <- if (p > 1) -1 / (p - 1) else -Inf
  if (!is.finite(rho) || rho <= lower_bound || rho >= 1) {
    stop("rho must lie strictly between -1/(p-1) and 1")
  }

  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv)
  } else {
    NULL
  }
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(randSeed)

  mu1 <- rep(0, p)
  mu2 <- rep(0, p)
  if (s0 > 0) {
    mu2[seq_len(s0)] <- 1
  }

  root_a <- sqrt(1 - rho)
  root_b <- (sqrt(1 + (p - 1) * rho) - root_a) / p
  draw <- function(mu, m) {
    epsilon <- matrix(stats::rnorm(m * p), nrow = m, ncol = p)
    values <- root_a * epsilon + root_b * rowSums(epsilon)
    sweep(values, 2, mu, "+")
  }

  x <- rbind(draw(mu1, n), draw(mu2, n))
  y <- rep(c(0, 1), each = n)
  xtest <- rbind(draw(mu1, n), draw(mu2, n))
  ytest <- rep(c(0, 1), each = n)
  list(x = x, y = y, xtest = xtest, ytest = ytest)
}
