# Internal helpers shared by the ROAD R package.

#' Generate Logarithmically Spaced Values
#'
#' Return \code{n} points spaced evenly on a log10 scale between \code{10^a}
#' and \code{10^b}.
#'
#' @param a Starting exponent (log10 of the first value).
#' @param b Ending exponent (log10 of the last value).
#' @param n Number of points.
#' @return A numeric vector of length \code{n}.
#' @export
#' @examples
#' logspace(-2, 0, 5)
logspace <- function(a, b, n = 50) {
  10^seq(a, b, length.out = n)
}

# Soft-thresholding operator.
soft_threshold <- function(z, penalty) {
  sign(z) * pmax(abs(z) - penalty, 0)
}

# Default parameters of the ROAD algorithm.  Values supplied by the user take
# precedence; missing entries are filled in.
merge_para <- function(para = NULL) {
  defaults <- list(
    alpha = 0,
    iterMax = 100,
    epsCon = 1e-2,
    epsilon = 1e-3,
    K = 100,
    gamma = 10,
    outerMax = 100
  )
  if (is.null(para)) {
    para <- list()
  }
  if (!is.list(para)) {
    stop("para must be a list or NULL")
  }
  for (name in names(defaults)) {
    if (is.null(para[[name]])) {
      para[[name]] <- defaults[[name]]
    }
  }
  if (para$K < 1 || para$iterMax < 1 || para$outerMax < 1) {
    stop("K, iterMax, and outerMax must be positive integers")
  }
  if (para$epsilon <= 0 || para$epsilon >= 1) {
    stop("epsilon must lie in (0, 1)")
  }
  if (para$gamma <= 0) {
    stop("gamma must be positive")
  }
  if (para$alpha < 0 || para$alpha >= 1) {
    stop("alpha must lie in [0, 1)")
  }
  para
}

# Map arbitrary two-class labels to the internal 1/2 coding.
encode_labels <- function(y) {
  labels <- sort(unique(y))
  if (length(labels) != 2) {
    stop("y must contain exactly two classes")
  }
  list(
    labels = labels,
    work = ifelse(y == labels[1], 1L, 2L)
  )
}

# Translate a logical "second class" indicator back to the input coding.
decode_class <- function(positive, labels) {
  ifelse(positive, labels[2], labels[1])
}

# Subtract a vector from every row of a matrix.
center_matrix <- function(X, center) {
  sweep(as.matrix(X), 2, center, "-")
}
