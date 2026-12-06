#' Fit a ROAD Classifier
#'
#' Fit the Regularized Optimal Affine Discriminant weight path.  The fitted
#' model contains the full path over the penalty grid; use \code{roadCV} to
#' select one penalty and \code{roadPredict} to classify new observations.
#'
#' @param x Numeric matrix of training predictors.
#' @param y Binary class labels (any two distinct values).
#' @param dRoad Integer; if nonzero, use the diagonal covariance version.
#' @param sRoad Integer; \code{0} for no screening, \code{1} for the first
#'   screening rule, and \code{2} for the augmented screening rule.
#' @param para Optional parameter list.  Supported entries are \code{alpha},
#'   \code{iterMax}, \code{epsCon}, \code{epsilon}, \code{K}, \code{gamma},
#'   \code{outerMax}, and \code{nfold}.
#' @return A list with \code{lamList}, \code{wPath}, \code{num}, \code{error},
#'   \code{para}, \code{mua}, \code{mud}, \code{Sigma}, \code{labels}, and
#'   \code{selected}.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_road_data(p = 6, n = 25, s0 = 3, rho = 0.3, randSeed = 1)
#' fit <- road(sim$x, sim$y, para = list(K = 20, iterMax = 50))
#' dim(fit$wPath)
road <- function(x, y, dRoad = 0, sRoad = 0, para = NULL) {
  x <- as.matrix(x)
  y <- as.vector(y)
  para <- merge_para(para)
  dRoad <- as.integer(dRoad)
  sRoad <- as.integer(sRoad)
  if (!dRoad %in% c(0, 1)) {
    stop("dRoad must be 0 or 1")
  }
  if (!sRoad %in% c(0, 1, 2)) {
    stop("sRoad must be 0, 1, or 2")
  }
  encoded <- encode_labels(y)
  ywork <- encoded$work
  labels <- encoded$labels

  n <- nrow(x)
  p <- ncol(x)
  if (n != length(ywork)) {
    stop("x and y have different numbers of observations")
  }
  para$dRoad <- dRoad
  para$sRoad <- sRoad
  para$p <- p

  statistics <- stat(x, ywork)
  mua <- statistics$mua
  mud <- statistics$mud
  Sigma <- statistics$Sigma
  if (dRoad != 0) {
    Sigma <- diag(diag(Sigma))
  }

  selected <- seq_len(p)
  if (sRoad != 0) {
    T_effect <- mud / sqrt(pmax(diag(Sigma), .Machine$double.eps))
    permuted <- sample.int(n)
    statistics_permuted <- stat(x, ywork[permuted])
    T_permuted <- statistics_permuted$mud /
      sqrt(pmax(diag(statistics_permuted$Sigma), .Machine$double.eps))
    threshold <- as.numeric(stats::quantile(abs(T_permuted), 1 - para$alpha))
    selected <- which(abs(T_effect) > threshold)
    if (length(selected) == 0) {
      keep <- max(1, min(p, floor(n / 2)))
      selected <- order(-abs(T_effect))[seq_len(keep)]
    }

    if (sRoad == 2) {
      n0 <- length(selected)
      if (2 * n0 >= p) {
        selected <- seq_len(p)
      } else if (n0 > 0) {
        remaining <- setdiff(seq_len(p), selected)
        work <- abs(Sigma[selected, remaining, drop = FALSE])
        chosen <- integer(n0)
        for (i in seq_len(n0)) {
          index <- which.max(work)
          row <- ((index - 1) %% n0) + 1
          column <- ((index - 1) %/% n0) + 1
          chosen[i] <- remaining[column]
          work[row, ] <- 0
          work[, column] <- 0
        }
        selected <- c(selected, chosen)
      }
    }

    para$sInd <- selected
    para$p <- length(selected)
    x <- x[, selected, drop = FALSE]
    statistics <- stat(x, ywork)
    mua <- statistics$mua
    mud <- statistics$mud
    Sigma <- statistics$Sigma
    if (dRoad != 0) {
      Sigma <- diag(diag(Sigma))
    }
  }

  lamMax <- max(abs(para$gamma * mud)) * (1 - para$epsilon)
  if (!is.finite(lamMax) || lamMax <= 0) {
    lamMax <- .Machine$double.eps
  }
  lamMin <- lamMax * para$epsilon
  lamList <- logspace(log10(lamMax), log10(lamMin), n = para$K)

  path <- roadCore(mud, 1, Sigma, lamList, para)

  test1 <- center_matrix(statistics$x1, mua) %*% path$wPath > 0
  test2 <- center_matrix(statistics$x2, mua) %*% path$wPath < 0
  error <- colMeans(rbind(test1, test2))

  list(
    lamList = lamList,
    wPath = path$wPath,
    num = path$num,
    error = error,
    para = para,
    mua = mua,
    mud = mud,
    Sigma = Sigma,
    labels = labels,
    selected = selected
  )
}
