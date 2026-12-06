#' Predict with a Fitted ROAD Model
#'
#' Classify new observations using a fitted ROAD model and its cross-validated
#' selection.  Positive decision values map to the second class level of the
#' labels seen during fitting.
#'
#' @param xtest Numeric matrix of test predictors.
#' @param fit A fitted model returned by \code{road}.
#' @param fitCV A cross-validated model returned by \code{roadCV}.
#' @return A list with \code{class} (predicted labels for the selected penalty)
#'   and \code{classAll} (predicted labels for every penalty).
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_road_data(p = 6, n = 25, s0 = 3, rho = 0.3, randSeed = 1)
#' fit <- road(sim$x, sim$y, para = list(K = 20, iterMax = 50))
#' cv <- roadCV(sim$x, sim$y, fit, nfold = 3)
#' predict_road(sim$xtest, fit, cv)
roadPredict <- function(xtest, fit, fitCV) {
  xtest <- as.matrix(xtest)
  w <- fitCV$w
  mua <- fit$mua
  wPath <- fit$wPath
  labels <- fit$labels

  if (!is.null(fit$para$sInd)) {
    xtest <- xtest[, fit$para$sInd, drop = FALSE]
  }

  decision <- center_matrix(xtest, mua) %*% w
  decisionAll <- center_matrix(xtest, mua) %*% wPath
  list(
    class = decode_class(as.logical(decision > 0), labels),
    classAll = apply(decisionAll, 2, function(col) {
      decode_class(as.logical(col > 0), labels)
    })
  )
}
