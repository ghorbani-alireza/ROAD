#' Batch Execution of ROAD
#'
#' Fit, cross-validate, and evaluate ROAD in one call.
#'
#' @param x Numeric matrix of training predictors.
#' @param y Binary training labels.
#' @param xtest Numeric matrix of test predictors.
#' @param ytest Binary test labels.
#' @param droad Integer; \code{0} or \code{1}.
#' @param sroad Integer; \code{0}, \code{1}, or \code{2}.
#' @param para Optional parameter list passed to \code{road}.
#' @return A list with training/test error rates, the selected weights, the
#'   full penalty path, and cross-validation diagnostics.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_road_data(p = 6, n = 25, s0 = 3, rho = 0.3, randSeed = 1)
#' obj <- roadBatch(sim$x, sim$y, sim$xtest, sim$ytest,
#'   para = list(K = 20, iterMax = 50))
#' obj$testError
roadBatch <- function(x, y, xtest, ytest, droad = 0, sroad = 0,
                      para = NULL) {
  fit <- road(x, y, droad, sroad, para)
  fitCV <- roadCV(x, y, fit)
  trainPred <- roadPredict(x, fit, fitCV)
  testPred <- roadPredict(xtest, fit, fitCV)
  labels <- fit$labels
  yTrain <- decode_class(as.logical(as.vector(y) == labels[1]), labels)
  yTest <- decode_class(as.logical(as.vector(ytest) == labels[1]), labels)
  list(
    trainError = mean(trainPred$class != yTrain),
    testError = mean(testPred$class != yTest),
    w = fitCV$w,
    wPath = fit$wPath,
    lamList = fit$lamList,
    num = fitCV$num,
    lamind = fitCV$lamind,
    cvError = fitCV$error[fitCV$lamind],
    allCvError = fitCV$error,
    allTestError = colMeans(
      apply(testPred$classAll, 2, function(col) col != yTest)
    )
  )
}
