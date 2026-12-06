library(ROAD)

set.seed(1)
sim <- simulate_road_data(p = 6, n = 25, s0 = 3, rho = 0.3, randSeed = 1)
stopifnot(is.matrix(sim$x), ncol(sim$x) == 6, nrow(sim$x) == 50)
stopifnot(all(sim$y %in% c(0, 1)), all(sim$ytest %in% c(0, 1)))

fit <- road(sim$x, sim$y, para = list(K = 20, iterMax = 50))
stopifnot(is.matrix(fit$wPath), ncol(fit$wPath) == 20)
stopifnot(length(fit$mua) == 6, length(fit$mud) == 6)

cv <- roadCV(sim$x, sim$y, fit, nfold = 3)
stopifnot(length(cv$error) == 20, is.finite(cv$error[cv$lamind]))

pred <- roadPredict(sim$xtest, fit, cv)
stopifnot(length(pred$class) == 50, all(pred$class %in% c(0, 1)))
stopifnot(is.matrix(pred$classAll), ncol(pred$classAll) == 20)

obj <- roadBatch(sim$x, sim$y, sim$xtest, sim$ytest,
                 para = list(K = 20, iterMax = 50))
stopifnot(is.finite(obj$trainError), is.finite(obj$testError))
stopifnot(length(obj$w) == 6, is.finite(obj$cvError))

# Labels other than 0/1 are preserved.
labels <- ifelse(sim$y == 0, "control", "case")
fit_lab <- road(sim$x, labels, para = list(K = 20, iterMax = 50))
cv_lab <- roadCV(sim$x, labels, fit_lab, nfold = 3)
pred_lab <- roadPredict(sim$xtest, fit_lab, cv_lab)
stopifnot(all(pred_lab$class %in% c("control", "case")))

# Diagonal and screening variants still run.
fit_d <- road(sim$x, sim$y, dRoad = 1, para = list(K = 10, iterMax = 30))
cv_d <- roadCV(sim$x, sim$y, fit_d, nfold = 3)
stopifnot(length(roadPredict(sim$xtest, fit_d, cv_d)$class) == 50)
fit_s <- road(sim$x, sim$y, sRoad = 1, para = list(K = 10, iterMax = 30))
cv_s <- roadCV(sim$x, sim$y, fit_s, nfold = 3)
stopifnot(length(roadPredict(sim$xtest, fit_s, cv_s)$class) == 50)

# Statistics helper.
s <- stat(sim$x, sim$y)
stopifnot(length(s$mua) == 6, length(s$mud) == 6, all(dim(s$Sigma) == c(6, 6)))
