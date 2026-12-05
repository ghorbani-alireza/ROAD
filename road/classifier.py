"""Scikit-learn style ROAD classifier."""

from __future__ import annotations

import numpy as np
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.utils import check_random_state
from sklearn.utils.multiclass import check_classification_targets
from sklearn.utils.validation import check_array, check_is_fitted, check_X_y

from .model import road_cv, road_fit


class ROADClassifier(ClassifierMixin, BaseEstimator):
    """Regularized Optimal Affine Discriminant for binary classification.

    This is an independent Python translation of the ROAD algorithm described
    by Fan, Feng, and Tong (2012). The estimator follows the scikit-learn API.
    """

    def __init__(
        self,
        d_road=0,
        s_road=0,
        K=100,
        gamma=10.0,
        epsilon=1e-3,
        alpha=0.0,
        iter_max=100,
        eps_con=1e-2,
        n_folds=5,
        standardize=False,
        random_state=None,
    ):
        self.d_road = d_road
        self.s_road = s_road
        self.K = K
        self.gamma = gamma
        self.epsilon = epsilon
        self.alpha = alpha
        self.iter_max = iter_max
        self.eps_con = eps_con
        self.n_folds = n_folds
        self.standardize = standardize
        self.random_state = random_state

    def fit(self, X, y):
        """Fit the ROAD weight path and choose a penalty by cross-validation."""
        X, y = check_X_y(X, y, dtype=float)
        check_classification_targets(y)
        self.classes_, counts = np.unique(y, return_counts=True)
        if len(self.classes_) != 2 or np.min(counts) < 2:
            raise ValueError(
                "ROAD requires exactly two classes with at least two observations each"
            )
        if self.n_folds < 2:
            raise ValueError("n_folds must be at least 2")

        self.scaler_ = StandardScaler(
            with_mean=self.standardize, with_std=self.standardize
        ).fit(X)
        transformed = self.scaler_.transform(X)

        rng = check_random_state(self.random_state)
        para = {
            "alpha": self.alpha,
            "iterMax": self.iter_max,
            "epsCon": self.eps_con,
            "epsilon": self.epsilon,
            "K": self.K,
            "gamma": self.gamma,
            "nfold": self.n_folds,
        }
        self.fit_ = road_fit(
            transformed, y, self.d_road, self.s_road, para, rng=rng
        )
        self.cv_ = road_cv(
            transformed, y, self.fit_, nfold=self.n_folds, rng=rng
        )
        self.mua_ = self.fit_["mua"]
        self.w_ = self.cv_["w"]
        self.w_path_ = self.fit_["wPath"]
        self.lam_list_ = self.fit_["lamList"]
        self.selected_ = self.fit_["selected"]
        self.para_ = self.fit_["para"]

        scores = self.decision_function(X).reshape(-1, 1)
        self.calibration_scaler_ = StandardScaler().fit(scores)
        scaled = self.calibration_scaler_.transform(scores)
        self.calibrator_ = LogisticRegression(C=1e6, solver="lbfgs", max_iter=1000)
        self.calibrator_.fit(scaled, y)
        return self

    def decision_function(self, X):
        """Return the signed distance from the ROAD separating hyperplane."""
        check_is_fitted(self, "w_")
        X = check_array(X, dtype=float)
        X = self.scaler_.transform(X)
        if self.para_["sRoad"] != 0:
            X = X[:, self.selected_]
        return (X - self.mua_) @ self.w_

    def predict(self, X):
        """Predict the class label for each row."""
        check_is_fitted(self, "classes_")
        scores = self.decision_function(X)
        indices = (scores > 0).astype(int)
        return self.classes_[indices]

    def predict_proba(self, X):
        """Return calibrated class probabilities."""
        check_is_fitted(self, "calibrator_")
        scores = self.decision_function(X).reshape(-1, 1)
        scaled = self.calibration_scaler_.transform(scores)
        return self.calibrator_.predict_proba(scaled)
