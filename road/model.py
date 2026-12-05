"""Fitting, cross-validation, and prediction for ROAD."""

from __future__ import annotations

import numpy as np

from .core import crossvalind, logspace, road_core, road_stat


DEFAULT_PARA = {
    "alpha": 0.0,
    "iterMax": 100,
    "epsCon": 1e-2,
    "epsilon": 1e-3,
    "K": 100,
    "gamma": 10.0,
}


def _merge_para(para):
    merged = dict(DEFAULT_PARA)
    if para:
        merged.update(para)
    return merged


def _screen_features(x, y, Sigma, mud, para, s_road, rng):
    alpha = float(para.get("alpha", 0.0))
    p = x.shape[1]
    n = x.shape[0]
    Te = mud / np.sqrt(np.maximum(np.diag(Sigma), 1e-12))
    permuted = road_stat(x, rng.permutation(y))
    Tper = permuted["mud"] / np.sqrt(np.maximum(np.diag(permuted["Sigma"]), 1e-12))
    threshold = np.quantile(np.abs(Tper), 1 - alpha)
    selected = np.flatnonzero(np.abs(Te) > threshold)
    if len(selected) == 0:
        selected = np.argsort(-np.abs(Te))[: max(1, min(p, n // 2))]

    if s_road == 2:
        n0 = len(selected)
        if 2 * n0 >= p:
            return np.arange(p)
        remaining = np.setdiff1d(np.arange(p), selected)
        scores = np.abs(Sigma[np.ix_(selected, remaining)])
        chosen = []
        available_rows = np.ones(n0, dtype=bool)
        available_cols = np.ones(len(remaining), dtype=bool)
        work = scores.copy()
        for _ in range(n0):
            flat = work.flatten(order="F")
            ind = int(np.argmax(flat))
            row, col = np.unravel_index(ind, work.shape, order="F")
            chosen.append(remaining[col])
            work[row, :] = 0
            work[:, col] = 0
        selected = np.concatenate([selected, np.asarray(chosen, dtype=int)])
    return selected


def road_fit(x, y, d_road=0, s_road=0, para=None, rng=None):
    """Fit a ROAD model and return the weight path."""
    rng = np.random.default_rng() if rng is None else rng
    x = np.asarray(x, dtype=float)
    y_original = np.asarray(y)
    labels = np.sort(np.unique(y_original))
    if len(labels) != 2:
        raise ValueError("y must contain exactly two classes")
    y_work = np.where(y_original == labels[0], 1, 2)

    params = _merge_para(para)
    params["dRoad"] = d_road
    params["sRoad"] = s_road
    n, p = x.shape
    params["p"] = p

    stats = road_stat(x, y_work)
    Sigma = stats["Sigma"]
    mua = stats["mua"]
    mud = stats["mud"]

    if d_road != 0:
        Sigma = np.diag(np.diag(Sigma))

    selected = np.arange(p)
    if s_road != 0:
        selected = _screen_features(x, y_work, Sigma, mud, params, s_road, rng)
        params["sInd"] = selected
        params["p"] = len(selected)
        x = x[:, selected]
        stats = road_stat(x, y_work)
        Sigma = stats["Sigma"]
        mua = stats["mua"]
        mud = stats["mud"]
        if d_road != 0:
            Sigma = np.diag(np.diag(Sigma))

    lam_max = float(np.max(np.abs(params["gamma"] * mud))) * (
        1 - params["epsilon"]
    )
    if lam_max <= 0:
        lam_max = np.finfo(float).eps
    lam_min = lam_max * params["epsilon"]
    lam_list = logspace(
        np.log10(lam_max), np.log10(lam_min), n=int(params["K"])
    )

    core = road_core(mud, 1.0, Sigma, lam_list, params)
    w_path = core["wPath"]
    num = core["num"]

    test1 = (stats["x1"] - mua) @ w_path > 0
    test2 = (stats["x2"] - mua) @ w_path < 0
    error = np.vstack([test1, test2]).mean(axis=0)

    return {
        "lamList": lam_list,
        "wPath": w_path,
        "num": num,
        "error": error,
        "para": params,
        "mua": mua,
        "mud": mud,
        "Sigma": Sigma,
        "labels": labels,
        "selected": selected,
    }


def road_cv(x, y, fit, nfold=5, tracking=0, rng=None):
    """Stratified cross-validation for a fitted ROAD weight path."""
    rng = np.random.default_rng() if rng is None else rng
    para = dict(fit["para"])
    nfold = int(para.get("nfold", nfold))
    K = int(para["K"])
    d_road = para["dRoad"]

    x = np.asarray(x, dtype=float)
    y_original = np.asarray(y)
    labels = fit["labels"]
    y_work = np.where(y_original == labels[0], 1, 2)
    if para["sRoad"] != 0:
        x = x[:, fit["selected"]]

    n, p = x.shape
    x1 = x[y_work == 1]
    x2 = x[y_work == 2]
    n1, n2 = len(x1), len(x2)

    indices1 = crossvalind(n1, nfold, rng)
    indices2 = crossvalind(n2, nfold, rng)
    error_mat = np.zeros((nfold, K))

    for i in range(1, nfold + 1):
        test1 = indices1 == i
        test2 = indices2 == i
        train1 = ~test1
        train2 = ~test2
        x1_train, x2_train = x1[train1], x2[train2]
        x1_test, x2_test = x1[test1], x2[test2]
        n1_train, n2_train = len(x1_train), len(x2_train)
        n1_test, n2_test = len(x1_test), len(x2_test)
        if n1_train < 2 or n2_train < 2:
            continue

        mu1 = x1_train.mean(axis=0)
        mu2 = x2_train.mean(axis=0)
        mua = (mu2 + mu1) / 2
        mud = (mu2 - mu1) / 2
        Sigma = (
            n1_train * np.cov(x1_train, rowvar=False)
            + n2_train * np.cov(x2_train, rowvar=False)
        ) / (n1_train + n2_train)
        Sigma = np.atleast_2d(Sigma)
        if d_road != 0:
            Sigma = np.diag(np.diag(Sigma))

        core = road_core(mud, 1.0, Sigma, fit["lamList"], para)
        w_path = core["wPath"]

        dist1 = (x1_test - mua) @ w_path
        dist2 = -(x2_test - mua) @ w_path
        w_norm = np.sqrt(np.sum(w_path**2, axis=0))
        w_norm[w_norm <= 0] = 1.0
        dist1 = dist1 / w_norm
        dist2 = dist2 / w_norm

        error_mat[i - 1, :] = (dist1 > 0).sum(axis=0) + (dist2 > 0).sum(axis=0)

    error = error_mat.sum(axis=0) / n
    lam_ind = int(np.max(np.flatnonzero(error == np.min(error))))
    w = fit["wPath"][:, lam_ind]
    return {
        "error": error,
        "lamind": lam_ind,
        "w": w,
        "num": int(np.count_nonzero(w)),
    }


def road_predict(xtest, fit, fit_cv):
    """Predict class labels for new observations."""
    xtest = np.asarray(xtest, dtype=float)
    if fit["para"]["sRoad"] != 0:
        xtest = xtest[:, fit["selected"]]
    w = fit_cv["w"]
    centered = xtest - fit["mua"]
    return {
        "class": (centered @ w > 0).astype(int),
        "classAll": (centered @ fit["wPath"] > 0).astype(int),
    }


def road_batch(x, y, xtest, ytest, d_road=0, s_road=0, para=None, rng=None):
    """Fit, cross-validate, and evaluate ROAD in one call."""
    fit = road_fit(x, y, d_road, s_road, para, rng=rng)
    fit_cv = road_cv(x, y, fit, rng=rng)
    train_pred = road_predict(x, fit, fit_cv)
    test_pred = road_predict(xtest, fit, fit_cv)
    labels = fit["labels"]
    y_train = np.where(np.asarray(y) == labels[0], 0, 1)
    y_test = np.where(np.asarray(ytest) == labels[0], 0, 1)
    return {
        "trainError": float(np.mean(train_pred["class"] != y_train)),
        "testError": float(np.mean(test_pred["class"] != y_test)),
        "w": fit_cv["w"],
        "wPath": fit["wPath"],
        "lamList": fit["lamList"],
        "num": fit_cv["num"],
        "lamind": fit_cv["lamind"],
        "cvError": float(fit_cv["error"][fit_cv["lamind"]]),
        "allCvError": fit_cv["error"],
        "allTestError": test_pred["classAll"].mean(axis=0),
    }
