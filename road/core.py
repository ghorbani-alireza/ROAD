"""Core numerical routines for the ROAD classifier."""

from __future__ import annotations

import numpy as np


def logspace(a, b, n=50):
    """Return ``n`` points spaced evenly on a log10 scale."""
    return 10.0 ** np.linspace(a, b, n)


def soft_threshold(value, penalty):
    """Soft-threshold a scalar or array."""
    return np.sign(value) * np.maximum(np.abs(value) - penalty, 0.0)


def road_stat(x, y):
    """Class means, pooled covariance, and the ROAD contrast statistics."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y)
    if np.min(y) == 0:
        y = y + 1
    x1 = x[y == 1]
    x2 = x[y == 2]
    n1, n2 = len(x1), len(x2)
    if n1 < 2 or n2 < 2:
        raise ValueError("each class needs at least two observations")
    mu1 = x1.mean(axis=0)
    mu2 = x2.mean(axis=0)
    mua = (mu2 + mu1) / 2.0
    mud = (mu2 - mu1) / 2.0
    sigma = (n1 * np.cov(x1, rowvar=False) + n2 * np.cov(x2, rowvar=False)) / (
        n1 + n2
    )
    sigma = np.atleast_2d(sigma)
    return {
        "x1": x1,
        "x2": x2,
        "n1": n1,
        "n2": n2,
        "mu1": mu1,
        "mu2": mu2,
        "mua": mua,
        "mud": mud,
        "Sigma": sigma,
    }


def crossvalind(n, kfold, rng=None):
    """Balanced fold labels in the style of the original ``crossvalind``."""
    rng = np.random.default_rng() if rng is None else rng
    remainder = n % kfold
    parts = []
    if remainder:
        parts.append(rng.permutation(np.arange(1, kfold + 1))[:remainder])
    for _ in range(n // kfold):
        parts.append(rng.permutation(np.arange(1, kfold + 1)))
    if not parts:
        return np.empty(0, dtype=int)
    labels = np.concatenate(parts)
    rng.shuffle(labels)
    return labels


def road_core(A, b, Sigma, lam_list, para):
    """Coordinate-descent solver for the ROAD weight path.

    Minimize ``0.5 * w' (Sigma + gamma A A') w - b * gamma A' w + lambda |w|_1``
    along a decreasing penalty path.
    """
    A = np.asarray(A, dtype=float).ravel()
    Sigma = np.asarray(Sigma, dtype=float)
    p = len(A)
    gamma = float(para["gamma"])
    iter_max = int(para.get("iterMax", 100))
    eps_con = float(para.get("epsCon", 1e-2))
    K = len(lam_list)

    A1 = gamma * A
    cons = A1**2 / gamma + np.diag(Sigma)
    cons[cons <= 0] = 1.0

    w_path = np.zeros((p, K))
    w0 = np.zeros(p)
    num = np.zeros(K, dtype=int)

    for i, lam in enumerate(lam_list):
        w_last = w0.copy()
        for j in range(p):
            row = Sigma[:, j] + gamma * A[j] * A
            u_hat = A1[j] * b - row @ w0 + cons[j] * w0[j]
            w0[j] = soft_threshold(u_hat, lam) / cons[j]
        error = np.abs(w0 - w_last).sum()

        while error > eps_con:
            active = np.flatnonzero(w0)
            iter_ind = 1
            while error > eps_con and iter_ind < iter_max:
                iter_ind += 1
                w_last = w0.copy()
                for j in active:
                    row = Sigma[:, j] + gamma * A[j] * A
                    u_hat = A1[j] * b - row @ w0 + cons[j] * w0[j]
                    w0[j] = soft_threshold(u_hat, lam) / cons[j]
                error = np.abs(w0 - w_last).sum()

            w_last = w0.copy()
            for j in range(p):
                row = Sigma[:, j] + gamma * A[j] * A
                u_hat = A1[j] * b - row @ w0 + cons[j] * w0[j]
                w0[j] = soft_threshold(u_hat, lam) / cons[j]
            error = np.abs(w0 - w_last).sum()

        w_path[:, i] = w0
        num[i] = int(np.count_nonzero(w0))

    return {"wPath": w_path, "num": num}
