"""Simulated data for ROAD examples."""

from __future__ import annotations

import numpy as np


def simulate_road_data(p=1000, n=300, s0=10, rho=0.5, rand_seed=1):
    """Generate the two-class example used by the ROAD implementation."""
    rng = np.random.default_rng(rand_seed)
    mu1 = np.zeros(p)
    mu2 = np.zeros(p)
    mu2[:s0] = 1.0
    Sigma = np.full((p, p), rho, dtype=float)
    np.fill_diagonal(Sigma, 1.0)

    y1_train = rng.multivariate_normal(mu1, Sigma, size=n)
    y2_train = rng.multivariate_normal(mu2, Sigma, size=n)
    y1_test = rng.multivariate_normal(mu1, Sigma, size=n)
    y2_test = rng.multivariate_normal(mu2, Sigma, size=n)

    return {
        "x": np.vstack([y1_train, y2_train]),
        "y": np.concatenate([np.zeros(n, dtype=int), np.ones(n, dtype=int)]),
        "xtest": np.vstack([y1_test, y2_test]),
        "ytest": np.concatenate([np.zeros(n, dtype=int), np.ones(n, dtype=int)]),
    }
