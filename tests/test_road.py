"""Smoke tests for the standalone ROAD package."""

import numpy as np

from road import ROADClassifier, simulate_road_data


def test_road_fits_and_predicts():
    data = simulate_road_data(p=6, n=30, s0=3, rho=0.3, rand_seed=2)
    model = ROADClassifier(K=20, iter_max=50, random_state=1)
    model.fit(data["x"], data["y"])
    assert model.predict(data["xtest"]).shape == (60,)
    assert model.predict_proba(data["xtest"]).shape == (60, 2)
