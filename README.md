# ROAD: Regularized Optimal Affine Discriminant

**ROAD** implements the Regularized Optimal Affine Discriminant for
high-dimensional binary classification. This repository provides independent
**R** and **Python** implementations.

> This is a recreation of the method introduced by Fan, Feng, and Tong based on
> the algorithm. It is not the authors' original MATLAB code and is not
> affiliated with the original authors.

**Reference:** Fan, J., Feng, Y., & Tong, X. (2012). *A ROAD to Classification
in High Dimensional Space*. Journal of the Royal Statistical Society: Series B.
<https://doi.org/10.1111/j.1467-9868.2012.01029.x>

## Install

### R

```r
install.packages("devtools")
devtools::install_github("ghorbani-alireza/ROAD")
```

### Python

```bash
pip install "git+https://github.com/ghorbani-alireza/ROAD.git"
```

With `uv`:

```bash
uv add "road-classifier @ git+https://github.com/ghorbani-alireza/ROAD.git"
```

## R usage

```r
library(ROAD)

sim_data <- simulate_road_data(p = 100, n = 100, s0 = 5, rho = 0.3, randSeed = 1)
fit <- road(sim_data$x, sim_data$y)
fit_cv <- roadCV(sim_data$x, sim_data$y, fit)
pred <- roadPredict(sim_data$xtest, fit, fit_cv)
mean(pred$class != sim_data$ytest)
```

## Python usage

```python
from road import ROADClassifier, simulate_road_data

data = simulate_road_data(p=20, n=100, s0=4, rho=0.3, rand_seed=1)
model = ROADClassifier(K=50, random_state=1)
model.fit(data["x"], data["y"])
print(model.predict(data["xtest"][:5]))
print(model.predict_proba(data["xtest"][:5]))
```

The Python package also exposes low-level functions that mirror the R API:
`road_fit`, `road_cv`, `road_predict`, `road_batch`, `road_core`,
`road_stat`, `crossvalind`, `logspace`, and `simulate_road_data`.

## Repository layout

- `R/`, `man/`, `DESCRIPTION`, `NAMESPACE`: R package.
- `road/`: Python package.
- `pyproject.toml`: Python packaging configuration.

## License

MIT. The method and its published algorithm are credited to Fan, Feng, and
Tong (2012).
