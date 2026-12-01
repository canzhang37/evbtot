# evbtot

`evbtot` fits low-rank (CP) models to multiway arrays (tensors). It can

- fill in the missing entries of an array (imputation),
- find the components of an array (factorization), and
- predict one array from another (tensor-on-tensor regression).

You do not need to know the rank or tune a penalty. Choose a working rank larger than the number of components you
expect: the method shrinks the components that the data do not support and removes them. The method is empirical
variational Bayes for tensor-on-tensor regression (EVBTOT), described in the article under [Citation](#citation).

## Installation

```r
install.packages("remotes")
remotes::install_github("canzhang37/evbtot")
```

## Example: filling in missing entries

A 50 x 20 x 15 array with two true components plus noise, with 20% of its entries missing:

```r
library(evbtot)

truth <- simulate_cp_coefficient(50, c(20, 15), rank = 2, seed = 1)
signal <- array(truth$B, dim = c(50, 20, 15))
signal <- signal / sd(signal)
set.seed(2)
Y_full <- signal + array(rnorm(length(signal)), dim = dim(signal))
observed <- make_observation_mask(Y_full, 0.2, seed = 3)   # TRUE where observed
Y <- Y_full
Y[!observed] <- NA

fit <- evbtot_auto(identity_design(50), Y, rank = 6, seed = 4)
fit$selected_rank
#> [1] 2
Y_hat <- fit$Y_imputed   # Y with its missing entries filled in
```

`identity_design(50)` says that this is a single array, not a regression. Starting from 6 components, the fit kept 2,
the true number.

Since the signal is known here, we can measure the relative squared error (RSE) of the filled-in values. Least squares
at the same rank (ALS-EM) uses the 4 extra components to fit noise:

```r
rse <- function(Y_hat) sum((Y_hat - signal)[!observed]^2) / sum(signal[!observed]^2)
rse(fit$Y_imputed)
#> [1] 0.01596496
fit_als <- als_em(identity_design(50), Y, rank = 6, seed = 4)
rse(fit_als$Y_imputed)
#> [1] 0.08545782
```

## Example: tensor-on-tensor regression

Predicting a 3 x 3 response array from a 4 x 4 predictor array, with 100 training and 20 test samples:

```r
d <- simulate_tot_data(120, c(4, 4), c(3, 3), rank = 2, snr = 1, seed = 5)
train <- 1:100

fit <- evbtot_auto(d$X[train, , ], d$Y[train, , ], rank = 6, seed = 6)
fit$selected_rank
#> [1] 2
Y_pred <- predict(fit, d$X[-train, , ])   # 20 x 3 x 3 predictions
B <- coef(fit)                            # 4 x 4 x 3 x 3 coefficient array
```

Both examples run in a few seconds.

## Using your own data

- Put the samples along the first mode of `X` and `Y`. For a single array, use `X = identity_design(n)`, where `n`
  is the size of its first mode.
- Write the missing entries of `Y` as `NA`. `X` cannot have missing entries: fill them in first.
- Center and scale the data, for example each variable by its mean and standard deviation over the training samples.
  `demo("regression_workflow", package = "evbtot")` does this, fills in missing predictors, and returns predictions
  on the original scale.
- Choose `rank` larger than the number of components you expect. A larger working rank costs computing time, not
  accuracy.

What a fit contains:

| | |
| --- | --- |
| `fit$selected_rank` | Number of components kept (`evbtot_auto()` only) |
| `fit$Y_imputed` | `Y` with its missing entries filled in |
| `predict(fit, X_new)` | Predictions for new samples |
| `coef(fit)` | The coefficient array |
| `fit$lambda_r` | Amplitude of each component |
| `fit$sigma2` | Noise variance |
| `fit$candidates` | Every fit of the rank search, with its ELBO (`evbtot_auto()` only) |

## Fixed rank and settings

`evbtot(X, Y, rank = 4)` fits at a fixed working rank and keeps all components; the ones the data do not support
are shrunk, often to zero. `evbtot()` and `evbtot_auto()` use the settings of the article: at most 5,000 iterations,
a tolerance of 1e-6, and, for an array with missing entries, updates on the observed entries only. To change them,
see `?evbtot_control`.

The package also has the comparison methods of the article: tensor least squares (`tot_ls()`), rank-constrained
ridge regression (`tot_ridge()`), CP-ALS (`cp_als()`), and ALS-EM (`als_em()`, `cp_als_em()`). They need the rank.

## Help

`?evbtot`, `?evbtot_auto`, `?evbtot_control` and `?"evbtot-package"`; all help pages are in
[`evbtot-manual.pdf`](evbtot-manual.pdf). Please report problems and questions as
[GitHub issues](https://github.com/canzhang37/evbtot/issues).

The folders [`code/`](code), [`data/`](data) and [`results/`](results) hold the scripts, the application data and
the result files of the article. [`code/README.md`](code/README.md) explains how to reproduce it.

## Citation

Zhang, C. and Lock, E. F. *Empirical Variational Bayes for Tensor Regression, Factorization, and Imputation*.
Manuscript. In R: `citation("evbtot")`.
