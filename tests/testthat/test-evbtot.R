
test_that("EVBTOT returns finite fixed-rank output", {
  d <- simulate_tot_data(24, c(3, 2), c(2, 2), rank = 1, snr = 2, seed = 10)
  st <- make_simulation_start(d, fitted_rank = 1, seed = 11)
  fit <- evbtot(d$X, d$Y, rank = 1, init = st, max_iter = 8, tol = 1e-5, eb_freeze = 0L)
  expect_s3_class(fit, "evbtot_fit")
  expect_equal(dim(coef(fit, type = "matrix")), c(6, 4))
  expect_true(all(is.finite(coef(fit, type = "matrix"))))
  expect_length(component_strengths(fit), 1)
})

test_that("EVBTOT handles missing responses", {
  d <- simulate_tot_data(20, c(2, 2), c(2, 2), rank = 1, snr = 2, seed = 20)
  m <- make_observation_mask(d$Y, 0.2, seed = 21)
  y <- d$Y; y[!m] <- NA_real_
  st <- make_simulation_start(d, 1, seed = 22)
  fit <- short(evbtot(d$X, y, rank = 1, init = st, obs_mask = m, max_iter = 6))
  expect_equal(dim(fit$Y_imputed), dim(y))
  expect_true(all(is.finite(fit$Y_imputed)))
})

test_that("bad inputs give clear errors", {
  d <- simulate_tot_data(20, 4, c(3, 2), rank = 1, snr = 2, seed = 30)
  x_na <- d$X; x_na[1] <- NA
  y_inf <- d$Y; y_inf[1] <- Inf
  expect_error(evbtot(x_na, d$Y, 1), "X has NA")
  expect_error(evbtot(d$X, y_inf, 1), "Inf")
  expect_error(evbtot(d$X, d$Y, 1, obs_mask = array(FALSE, dim(d$Y))), "no entry")
  expect_error(evbtot(d$X, d$Y, 1, obs_mask = rep(TRUE, 3)), "same number of entries")
  expect_error(evbtot(d$X, d$Y, 1, max_iter = 0), "max_iter")
  expect_error(evbtot(d$X, d$Y, 1, tol = -1), "tol")
  expect_error(evbtot(d$X, d$Y, 1, engine = "identity"), "identity_design")
  expect_error(elbo_rank_path(d$X, d$Y, ranks = integer(0)), "ranks")
})
