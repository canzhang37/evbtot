
test_that("TOT comparators return finite coefficients", {
  d <- simulate_tot_data(24, c(3, 2), c(2, 2), rank = 1, snr = 2, seed = 30)
  st <- make_simulation_start(d, 1, seed = 31)
  ls <- tot_ls(d$X, d$Y, 1, init = st, max_iter = 8)
  rg <- tot_ridge(d$X, d$Y, 1, lambda = 0.1, init = st, max_iter = 8)
  expect_s3_class(ls, "tot_fit")
  expect_s3_class(rg, "tot_fit")
  expect_true(all(is.finite(ls$B_hat)))
  expect_true(all(is.finite(rg$B_hat)))
})

test_that("CP-ALS and ALS-EM run on tiny data", {
  z <- simulate_cp_coefficient(c(4), c(3, 2), rank = 1, seed = 40)
  Y <- z$B_array
  cp <- cp_als(Y, rank = 1, max_iter = 6, seed = 41)
  expect_s3_class(cp, "cp_als_fit")
  d <- simulate_tot_data(18, c(2, 2), c(2, 2), rank = 1, snr = 2, seed = 42)
  m <- make_observation_mask(d$Y, 0.15, seed = 43)
  y <- d$Y; y[!m] <- NA_real_
  st <- make_simulation_start(d, 1, seed = 44)
  em <- als_em(d$X, y, 1, obs_mask = m, init = st, max_em = 2, max_iter = 5)
  expect_s3_class(em, "als_em_fit")
  expect_true(all(is.finite(em$Y_imputed)))
})

test_that("cp_als_em keeps observed entries and fills the missing ones", {
  z <- simulate_cp_coefficient(12, c(4, 3), rank = 2, seed = 50)
  Y <- z$B_array + 0.05 * array(stats::rnorm(length(z$B_array)), dim(z$B_array))
  m <- make_observation_mask(Y, 0.2, seed = 51)
  Ym <- Y; Ym[!m] <- NA_real_
  st <- tournament_start(identity_design(12), Ym, 2, obs_mask = m, seed = 52)
  F <- c(lapply(st$U_mu, function(z) do.call(cbind, z)), lapply(st$V_mu, function(z) do.call(cbind, z)))
  fit <- cp_als_em(Ym, 2, obs_mask = m, init = list(U = F[1L], V = F[-1L]), max_em = 30)
  expect_s3_class(fit, "als_em_fit")
  expect_equal(fit$Y_imputed[m], Y[m])
  expect_true(all(is.finite(fit$Y_imputed)))
  expect_equal(nrow(fit$trace), fit$em_iterations + 1L)
})

test_that("tot_ls says why every start failed", {
  d <- simulate_tot_data(20, 3, 2, rank = 1, snr = 2, seed = 3)
  expect_error(tot_ls(d$X, d$Y), "All TOT-LS starts failed: .*rank")
})
