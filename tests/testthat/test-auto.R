
small_factorization <- function(missing = 0, seed = 2) {
  s <- simulate_cp_coefficient(30, c(20, 12), rank = 2, seed = seed)
  set.seed(seed + 1)
  Y <- s$B_array + array(rnorm(length(s$B_array), sd = sqrt(mean(s$B_array^2) / 2)), dim(s$B_array))
  if (missing > 0) Y[!make_observation_mask(Y, missing, seed = seed + 2)] <- NA_real_
  list(Y = Y, S = s$B_array)
}

test_that("evbtot_auto reduces an overspecified regression to the true rank", {
  d <- simulate_tot_data(150, 8, c(6, 5), rank = 2, snr = 2, seed = 1)
  fit <- evbtot_auto(d$X, d$Y, rank = 4, seed = 1)
  expect_s3_class(fit, "evbtot_auto")
  expect_s3_class(fit, "evbtot_fit")
  expect_equal(fit$procedure, "regression")
  expect_equal(fit$selected_rank, 2L)
  expect_length(fit$lambda_r, 2L)
  expect_equal(dim(predict(fit, d$X)), dim(d$Y))
  expect_error(evbtot_auto(d$X, d$Y, rank = 3, prune = TRUE), "identity design")
})

test_that("regression with missing responses is scored by the observed-data ELBO", {
  d <- simulate_tot_data(60, c(4, 3), c(3, 2), rank = 2, snr = 1, seed = 5)
  f <- evbtot(d$X, d$Y, 3, seed = 6, max_iter = 300, tol = 1e-8)
  Xm <- matrix(as.vector(d$X), nrow = 60); Ym <- matrix(as.vector(d$Y), nrow = 60)
  st <- .evb_subset_state(f, 1:3)
  # with every entry observed the two bounds agree
  expect_equal(.evb_state_elbo_obs(Xm, Ym, matrix(TRUE, 60, 6), st, c(4, 3), c(3, 2)),
               .evb_state_elbo(Xm, Ym, st, c(4, 3), c(3, 2)), tolerance = 1e-10)
  Y <- d$Y; Y[!make_observation_mask(Y, 0.3, seed = 8)] <- NA_real_
  a <- evbtot_auto(d$X, Y, rank = 4, seed = 9)
  expect_false(a$null_model)
  expect_equal(a$selected_rank, 2L)
})

test_that("evbtot_auto records every fit of the search", {
  f <- small_factorization(missing = 0.5)
  a <- evbtot_auto(identity_design(30), f$Y, rank = 4, seed = 1, search_tol = 1e-3)
  cand <- a$candidates
  expect_named(cand, c("step", "live", "elbo", "iterations", "converged", "sec", "accepted"))
  expect_equal(a$score_type, "observed")
  # the accepted fits are the steps
  expect_equal(cand$step[cand$accepted], a$steps$step[a$steps$step != "null"])
  expect_equal(cand$elbo[cand$accepted], a$steps$elbo[a$steps$step != "null"])
  expect_true(all(cand$iterations > 0L) && all(cand$sec >= 0))
  expect_equal(utils::tail(cand$step, 1L), "refit")
  d <- simulate_tot_data(80, 5, c(4, 3), rank = 1, snr = 2, seed = 3)
  expect_equal(evbtot_auto(d$X, d$Y, rank = 3, seed = 2)$score_type, "complete")
})

test_that("evbtot_auto works for factorization and imputation", {
  f <- small_factorization()
  fit <- evbtot_auto(identity_design(30), f$Y, rank = 4, seed = 1)
  expect_equal(fit$procedure, "factorization")
  expect_equal(fit$selected_rank, 2L)
  g <- small_factorization(missing = 0.5)
  fit <- evbtot_auto(identity_design(30), g$Y, rank = 4, seed = 1)
  expect_equal(fit$procedure, "imputation")
  expect_equal(fit$selected_rank, 2L)
  expect_true(all(is.finite(fit$B_hat)))
})

test_that("evbtot_auto returns the model without components for pure noise", {
  d <- simulate_tot_data(80, 5, c(4, 3), rank = 1, snr = 1e-6, seed = 5)
  fit <- evbtot_auto(d$X, d$Y, rank = 3, seed = 1)
  expect_equal(fit$selected_rank, 0L)
  expect_true(all(fit$B_hat == 0))
  expect_equal(dim(predict(fit, d$X)), dim(d$Y))
  # no live component: empty model even without null_check
  off <- suppressWarnings(evbtot_auto(d$X, d$Y, rank = 3, seed = 1, delete = FALSE, null_check = FALSE))
  expect_equal(off$selected_rank, 0L)
  expect_true(off$null_model)
})

test_that("pruning in the identity engine stops at one live component and is off by default", {
  f <- small_factorization()
  st <- tournament_start(identity_design(30), f$Y, rank = 4, seed = 3)
  a <- evbtot(identity_design(30), f$Y, 4, init = st, eb_freeze = 5, max_iter = 60, tol = 1e-6, engine = "identity")
  b <- evbtot_fast(identity_design(30), f$Y, 4, init = st, eb_freeze = 5, max_iter = 60, tol = 1e-6, engine = "identity")
  expect_equal(a$B_hat, b$B_hat)
  expect_equal(b$n_pruned, 0L)
  p <- evbtot_fast(identity_design(30), f$Y, 4, init = st, eb_freeze = 5, max_iter = 60, tol = 1e-6,
                   engine = "identity", prune_gamma = 1e9)
  expect_gte(p$n_pruned, 1L)
  expect_equal(sum(p$lambda_r > 1e-6 * max(p$lambda_r)), 1L)
})

test_that("evbtot_auto warns when it keeps every component of the working rank", {
  f <- small_factorization()
  expect_warning(fit <- evbtot_auto(identity_design(30), f$Y, rank = 2, seed = 1), "larger rank")
  expect_equal(fit$selected_rank, fit$working_rank)
  expect_output(print(fit), "every component was kept")
  expect_no_warning(evbtot_auto(identity_design(30), f$Y, rank = 4, seed = 1))
})

test_that("the gain screen reaches the same fit as try-every deletion in every route", {
  d <- simulate_tot_data(150, 8, c(6, 5), rank = 2, snr = 2, seed = 1)
  f <- small_factorization()
  g <- small_factorization(missing = 0.5)
  runs <- list(regression = list(d$X, d$Y), factorization = list(identity_design(30), f$Y),
               imputation = list(identity_design(30), g$Y), refilling = list(identity_design(30), g$Y, FALSE))
  screened <- 0L
  for (nm in names(runs)) {
    a <- runs[[nm]]
    masked <- if (length(a) == 3L) a[[3L]] else NULL
    on <- suppressWarnings(evbtot_auto(a[[1L]], a[[2L]], rank = 4, seed = 1, masked = masked))
    off <- suppressWarnings(evbtot_auto(a[[1L]], a[[2L]], rank = 4, seed = 1, masked = masked, screen = FALSE))
    expect_equal(on$selected_rank, off$selected_rank, info = nm)
    expect_equal(on$B_hat, off$B_hat, tolerance = 1e-4, info = nm)
    expect_equal(off$n_screened, 0L, info = nm)
    screened <- screened + on$n_screened
  }
  expect_gte(screened, 1L)
})
