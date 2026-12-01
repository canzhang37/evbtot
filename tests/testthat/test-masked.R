rel_diff <- function(a, b) sqrt(sum((a - b)^2) / max(sum(b^2), 1e-300))

masked_data <- function(N, Q_dims, missing, seed) {
  s <- simulate_cp_coefficient(N, Q_dims, rank = 2, seed = seed)
  set.seed(seed + 1)
  Y <- s$B_array + array(rnorm(length(s$B_array), sd = sqrt(mean(s$B_array^2) / 2)), dim(s$B_array))
  mask <- make_observation_mask(Y, missing, seed = seed + 2)
  Y[!mask] <- NA_real_
  list(Y = Y, mask = mask, Y0 = ifelse(mask, Y, 0))
}

test_that("masked updates match fit_masked() of the exploration scripts", {
  path <- file.path("..", "..", "paper", "exploration", "masked_cavi.R")
  skip_if_not(file.exists(path))
  ex <- new.env(parent = environment())
  ex$EB_FREEZE <- 5L; ex$EVB_TOL <- 1e-6
  sys.source(path, envir = ex)
  for (d in list(masked_data(30, c(12, 8), 0.5, 11), masked_data(20, c(6, 5, 4), 0.7, 21))) {
    N <- dim(d$Y)[1L]; Q_dims <- dim(d$Y)[-1L]
    st <- tournament_start(identity_design(N), d$Y, 3, obs_mask = d$mask, seed = 5)
    # the same 40 iterations from the same start
    a <- ex$fit_masked(d$Y0, d$mask, ex$masked_from_warm(st, N, Q_dims), eb_freeze = 5L, max_iter = 40L,
                       tol = 1e-15, trace = TRUE)
    b <- short(evbtot(identity_design(N), d$Y, 3, init = st, obs_mask = d$mask, masked = TRUE, first_stage = 0L,
                      eb_freeze = 5L, max_iter = 40L, tol = 1e-15, track_elbo = TRUE))
    expect_equal(b$engine, "masked")
    expect_lt(rel_diff(b$B_hat, a$B_hat), 1e-12)
    expect_equal(b$sigma2, a$sigma2, tolerance = 1e-12)
    expect_equal(b$obs_elbo, a$obs_elbo, tolerance = 1e-12)
    expect_equal(b$elbo_trace, a$trace, tolerance = 1e-12)
    expect_equal(b$lambda_r, sort(a$lambda, decreasing = TRUE), tolerance = 1e-12)
    # to convergence; fit_masked() tests from eb_freeze + 1 and the
    # package from eb_freeze + 2 (same unless it stops at + 1)
    a <- ex$masked_start_fit(d$Y0, d$mask, st, 3L, max_iter = 3000L)
    b <- evbtot(identity_design(N), d$Y, 3, init = st, obs_mask = d$mask, masked = TRUE, eb_freeze = 5L,
                max_iter = 3000L, tol = 1e-6)
    expect_gt(a$iterations, 6L)
    expect_equal(b$iterations, a$iterations)
    expect_lt(rel_diff(b$B_hat, a$B_hat), 1e-12)
    expect_equal(b$obs_elbo, a$obs_elbo, tolerance = 1e-12)
    expect_equal(observed_decomp_elbo(d$Y, d$mask, b), b$obs_elbo, tolerance = 1e-12)
  }
})

test_that("with complete data the masked updates are those of the identity engine", {
  d <- masked_data(30, c(12, 8), 0, 31)
  st <- tournament_start(identity_design(30), d$Y, 3, seed = 6)
  a <- evbtot(identity_design(30), d$Y, 3, init = st, eb_freeze = 5L, max_iter = 3000L, tol = 1e-6, engine = "identity")
  b <- .evb_masked_cavi(.evb_masked_index(d$Y, array(TRUE, dim(d$Y))), .evb_masked_state(st, 30, c(12, 8)),
                        5L, 3000L, 1e-6)
  expect_equal(b$iterations, a$iterations)
  expect_lt(rel_diff(b$B_hat, a$B_hat), 1e-12)
  expect_equal(b$sigma2, a$sigma2, tolerance = 1e-12)
})

test_that("evbtot_auto uses the masked route with missing entries", {
  d <- masked_data(30, c(20, 12), 0.5, 41)
  fit <- evbtot_auto(identity_design(30), d$Y, rank = 4, seed = 1)
  expect_equal(fit$procedure, "imputation")
  expect_equal(fit$engine, "masked")
  expect_equal(fit$selected_rank, 2L)
  expect_equal(fit$n_pruned, 0L)
  expect_equal(utils::tail(fit$steps$elbo, 1L), fit$obs_elbo)
  expect_equal(observed_decomp_elbo(d$Y, d$mask, fit), fit$obs_elbo, tolerance = 1e-10)
  expect_equal(fit$Y_imputed[d$mask], d$Y[d$mask])
  refill <- evbtot_auto(identity_design(30), d$Y, rank = 4, seed = 1, masked = FALSE)
  expect_equal(refill$engine, "identity")
  expect_error(evbtot_auto(identity_design(30), d$Y, rank = 4, prune = TRUE), "masked")
  expect_error(evbtot(identity_design(30), d$Y0, 2, masked = TRUE), "missing entries")
})
