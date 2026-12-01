rel_diff <- function(a, b) sqrt(sum((a - b)^2) / max(sum(b^2), 1e-300))

test_that("tournament_start reproduces the seeded default start", {
  d <- simulate_tot_data(40, c(4, 3), c(3, 2), rank = 2, snr = 2, seed = 1)
  a <- evbtot(d$X, d$Y, 3, seed = 5, max_iter = 20, tol = 1e-5, eb_freeze = 0L)
  st <- tournament_start(d$X, d$Y, 3, seed = 5)
  b <- evbtot(d$X, d$Y, 3, init = st, max_iter = 20, tol = 1e-5, eb_freeze = 0L)
  expect_equal(a$initialization, "tournament")
  expect_lt(rel_diff(b$B_hat, a$B_hat), 1e-10)
})

test_that("fast engines match the reference engine", {
  d1 <- simulate_tot_data(40, 8, c(3, 2), rank = 2, snr = 2, seed = 2)
  d2 <- simulate_tot_data(40, c(4, 3), c(3, 2), rank = 2, snr = 2, seed = 3)
  m2 <- make_observation_mask(d2$Y, 0.2, seed = 4)
  y2 <- d2$Y; y2[!m2] <- NA_real_
  z <- simulate_cp_coefficient(30, c(5, 4), rank = 2, seed = 5)
  Y <- z$B_array + 0.05 * array(stats::rnorm(length(z$B_array)), dim(z$B_array))
  m <- make_observation_mask(Y, 0.3, seed = 6)
  Ym <- Y; Ym[!m] <- NA_real_
  cases <- list(
    list(d1$X, d1$Y, NULL, "k1"),
    list(d2$X, y2, m2, "general"),
    list(identity_design(30), Ym, m, "identity")
  )
  for (cs in cases) {
    a <- short(evbtot(cs[[1]], cs[[2]], 3, obs_mask = cs[[3]], seed = 7,
                      eb_freeze = 2L, max_iter = 25, track_elbo = TRUE, masked = FALSE))
    b <- short(evbtot(cs[[1]], cs[[2]], 3, obs_mask = cs[[3]], seed = 7,
                      eb_freeze = 2L, max_iter = 25, track_elbo = TRUE, engine = "auto", masked = FALSE))
    expect_equal(b$engine, cs[[4]])
    expect_equal(a$iterations, b$iterations)
    expect_lt(rel_diff(b$B_hat, a$B_hat), 1e-8)
  }
})

test_that("observed ELBO equals the trace ELBO without missing entries", {
  z <- simulate_cp_coefficient(25, c(5, 4), rank = 2, seed = 8)
  Y <- z$B_array + 0.05 * array(stats::rnorm(length(z$B_array)), dim(z$B_array))
  f <- evbtot(identity_design(25), Y, 2, seed = 1, track_elbo = TRUE, max_iter = 30)
  expect_equal(observed_decomp_elbo(Y, NULL, f), utils::tail(f$elbo_trace, 1), tolerance = 1e-8)
})

test_that("elbo_rank_path records every rank and start", {
  z <- simulate_cp_coefficient(25, c(5, 4), rank = 2, seed = 9)
  Y <- z$B_array + 0.05 * array(stats::rnorm(length(z$B_array)), dim(z$B_array))
  p <- elbo_rank_path(identity_design(25), Y, ranks = 1:3, n_starts = 2, max_iter = 20)
  expect_equal(nrow(p$path), 6L)
  expect_equal(sum(p$path$best_in_rank), 3L)
  expect_length(p$fits, 3L)
})

test_that("a warm start from a fit continues its imputation in every engine", {
  set.seed(31)
  z <- simulate_cp_coefficient(30, c(6, 5), rank = 2, seed = 31)
  Y <- z$B_array + 0.05 * array(stats::rnorm(length(z$B_array)), dim(z$B_array))
  m <- array(stats::runif(length(Y)) > 0.4, dim(Y))
  Ym <- Y; Ym[!m] <- NA_real_
  d <- simulate_tot_data(40, c(4, 3), c(5, 4), rank = 2, snr = 3, seed = 32)
  md <- array(stats::runif(length(d$Y)) > 0.3, dim(d$Y))
  yd <- d$Y; yd[!md] <- NA_real_
  for (cs in list(list(identity_design(30), Ym, m), list(d$X, yd, md))) {
    f <- evbtot(cs[[1]], cs[[2]], 2, obs_mask = cs[[3]], seed = 5, eb_freeze = 2L, max_iter = 400, tol = 1e-10,
                masked = FALSE)
    a <- short(evbtot(cs[[1]], cs[[2]], 2, init = f, obs_mask = cs[[3]], max_iter = 3, eb_freeze = 0L, masked = FALSE))
    b <- short(evbtot(cs[[1]], cs[[2]], 2, init = f, obs_mask = cs[[3]], max_iter = 3, engine = "auto",
                      eb_freeze = 0L, masked = FALSE))
    expect_lt(rel_diff(b$B_hat, a$B_hat), 1e-8)
    expect_lt(rel_diff(a$B_hat, f$B_hat), 1e-6)
    cold <- f[setdiff(names(f), "B_hat")]
    expect_gt(rel_diff(short(evbtot(cs[[1]], cs[[2]], 2, init = cold, obs_mask = cs[[3]], max_iter = 1,
                                     eb_freeze = 0L, masked = FALSE))$B_hat,
                       f$B_hat), 1e-4)
  }
})
test_that("the regression rank path scores only the observed responses", {
  d <- simulate_tot_data(40, c(3, 2), c(3, 2), rank = 1, snr = 2, seed = 11)
  mask <- make_observation_mask(d$Y, 0.3, seed = 12)
  Y <- d$Y; Y[!mask] <- NA_real_
  a <- elbo_rank_path(d$X, Y, ranks = 1:2, n_starts = 1, max_iter = 500, eb_freeze = 5)
  hidden <- d$Y; hidden[!mask] <- 999
  b <- elbo_rank_path(d$X, hidden, ranks = 1:2, n_starts = 1, obs_mask = mask,
                      max_iter = 500, eb_freeze = 5)
  expect_true(all(a$path$score_type == "observed"))
  expect_equal(a$path$elbo, b$path$elbo)
  Ym <- matrix(ifelse(mask, d$Y, 0), nrow = 40)
  for (r in 1:2) {
    f <- a$fits[[as.character(r)]]
    expected <- .evb_state_elbo_obs(matrix(d$X, 40), Ym, matrix(mask, 40),
      .evb_subset_state(f, seq_len(f$rank)), f$P_dims, f$Q_dims)
    expect_equal(a$path$elbo[r], expected)
  }
})
