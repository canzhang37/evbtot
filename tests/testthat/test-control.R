test_that("settings given by name and through control give the same fit", {
  d <- simulate_tot_data(40, c(4, 3), 5, rank = 2, snr = 2, seed = 1)
  a <- evbtot(d$X, d$Y, 3, seed = 2, max_iter = 500, tol = 1e-6, eb_freeze = 5, engine = "auto")
  b <- evbtot(d$X, d$Y, 3, seed = 2,
              control = evbtot_control(max_iter = 500, tol = 1e-6, eb_freeze = 5, engine = "auto"))
  c <- evbtot(d$X, d$Y, 3, seed = 2, control = list(max_iter = 500, tol = 1e-6), eb_freeze = 5, engine = "auto")
  expect_identical(a$B_hat, b$B_hat)
  expect_identical(a$B_hat, c$B_hat)
  expect_identical(a$control, b$control)
})

test_that("each function fills unset settings with its own defaults", {
  d <- simulate_tot_data(40, 6, 4, rank = 1, snr = 3, seed = 3)
  f <- evbtot(d$X, d$Y, 2, seed = 4)
  expect_equal(f$control[c("max_iter", "tol", "eb_freeze")], list(max_iter = 5000L, tol = 1e-6, eb_freeze = 5L))
  expect_false(f$control$masked)
  g <- suppressWarnings(evbtot_auto(d$X, d$Y, 2, seed = 4, control = evbtot_control(tol = 1e-7)))
  expect_equal(g$control[c("max_iter", "tol", "eb_freeze")], list(max_iter = 5000L, tol = 1e-7, eb_freeze = 5L))
})

test_that("misspelled, unnamed, and invalid settings stop the fit", {
  d <- simulate_tot_data(20, 4, 3, rank = 1, snr = 2, seed = 5)
  expect_error(evbtot(d$X, d$Y, 1, maxiter = 10), "unknown setting: maxiter")
  expect_error(evbtot(d$X, d$Y, 1, control = list(tolerance = 1e-6)), "unknown setting: tolerance")
  expect_error(evbtot_auto(d$X, d$Y, 1, "tournament", NULL, 1, FALSE, list(), 20), "must be named")
  expect_error(evbtot_control(tol = 0), "'tol' must be > 0")
  expect_error(evbtot_control(eb_freeze = -1), "'eb_freeze' must be >= 0")
  expect_error(evbtot_control(init_finalists = 0), "at least 1")
  expect_error(evbtot_control(engine = "fastest"), "should be one of")
})

test_that("a fit that stops at max_iter warns, and the rank path keeps quiet", {
  d <- simulate_tot_data(40, c(4, 3), 5, rank = 2, snr = 2, seed = 6)
  expect_warning(f <- evbtot(d$X, d$Y, 3, seed = 7, max_iter = 3), "did not converge in 3 iterations",
                 class = "evbtot_not_converged")
  expect_false(f$converged)
  expect_silent(p <- elbo_rank_path(d$X, d$Y, ranks = 1:2, n_starts = 1, max_iter = 3))
  expect_false(any(p$path$converged))
})

test_that("a response vector, a predictor vector, and a data frame are handled", {
  d <- simulate_tot_data(80, c(5, 4), 1, rank = 1, snr = 3, seed = 8)
  y <- as.vector(d$Y)
  a <- evbtot(d$X, y, 2, seed = 9, max_iter = 500)
  b <- evbtot(d$X, matrix(y, ncol = 1), 2, seed = 9, max_iter = 500)
  expect_identical(a$B_hat, b$B_hat)
  expect_equal(dim(predict(a, d$X[1:3, , , drop = FALSE])), c(3L, 1L))
  d2 <- simulate_tot_data(60, 1, c(4, 3), rank = 1, snr = 3, seed = 10)
  f <- evbtot(as.vector(d2$X), d2$Y, 1, seed = 11, max_iter = 500)
  expect_equal(dim(predict(f, as.vector(d2$X)[1:2])), c(2L, 4L, 3L))
  expect_error(evbtot(as.data.frame(matrix(1, 60, 3)), d2$Y, 1), "as.matrix")
  expect_error(evbtot(d$X, d$Y, 1, control = "fast"), "control must be a list")
  expect_error(evbtot(d$X, d$Y, 1, control = list(500)), "must be named")
})

test_that("search_tol shortens the search and ends with a fit to tol", {
  d <- simulate_tot_data(100, 6, c(10, 8), rank = 2, snr = 2, seed = 12)
  a <- evbtot_auto(d$X, d$Y, 5, seed = 13)
  b <- evbtot_auto(d$X, d$Y, 5, seed = 13, search_tol = 1e-3)
  expect_identical(evbtot_auto(d$X, d$Y, 5, seed = 13, search_tol = NULL)$B_hat, a$B_hat)
  expect_equal(b$selected_rank, a$selected_rank)
  expect_equal("refit", utils::tail(b$steps$step, 1L))
  expect_lt(relative_squared_error(a$B_hat, b$B_hat), 1e-6)
  expect_error(evbtot_control(search_tol = 0), "'search_tol' must be > 0")
})
test_that("convergence at the iteration cap is reported by every engine", {
  d1 <- simulate_tot_data(30, 3, c(3, 2), rank = 1, snr = 2, seed = 19)
  d2 <- simulate_tot_data(30, c(3, 2), c(3, 2), rank = 1, snr = 2, seed = 20)
  z <- simulate_cp_coefficient(20, c(3, 2), rank = 1, seed = 21)
  Y <- z$B_array
  Ym <- Y; Ym[!make_observation_mask(Y, 0.2, seed = 22)] <- NA_real_
  cases <- list(
    list(d1$X, d1$Y, "reference", FALSE),
    list(d2$X, d2$Y, "reference", FALSE),
    list(d1$X, d1$Y, "k1", FALSE),
    list(d2$X, d2$Y, "general", FALSE),
    list(identity_design(20), Y, "identity", FALSE),
    list(identity_design(20), Ym, "identity", TRUE)
  )
  for (cs in cases) {
    run <- function(cap) evbtot(cs[[1]], cs[[2]], rank = 1, seed = 7, init = "random",
      engine = cs[[3]], masked = cs[[4]], first_stage = 3, eb_freeze = 5, tol = 1e-5, max_iter = cap)
    full <- run(500)
    expect_true(full$converged)
    expect_warning(at_cap <- run(full$iterations), NA)
    expect_true(at_cap$converged)
    expect_identical(at_cap$B_hat, full$B_hat)
    expect_warning(before <- run(full$iterations - 1L), class = "evbtot_not_converged")
    expect_false(before$converged)
  }
})
