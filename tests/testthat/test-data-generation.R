
test_that("simulation dimensions and strengths are correct", {
  z <- simulate_cp_coefficient(c(3, 2), c(2, 2), rank = 2, decay = 0.5, seed = 1)
  expect_equal(dim(z$B), c(6, 4))
  expect_equal(z$component_strengths, c(1, 0.5))
  d <- simulate_tot_data(12, c(3, 2), c(2, 2), rank = 2, snr = 1, seed = 2)
  expect_equal(dim(d$X), c(12, 3, 2))
  expect_equal(dim(d$Y), c(12, 2, 2))
  expect_true(all(is.finite(d$Y)))
})

test_that("observation masks have valid dimensions", {
  Y <- array(0, c(10, 3, 2))
  m <- make_observation_mask(Y, 0.2, seed = 1)
  expect_equal(dim(m), dim(Y))
  expect_true(any(m))
  expect_true(any(!m))
})
