# Raw data to predictions on the original scale. No intercept,
# so center with training means (per fold in cross-validation).

dat <- simulate_tot_data(n = 300, P_dims = c(6, 5), Q_dims = c(4, 3), rank = 2, snr = 2, seed = 11)
set.seed(12)
# raw data with offsets, own units and missing entries
X_raw <- sweep(dat$X, 2:3, array(rnorm(30, 5, 2), c(6, 5)), "+")
Y_raw <- sweep(10 * dat$Y, 2:3, array(rnorm(12, 50, 10), c(4, 3)), "+")
X_raw[sample(length(X_raw), 40)] <- NA
Y_raw[sample(length(Y_raw), 300)] <- NA
train <- 1:200
test <- 201:300

as_mat <- function(A) matrix(as.vector(A), nrow = dim(A)[1])
prep_fit <- function(X, Y) {
  x_mean <- colMeans(as_mat(X), na.rm = TRUE)
  list(x_mean = x_mean,
       x_scale = sqrt(mean(sweep(as_mat(X), 2, x_mean)^2, na.rm = TRUE)),
       y_mean = colMeans(as_mat(Y), na.rm = TRUE),
       y_sd = apply(as_mat(Y), 2, sd, na.rm = TRUE))
}
# missing X: training mean (0 after centering), or the
# Y_imputed of evbtot_auto(identity_design(N), X, rank);
# the fit treats the filled values as known
prep_x <- function(p, X) {
  Xc <- sweep(as_mat(X), 2, p$x_mean)
  Xc[is.na(Xc)] <- 0
  array(Xc / p$x_scale, dim(X))
}
prep_y <- function(p, Y) array(sweep(sweep(as_mat(Y), 2, p$y_mean), 2, p$y_sd, "/"), dim(Y))
back_y <- function(p, Y) array(sweep(sweep(as_mat(Y), 2, p$y_sd, "*"), 2, p$y_mean, "+"), dim(Y))

p <- prep_fit(X_raw[train, , , drop = FALSE], Y_raw[train, , , drop = FALSE])
# missing Y stays NA; ranks compared on observed entries
fit <- evbtot_auto(prep_x(p, X_raw[train, , , drop = FALSE]), prep_y(p, Y_raw[train, , , drop = FALSE]),
                   rank = 6, seed = 13)
print(fit)
# one row per fit; accepted rows are fit$steps
print(fit$candidates)

pred <- back_y(p, predict(fit, prep_x(p, X_raw[test, , , drop = FALSE])))
obs <- !is.na(Y_raw[test, , , drop = FALSE])
rmse <- function(Yhat) sqrt(mean((Yhat - Y_raw[test, , , drop = FALSE])[obs]^2))
cat("test RMSE on the original scale, EVBTOT:", rmse(pred),
    " training means:", rmse(back_y(p, 0 * pred)), "\n")
