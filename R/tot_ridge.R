# Ridge tensor-on-tensor regression

tot_ridge <- function(X, Y, rank, lambda = NULL,
                      lambda_grid = c(0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100),
                      folds = 5L, init = NULL,
                      max_iter = 200L, tol = 1e-5,
                      seed = 1L, verbose = FALSE) {
  .tot_validate(X, Y, rank)
  N <- dim(X)[1]
  if (!is.null(lambda)) {
    if (length(lambda) != 1L || !is.finite(lambda) || lambda < 0)
      stop("lambda must be a nonnegative scalar", call. = FALSE)
    fit <- .tot_engine(X, Y, rank, lambda = lambda, max_iter = max_iter,
                       tol = tol, seed = seed, init = init, verbose = verbose)
    fit$selected_lambda <- lambda
    fit$selected_lambda_rel <- NA_real_
    fit$cv <- NULL
  } else {
    folds <- as.integer(folds)
    if (folds < 2L || folds > N) stop("folds must be between 2 and N", call. = FALSE)
    if (any(!is.finite(lambda_grid)) || any(lambda_grid < 0))
      stop("lambda_grid must contain nonnegative finite values", call. = FALSE)
    set.seed(seed)
    fold_id <- sample(rep(seq_len(folds), length.out = N))
    Xmat <- matrix(as.vector(X), nrow = N)
    scale0 <- max(mean(colSums(Xmat^2)), 1e-12)
    lambda_abs <- as.numeric(lambda_grid) * scale0
    cv_mse <- matrix(NA_real_, length(lambda_abs), folds)

    subset_first <- function(A, idx) {
      d <- dim(A)
      array(as.vector(matrix(as.vector(A), nrow = d[1])[idx, , drop = FALSE]),
            dim = c(length(idx), d[-1]))
    }

    for (j in seq_along(lambda_abs)) {
      for (f in seq_len(folds)) {
        tr <- which(fold_id != f); va <- which(fold_id == f)
        ft <- tryCatch(.tot_engine(
          subset_first(X, tr), subset_first(Y, tr), rank,
          lambda = lambda_abs[j], max_iter = max_iter, tol = tol,
          seed = seed + 1000L * j + f, init = init, verbose = FALSE),
          error = function(e) NULL)
        if (!is.null(ft)) {
          pred <- matrix(as.vector(subset_first(X, va)), nrow = length(va)) %*% ft$B_hat
          yva <- matrix(as.vector(subset_first(Y, va)), nrow = length(va))
          cv_mse[j, f] <- mean((yva - pred)^2)
        }
      }
    }
    mean_mse <- rowMeans(cv_mse, na.rm = TRUE)
    mean_mse[!is.finite(mean_mse)] <- Inf
    if (!any(is.finite(mean_mse))) stop("All TOT-Ridge CV fits failed", call. = FALSE)
    best <- which.min(mean_mse)
    fit <- .tot_engine(X, Y, rank, lambda = lambda_abs[best],
                       max_iter = max_iter, tol = tol,
                       seed = seed + 900001L, init = init, verbose = verbose)
    fit$selected_lambda <- lambda_abs[best]
    fit$selected_lambda_rel <- as.numeric(lambda_grid)[best]
    fit$cv <- data.frame(lambda_rel = as.numeric(lambda_grid),
                         lambda = lambda_abs,
                         mean_mse = mean_mse)
  }
  fit$rank <- as.integer(rank); fit$method <- "TOT-Ridge"; fit$call <- match.call()
  class(fit) <- c("tot_ridge_fit", "tot_fit")
  fit
}
