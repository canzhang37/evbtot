# Methods for TOT-LS and TOT-Ridge fits

predict.tot_fit <- function(object, newdata, ...) {
  if (missing(newdata)) stop("newdata is required", call. = FALSE)
  if (!identical(as.integer(dim(newdata)[-1]), as.integer(object$P_dims)))
    stop("newdata predictor dimensions do not match", call. = FALSE)
  N <- dim(newdata)[1]
  pred <- matrix(as.vector(newdata), nrow = N) %*% object$B_hat
  array(as.vector(pred), dim = c(N, object$Q_dims))
}

coef.tot_fit <- function(object, type = c("array", "matrix"), ...) {
  type <- match.arg(type)
  if (type == "matrix") return(object$B_hat)
  array(as.vector(object$B_hat), dim = c(object$P_dims, object$Q_dims))
}

print.tot_fit <- function(x, ...) {
  cat(x$method, "fit\n")
  cat("  rank:", x$rank, "\n")
  if (!is.null(x$selected_lambda)) cat("  lambda:", format(x$selected_lambda, digits = 5), "\n")
  cat("  iterations:", x$iterations, "\n")
  cat("  objective:", format(x$objective, digits = 6), "\n")
  cat("  component strengths:", paste(format(x$lambda_r, digits = 4), collapse = ", "), "\n")
  invisible(x)
}

summary.tot_fit <- function(object, ...) {
  out <- list(method = object$method, rank = object$rank,
              lambda = object$selected_lambda %||% object$lambda,
              iterations = object$iterations,
              converged = object$converged,
              objective = object$objective,
              component_strengths = object$lambda_r,
              cv = object$cv)
  class(out) <- "summary.tot_fit"
  out
}

print.summary.tot_fit <- function(x, ...) {
  cat("Summary of", x$method, "\n")
  cat("  rank:", x$rank, "\n")
  cat("  lambda:", format(x$lambda, digits = 6), "\n")
  cat("  iterations:", x$iterations, "\n")
  cat("  objective:", format(x$objective, digits = 6), "\n")
  invisible(x)
}

`%||%` <- function(x, y) if (is.null(x)) y else x
