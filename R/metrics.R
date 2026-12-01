# Error measures and component summaries

relative_squared_error <- function(truth, estimate, index = NULL) {
  if (length(truth) != length(estimate)) stop("truth and estimate lengths differ", call. = FALSE)
  if (is.null(index)) index <- seq_along(truth)
  sum((as.numeric(truth)[index] - as.numeric(estimate)[index])^2) /
    max(sum(as.numeric(truth)[index]^2), 1e-12)
}

clean_prediction_rse <- function(B_true, B_est, X) {
  N <- dim(X)[1]; Xm <- matrix(as.vector(X), nrow = N)
  relative_squared_error(Xm %*% B_true, Xm %*% B_est)
}

component_strengths <- function(object) {
  if (!is.null(object$lambda_r)) return(as.numeric(object$lambda_r))
  stop("The object does not contain component strengths", call. = FALSE)
}

effective_component_count <- function(object, threshold = 0.01) {
  z <- if (is.numeric(object) && !is.object(object)) object else component_strengths(object)
  if (!length(z) || max(z, na.rm = TRUE) <= 0) return(0L)
  sum(z / max(z, na.rm = TRUE) > threshold, na.rm = TRUE)
}
