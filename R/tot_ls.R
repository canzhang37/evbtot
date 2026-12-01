# Tensor-on-tensor least squares

tot_ls <- function(X, Y, rank, init = NULL, n_starts = 1L,
                   max_iter = 200L, tol = 1e-5,
                   seed = 1L, verbose = FALSE) {
  n_starts <- as.integer(n_starts)
  if (n_starts < 1L) stop("n_starts must be positive", call. = FALSE)
  fits <- vector("list", n_starts)
  for (s in seq_len(n_starts)) {
    init_s <- if (s == 1L) init else NULL
    fits[[s]] <- tryCatch(
      .tot_engine(X, Y, rank = rank, lambda = 0,
                  max_iter = max_iter, tol = tol,
                  seed = seed + s - 1L, init = init_s,
                  anneal_iter = 0L, verbose = verbose),
      error = function(e) e
    )
  }
  ok <- which(vapply(fits, function(z) !inherits(z, "error") && is.finite(z$objective), logical(1)))
  # say why, e.g. a missing rank, instead of only that the starts failed
  if (!length(ok)) {
    err <- Filter(function(z) inherits(z, "error"), fits)
    stop("All TOT-LS starts failed", if (length(err)) paste0(": ", conditionMessage(err[[1L]])), call. = FALSE)
  }
  best <- ok[which.min(vapply(fits[ok], `[[`, numeric(1), "objective"))]
  out <- fits[[best]]
  out$rank <- as.integer(rank); out$method <- "TOT-LS"; out$best_start <- best
  out$call <- match.call()
  class(out) <- c("tot_ls_fit", "tot_fit")
  out
}
