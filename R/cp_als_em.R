# ALS-EM: refill missing entries from the current fit,
# then a few CP-ALS iterations; stop on em_tol

.alsem_initial_fill <- function(Ym, obs) {
  col_mean <- colMeans(replace(Ym, !obs, NA_real_), na.rm = TRUE)
  col_mean[!is.finite(col_mean)] <- 0
  for (j in seq_len(ncol(Ym))) Ym[!obs[, j], j] <- col_mean[j]
  Ym
}

cp_als_em <- function(Y, rank, obs_mask, init, inner_sweeps = 2L, max_em = 100L,
                      em_tol = 1e-4, seed = 1L, verbose = FALSE) {
  if (!is.array(Y) || length(dim(Y)) < 2L) stop("Y must be an array", call. = FALSE)
  N <- dim(Y)[1L]
  Q_dims <- dim(Y)[-1L]
  rank <- as.integer(rank)
  Ym <- matrix(as.vector(Y), nrow = N)
  obs <- matrix(as.logical(obs_mask), nrow = N)
  if (!identical(dim(obs), dim(Ym))) stop("obs_mask has incompatible dimensions", call. = FALSE)
  if (!all(is.finite(Ym[obs]))) stop("observed entries must be finite", call. = FALSE)
  if (is.null(init) || is.null(init$U) || is.null(init$V))
    stop("cp_als_em needs a start (init$U, init$V)", call. = FALSE)

  Fac <- c(list(as.matrix(init$U[[1L]])), lapply(init$V, as.matrix))
  if (length(Fac) != 1L + length(Q_dims)) stop("start has the wrong number of modes", call. = FALSE)
  if (any(vapply(Fac, ncol, integer(1)) != rank)) stop("start has the wrong rank", call. = FALSE)

  sweeps <- function(Yfill, Fac, s)
    cp_als(array(as.vector(Yfill), dim = c(N, Q_dims)), rank = rank,
           init = list(factors = Fac), n_starts = 1L, max_iter = as.integer(inner_sweeps),
           tol = -1, ridge = 1e-8, seed = s, cores = 1L,
           return_reconstruction = TRUE, verbose = FALSE)
  obs_rse <- function(B) sum((Ym[obs] - B[obs])^2) / max(sum(Ym[obs]^2), 1e-12)

  Yfill <- .alsem_initial_fill(Ym, obs)
  cp <- sweeps(Yfill, Fac, seed)
  Fac <- cp$factors
  B_hat <- matrix(as.vector(cp$reconstruction), nrow = N)
  old_imp <- Yfill[!obs]

  # trace: one entry per cycle, cycle 0 is the first fit
  change <- loss <- rse_obs <- numeric(max_em + 1L)
  change[1L] <- NA_real_; loss[1L] <- cp$loss; rse_obs[1L] <- obs_rse(B_hat)
  converged <- FALSE
  delta <- NA_real_
  em <- 0L
  while (em < max_em) {
    em <- em + 1L
    Yfill <- Ym
    Yfill[!obs] <- B_hat[!obs]
    delta <- sqrt(sum((Yfill[!obs] - old_imp)^2)) / max(sqrt(sum(old_imp^2)), 1e-12)
    cp <- sweeps(Yfill, Fac, seed + em)
    Fac <- cp$factors
    B_hat <- matrix(as.vector(cp$reconstruction), nrow = N)
    change[em + 1L] <- delta; loss[em + 1L] <- cp$loss; rse_obs[em + 1L] <- obs_rse(B_hat)
    old_imp <- Yfill[!obs]
    if (verbose) cat(sprintf("ALS-EM cycle %d: change %.4g, observed RSE %.6g\n",
                             em, delta, rse_obs[em + 1L]))
    if (is.finite(delta) && delta < em_tol) { converged <- TRUE; break }
  }

  # order components by amplitude
  amp <- vapply(seq_len(rank), function(r)
    prod(vapply(Fac, function(A) sqrt(sum(A[, r]^2)), numeric(1))), numeric(1))
  ord <- order(amp, decreasing = TRUE)
  Fac <- lapply(Fac, function(A) A[, ord, drop = FALSE])
  B_hat <- Fac[[1L]] %*% t(.cp_kron_cols(Fac[-1L]))
  Yi <- Ym
  Yi[!obs] <- B_hat[!obs]

  keep <- seq_len(em + 1L)
  out <- list(
    U = list(Fac[[1L]]), V = Fac[-1L], B_hat = B_hat, lambda_r = amp[ord],
    Y_imputed = array(as.vector(Yi), dim = dim(Y)), obs_mask = obs,
    rank = rank, P_dims = as.integer(N), Q_dims = as.integer(Q_dims),
    iterations = as.integer(inner_sweeps),
    total_inner_sweeps = as.integer(inner_sweeps) * (em + 1L),
    em_iterations = em, em_converged = converged, converged = converged,
    final_impute_change = delta,
    trace = data.frame(em_cycle = keep - 1L, impute_change = change[keep],
                       complete_loss = loss[keep], observed_rse = rse_obs[keep]),
    inner_sweeps = as.integer(inner_sweeps), max_em = as.integer(max_em), em_tol = em_tol)
  class(out) <- "als_em_fit"
  out
}
