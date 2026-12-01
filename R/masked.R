# Masked updates for an identity design with missing entries.
# Sums run over the observed entries only (sparse indicators).
# State: Umat, Su (N x R), V_mu, Tv, c_u, c_v, sigma2

# observed indices and indicators, built once per mask
.evb_masked_index <- function(Y, mask) {
  N <- dim(Y)[1L]; Q_dims <- dim(Y)[-1L]
  w <- which(as.logical(mask))
  i <- (w - 1L) %% N + 1L
  jl <- arrayInd((w - 1L) %/% N + 1L, Q_dims)
  n <- length(w)
  list(N = N, Q_dims = Q_dims, n = n, y = as.vector(Y)[w], i = i, jl = lapply(seq_along(Q_dims), function(l) jl[, l]),
       Ai = Matrix::sparseMatrix(i = i, j = seq_len(n), x = 1, dims = c(N, n)),
       Al = lapply(seq_along(Q_dims), function(l) Matrix::sparseMatrix(i = jl[, l], j = seq_len(n), x = 1,
                                                                        dims = c(Q_dims[l], n))))
}

# factor product at observed entries (skip drops one mode)
.evb_obs_prod <- function(vecs, ix, skip = 0L) {
  out <- 1
  for (l in seq_along(vecs)) if (l != skip) out <- out * vecs[[l]][ix$jl[[l]]]
  out
}

.evb_gsum <- function(A, x) as.vector(A %*% x)

# Q x R; column r is the vectorized component r
.evb_vbar <- function(V_mu, Q_dims) {
  vapply(seq_along(V_mu[[1L]]), function(r) kronecker_list(lapply(V_mu, function(z) z[[r]])), numeric(prod(Q_dims)))
}

# expected RSS on observed entries; v may be passed in
.evb_masked_erss <- function(ix, st, v = NULL) {
  R <- ncol(st$Umat); L <- length(ix$Q_dims)
  meanB <- 0; extra <- 0
  for (r in seq_len(R)) {
    vr <- if (is.null(v)) .evb_obs_prod(lapply(seq_len(L), function(l) st$V_mu[[l]][[r]]), ix) else v[[r]]
    v2 <- .evb_obs_prod(lapply(seq_len(L), function(l) st$V_mu[[l]][[r]]^2 + st$Tv[[l]][[r]]), ix)
    u <- st$Umat[ix$i, r]
    meanB <- meanB + u * vr
    extra <- extra + (u^2 + st$Su[ix$i, r]) * v2 - u^2 * vr^2
  }
  sum(ix$y^2 - 2 * ix$y * meanB + meanB^2 + extra)
}

.evb_masked_elbo <- function(ix, st) {
  R <- ncol(st$Umat); L <- length(ix$Q_dims)
  erss <- .evb_masked_erss(ix, st)
  kl <- function(m, s, c) 0.5 * sum(s / c + m^2 / c - 1 - log(s / c))
  kl_u <- sum(vapply(seq_len(R), function(r) kl(st$Umat[, r], st$Su[, r], st$c_u[1L, r]), numeric(1)))
  kl_v <- sum(vapply(seq_len(L), function(l) sum(vapply(seq_len(R), function(r)
    kl(st$V_mu[[l]][[r]], st$Tv[[l]][[r]], st$c_v[l, r]), numeric(1))), numeric(1)))
  list(elbo = -ix$n / 2 * log(2 * pi * st$sigma2) - erss / (2 * st$sigma2) - kl_u - kl_v, erss = erss)
}

# masked state from a warm start (var_v = entry variances)
.evb_masked_state <- function(warm, N, Q_dims) {
  R <- length(warm$V_mu[[1L]])
  list(Umat = matrix(unlist(warm$U_mu[[1L]]), N, R),
       Su = matrix(unlist(lapply(warm$Sigma_u[[1L]], diag)), N, R),
       V_mu = warm$V_mu,
       Tv = lapply(seq_along(Q_dims), function(l) lapply(seq_len(R), function(r)
         if (is.null(warm$var_v)) rep(warm$tau_v[l, r], Q_dims[l]) else warm$var_v[[l]][, r])),
       c_u = warm$c_u, c_v = warm$c_v, sigma2 = warm$sigma2)
}

.evb_masked_subset <- function(st, keep) {
  st$Umat <- st$Umat[, keep, drop = FALSE]; st$Su <- st$Su[, keep, drop = FALSE]
  st$c_u <- st$c_u[, keep, drop = FALSE]; st$c_v <- st$c_v[, keep, drop = FALSE]
  for (l in seq_along(st$V_mu)) { st$V_mu[[l]] <- st$V_mu[[l]][keep]; st$Tv[[l]] <- st$Tv[[l]][keep] }
  st
}

.evb_masked_cavi <- function(ix, st, eb_freeze, max_iter, tol, track_elbo = FALSE, verbose = FALSE) {
  N <- ix$N; Q_dims <- ix$Q_dims; L <- length(Q_dims)
  R <- ncol(st$Umat)
  means <- function(r) lapply(seq_len(L), function(l) st$V_mu[[l]][[r]])
  moments <- function(r) lapply(seq_len(L), function(l) st$V_mu[[l]][[r]]^2 + st$Tv[[l]][[r]])
  trace <- if (track_elbo) numeric(max_iter) else NULL
  B_old <- NULL
  # v[[r]]: means of component r at observed entries,
  # kept until component r changes
  v <- lapply(seq_len(R), function(r) .evb_obs_prod(means(r), ix))
  for (it in seq_len(max_iter)) {
    f <- 0
    for (r in seq_len(R)) f <- f + st$Umat[ix$i, r] * v[[r]]
    e <- ix$y - f
    for (r in seq_len(R)) {
      vr <- v[[r]]
      mr <- e + st$Umat[ix$i, r] * vr
      # loadings: one precision per row
      st$Su[, r] <- 1 / (1 / st$c_u[1L, r] + .evb_gsum(ix$Ai, .evb_obs_prod(moments(r), ix)) / st$sigma2)
      st$Umat[, r] <- st$Su[, r] * .evb_gsum(ix$Ai, mr * vr) / st$sigma2
      un <- st$Umat[ix$i, r]
      h <- (st$Umat[, r]^2 + st$Su[, r])[ix$i]
      g <- mr * un
      # response factors: one precision per entry
      for (l in seq_len(L)) {
        o <- .evb_obs_prod(means(r), ix, skip = l)
        o2 <- .evb_obs_prod(moments(r), ix, skip = l)
        st$Tv[[l]][[r]] <- 1 / (1 / st$c_v[l, r] + .evb_gsum(ix$Al[[l]], h * o2) / st$sigma2)
        st$V_mu[[l]][[r]] <- st$Tv[[l]][[r]] * .evb_gsum(ix$Al[[l]], g * o) / st$sigma2
      }
      v[[r]] <- .evb_obs_prod(means(r), ix)
      e <- mr - un * v[[r]]
    }
    if (it > eb_freeze) {
      for (r in seq_len(R)) {
        st$c_u[1L, r] <- max((sum(st$Umat[, r]^2) + sum(st$Su[, r])) / N, 1e-12)
        for (l in seq_len(L))
          st$c_v[l, r] <- max((sum(st$V_mu[[l]][[r]]^2) + sum(st$Tv[[l]][[r]])) / Q_dims[l], 1e-12)
      }
      st$sigma2 <- max(.evb_masked_erss(ix, st, v) / ix$n, 1e-12)
    }
    if (track_elbo) trace[it] <- .evb_masked_elbo(ix, st)$elbo
    B_hat <- st$Umat %*% t(.evb_vbar(st$V_mu, Q_dims))
    relchg <- if (is.null(B_old)) Inf else fro(B_hat - B_old) / max(fro(B_old), 1e-12)
    if (verbose) cat("Masked iter", it, "sigma2", st$sigma2, "relchg", relchg, "\n")
    # test the change once scales and sigma2 are free
    converged <- relchg < tol && it > eb_freeze + 1L
    if (converged) break
    B_old <- B_hat
  }
  lambda_r <- vapply(seq_len(R), function(r) sqrt(sum(st$Umat[, r]^2)) *
    prod(vapply(seq_len(L), function(l) sqrt(sum(st$V_mu[[l]][[r]]^2)), numeric(1))), numeric(1))
  list(B_hat = B_hat, sigma2 = st$sigma2, state = st, lambda_r = lambda_r, iterations = it,
       converged = converged, obs_elbo = .evb_masked_elbo(ix, st)$elbo,
       elbo_trace = if (track_elbo) trace[seq_len(it)] else NULL)
}

# Fixed-rank fit with missing entries: a short refilling stage,
# then masked updates (first_stage = 0 skips the first part)
.evb_masked_fit <- function(Y, mask, warm, rank, eb_freeze, max_iter, tol, first_stage,
                            track_elbo = FALSE, verbose = FALSE, ix = NULL) {
  N <- dim(Y)[1L]; Q_dims <- dim(Y)[-1L]
  if (is.null(ix)) ix <- .evb_masked_index(Y, mask)
  n1 <- 0L
  if (first_stage > 0L) {
    f1 <- evbtot_decomp_identity(Y, rank, init = warm, obs_mask = mask, eb_freeze = eb_freeze,
                                 max_iter = first_stage, tol = tol, verbose = verbose, sigma2_all_cells = TRUE)
    n1 <- f1$iterations
    st <- .evb_masked_state(f1, N, Q_dims)
    st$sigma2 <- f1$sigma2 * length(Y) / ix$n
  } else {
    st <- .evb_masked_state(warm, N, Q_dims)
  }
  m <- .evb_masked_cavi(ix, st, eb_freeze, max_iter, tol, track_elbo, verbose)
  m$first_stage_iterations <- n1
  m
}

# revival: restart tiny components from the observed residual
.evb_masked_revive <- function(m, Y_mat, mask, Q_dims) {
  dead <- which(m$lambda_r <= 0.01 * max(m$lambda_r))
  if (!length(dead)) return(NULL)
  N <- nrow(Y_mat)
  resid <- Y_mat - m$B_hat
  resid[!mask] <- 0
  X <- identity_design(N)
  new <- init_tournament(matrix(as.vector(X), nrow = N), resid, precompute_X_unfold(X, N), N, Q_dims,
                         length(dead), 50L, 5L)
  st <- m$state
  for (j in seq_along(dead)) {
    r <- dead[j]
    st$Umat[, r] <- new$U[[1L]][[j]]
    st$Su[, r] <- 1e-3
    st$c_u[1L, r] <- N
    for (l in seq_along(Q_dims)) {
      st$V_mu[[l]][[r]] <- new$V[[l]][[j]]
      st$Tv[[l]][[r]] <- rep(0.01, Q_dims[l])
      st$c_v[l, r] <- 1
    }
  }
  st
}

# masked fit in the usual format; tau_v = mean entry variance
.evb_masked_as_fit <- function(m, Y, mask, tol, max_iter, eb_freeze) {
  N <- dim(Y)[1L]; Q_dims <- dim(Y)[-1L]; L <- length(Q_dims)
  keep <- order(m$lambda_r, decreasing = TRUE)
  R <- length(keep)
  st <- .evb_masked_subset(m$state, keep)
  B_hat <- st$Umat %*% t(.evb_vbar(st$V_mu, Q_dims))
  Yi <- matrix(as.vector(Y), nrow = N)
  Yi[!mask] <- B_hat[!mask]
  list(B_hat = B_hat, sigma2 = st$sigma2,
       U_mu = list(lapply(seq_len(R), function(r) st$Umat[, r])), V_mu = st$V_mu,
       Sigma_u = list(lapply(seq_len(R), function(r) diag(st$Su[, r], N))),
       tau_v = matrix(vapply(seq_len(R), function(r) vapply(seq_len(L), function(l) mean(st$Tv[[l]][[r]]),
                                                            numeric(1)), numeric(L)), L, R),
       c_u = st$c_u, c_v = st$c_v, lambda_r = m$lambda_r[keep],
       var_v = lapply(seq_len(L), function(l) matrix(as.numeric(unlist(st$Tv[[l]])), Q_dims[l], R)),
       obs_elbo = m$obs_elbo,
       iterations = m$iterations, first_stage_iterations = m$first_stage_iterations,
       elbo_trace = m$elbo_trace, Y_imputed = array(as.vector(Yi), dim = dim(Y)), obs_mask = mask,
       rank = R, P_dims = as.integer(N), Q_dims = as.integer(Q_dims),
       fitted.values = array(as.vector(B_hat), dim = dim(Y)), converged = m$converged,
       tolerance = tol, max_iter = as.integer(max_iter), initialization = "user", engine = "masked",
       eb_freeze = as.integer(eb_freeze), n_pruned = 0L)
}
