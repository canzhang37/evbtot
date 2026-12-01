# Fast engines: same updates as evb_reference(), from a
# complete warm state (K = 1, general, identity)

.fast_sort_evb <- function(out, P_dims, Q_dims) {
  R <- length(out$lambda_r)
  ord <- order(out$lambda_r, decreasing = TRUE)

  if (!identical(ord, seq_len(R))) {
    out$lambda_r <- out$lambda_r[ord]
    out$U_mu <- lapply(out$U_mu, function(z) z[ord])
    out$V_mu <- lapply(out$V_mu, function(z) z[ord])
    out$Sigma_u <- lapply(out$Sigma_u, function(z) z[ord])
    out$tau_v <- out$tau_v[, ord, drop = FALSE]
    out$c_u <- out$c_u[, ord, drop = FALSE]
    out$c_v <- out$c_v[, ord, drop = FALSE]
    out$B_hat <- compute_B_from_factors(out$U_mu, out$V_mu, P_dims, Q_dims)
  }
  out
}

# start coefficient for the missing-entry E-step;
# a B_hat in the warm state continues its imputation
.evb_start_coef <- function(init, P, Q) {
  B <- init$B_hat
  if (is.matrix(B) && identical(dim(B), c(as.integer(P), as.integer(Q))) && all(is.finite(B))) B
  else matrix(0, P, Q)
}

.fast_make_fit <- function(fit, X, Y, rank, tol, max_iter, engine_label, eb_freeze = 0L) {
  N <- dim(X)[1L]
  P_dims <- dim(X)[-1L]
  Q_dims <- dim(Y)[-1L]
  pred <- matrix(as.vector(X), nrow = N) %*% fit$B_hat

  out <- c(fit, list(
    rank = as.integer(rank),
    P_dims = as.integer(P_dims),
    Q_dims = as.integer(Q_dims),
    fitted.values = array(as.vector(pred), dim = c(N, Q_dims)),
    tolerance = tol,
    max_iter = as.integer(max_iter),
    initialization = "user",
    engine = engine_label,
    eb_freeze = as.integer(eb_freeze)
  ))
  class(out) <- "evbtot_fit"
  out
}

# one scale per component, shared by its modes (ARD as in
# BCPF); only for the comparison with mode-specific scales
.fast_share_scales <- function(c_u, c_v, P_dims, Q_dims) {
  s <- pmax((colSums(c_u * P_dims) + colSums(c_v * Q_dims)) / (sum(P_dims) + sum(Q_dims)), 1e-12)
  list(c_u = matrix(s, nrow(c_u), ncol(c_u), byrow = TRUE), c_v = matrix(s, nrow(c_v), ncol(c_v), byrow = TRUE))
}

.fast_d_k1 <- function(Xmat, u, Sigma) {
  a <- as.vector(Xmat %*% u)
  diag_part <- rowSums((Xmat %*% Sigma)*Xmat)
  list(a = a, d = diag_part+a^2)
}

evbtot_k1 <- function(X, Y, rank, init,
                      obs_mask = NULL,
                      eb_freeze = 0L,
                      max_iter = 100L, tol = 1e-5,
                      track_elbo = FALSE,
                      verbose = FALSE,
                      shared_scales = FALSE) {
  .evb_check_arrays(X, Y, rank)

  N <- dim(X)[1L]
  P_dims <- dim(X)[-1L]
  if (length(P_dims)!=1L)
    stop("evbtot_k1 requires one predictor mode", call. = FALSE)

  P <- P_dims[1L]
  Q_dims <- dim(Y)[-1L]
  L <- length(Q_dims)
  Q <- prod(Q_dims)
  R <- as.integer(rank)

  prepared <- .evb_prepare_mask(Y, obs_mask)
  Y_mat <- matrix(as.vector(prepared$Y), nrow = N)
  mask <- prepared$mask
  has_missing <- !is.null(mask)

  if (has_missing) {
    N_obs <- sum(mask)
    Y_obs <- Y_mat
    Y_obs[!mask] <- 0
    Y_mat <- Y_obs
  } else {
    N_obs <- N*Q
  }

  if (is.null(init) || is.null(init$U_mu) || is.null(init$V_mu))
    stop("Fast K=1 engine requires a complete warm state", call. = FALSE)

  Xmat <- matrix(as.vector(X), nrow = N)
  XtX <- crossprod(Xmat)

  U_mu <- init$U_mu
  V_mu <- init$V_mu
  Sigma_u <- init$Sigma_u
  tau_v <- init$tau_v
  c_u <- init$c_u
  c_v <- init$c_v
  sigma2 <- init$sigma2

  V_vecs <- matrix(0, Q, R)
  for (r in seq_len(R))
    V_vecs[, r] <- as.vector(build_cp_tensor(lapply(seq_len(L), function(l) V_mu[[l]][[r]])))

  a_hat <- d_mat <- matrix(0, N, R)
  for (r in seq_len(R)) {
    q <- .fast_d_k1(Xmat, U_mu[[1L]][[r]], Sigma_u[[1L]][[r]])
    a_hat[, r] <- q$a
    d_mat[, r] <- q$d
  }

  B_old <- .evb_start_coef(init, P, Q)
  elbo_trace <- if (track_elbo) numeric(max_iter) else NULL

  for (it in seq_len(max_iter)) {
    if (has_missing) {
      Y_mat <- Y_obs
      Y_mat[!mask] <- (Xmat %*% B_old)[!mask]
    }

    Yhat <- a_hat %*% t(V_vecs)

    for (r in seq_len(R)) {
      old_outer <- tcrossprod(a_hat[, r], V_vecs[, r])
      Rm <- Y_mat - Yhat + old_outer

      CrV <- C_V_r(V_mu, tau_v, Q_dims, r)
      Bvec <- as.vector(Rm %*% V_vecs[, r])

      A <- diag(1/c_u[1L, r], P) + (CrV/sigma2)*XtX
      Sigma_u[[1L]][[r]] <- solve_spd(A)
      U_mu[[1L]][[r]] <- as.vector((1/sigma2)*Sigma_u[[1L]][[r]] %*% crossprod(Xmat, Bvec))

      q <- .fast_d_k1(Xmat, U_mu[[1L]][[r]], Sigma_u[[1L]][[r]])
      a_hat[, r] <- q$a
      d_mat[, r] <- q$d

      for (l in seq_len(L)) {
        Cminus <- C_V_r_minus_l(V_mu, tau_v, Q_dims, r, l)
        tau_v[l, r] <- 1 / (1/c_v[l, r] + (Cminus/sigma2)*sum(d_mat[, r]))

        z <- vec_z(Rm, V_mu, Q_dims, L, l, r)
        V_mu[[l]][[r]] <- as.vector((tau_v[l, r]/sigma2) * crossprod(z, a_hat[, r]))
      }

      V_vecs[, r] <- as.vector(build_cp_tensor(lapply(seq_len(L), function(l) V_mu[[l]][[r]])))
      new_outer <- tcrossprod(a_hat[, r], V_vecs[, r])
      Yhat <- Yhat - old_outer + new_outer
    }

    if (it > eb_freeze) {
      for (r in seq_len(R)) {
        c_u[1L, r] <- max((sum(U_mu[[1L]][[r]]^2) + tr_mat(Sigma_u[[1L]][[r]]))/P, 1e-12)
        for (l in seq_len(L))
          c_v[l, r] <- max((sum(V_mu[[l]][[r]]^2) + Q_dims[l]*tau_v[l, r])/Q_dims[l], 1e-12)
      }
      if (shared_scales) { sc <- .fast_share_scales(c_u, c_v, P, Q_dims); c_u <- sc$c_u; c_v <- sc$c_v }

      YV <- Y_mat %*% V_vecs
      Cvec <- vapply(seq_len(R), function(r) C_V_r(V_mu, tau_v, Q_dims, r), numeric(1))
      ATA <- crossprod(a_hat)
      Vinn <- outer(seq_len(R), seq_len(R), Vectorize(function(f, g) Vhat_inner(V_mu, f, g)))

      sigma2 <- max(
        (
          sum(Y_mat^2) -
            2*sum(a_hat*YV) +
            sum(colSums(d_mat)*Cvec) +
            sum(ATA*Vinn) -
            sum(diag(ATA)*diag(Vinn))
        )/N_obs,
        1e-12
      )
    }

    if (track_elbo)
      elbo_trace[it] <- compute_elbo(
        Y_mat, a_hat, d_mat, V_vecs, V_mu,
        U_mu, Sigma_u, tau_v, c_u, c_v,
        sigma2, P_dims, Q_dims
      )

    B_hat <- compute_B_from_factors(U_mu, V_mu, P_dims, Q_dims)
    relchg <- fro(B_hat-B_old)/max(fro(B_old), 1e-12)

    if (verbose)
      cat("K1 iter", it, "sigma2", sigma2, "relchg", relchg, "\n")

    # stop rule as in evb_reference()
    converged <- relchg<tol && it>eb_freeze+1L
    if (converged) break
    B_old <- B_hat
  }

  lambda_r <- vapply(seq_len(R), function(r)
    sqrt(sum(U_mu[[1L]][[r]]^2)) *
      prod(vapply(seq_len(L), function(l) sqrt(sum(V_mu[[l]][[r]]^2)), numeric(1))),
    numeric(1)
  )

  fit <- list(
    B_hat = B_hat, sigma2 = sigma2,
    U_mu = U_mu, V_mu = V_mu, Sigma_u = Sigma_u,
    tau_v = tau_v, c_u = c_u, c_v = c_v,
    lambda_r = lambda_r, iterations = it, converged = converged,
    elbo_trace = if(track_elbo) elbo_trace[seq_len(it)] else NULL,
    Y_imputed = NULL,
    obs_mask = if(has_missing) mask else NULL
  )

  fit <- .fast_sort_evb(fit, P_dims, Q_dims)

  if (has_missing) {
    Yi <- Y_obs
    pred <- Xmat %*% fit$B_hat
    Yi[!mask] <- pred[!mask]
    fit$Y_imputed <- array(Yi, dim = dim(Y))
  }

  .fast_make_fit(fit, X, Y, R, tol, max_iter, "k1", eb_freeze)
}


# general engine with cached contractions, any K and L

.gc_contract_remove <- function(state, vec, mode_id) {
  A <- state$A
  active <- state$active
  j <- match(mode_id, active)

  if (is.na(j))
    stop("Requested contraction mode is not active", call. = FALSE)

  actual <- j + 1L
  d <- dim(A)

  # contracted mode last; the others keep their order
  p <- c(setdiff(seq_along(d), actual), actual)
  M <- matrix(if (actual < length(d)) aperm(A, p) else A, ncol = d[actual])
  z <- as.vector(M %*% as.vector(vec))

  new_active <- active[-j]
  new_dims <- c(d[p][-length(d)])

  if (!length(new_active)) {
    out <- z
  } else {
    out <- array(z, dim = new_dims)
  }

  list(A = out, active = new_active)
}

.gc_mode_mat <- function(A, M, pred_mode) {
  # predictor mode pred_mode is array mode pred_mode + 1
  d <- dim(A)
  actual <- pred_mode + 1L
  # the last mode needs no permutation
  if (actual == length(d))
    return(array(matrix(A, ncol = d[actual]) %*% t(M), dim = c(d[-actual], nrow(M))))
  tensor_mode_mat_prod(A, M, actual)
}

# mode pred_mode as columns, sample mode first in rows
.gc_unfold_keep <- function(A, pred_mode) {
  d <- dim(A)
  actual <- pred_mode + 1L
  if (actual < length(d)) A <- aperm(A, c(setdiff(seq_along(d), actual), actual))
  matrix(A, ncol = d[actual])
}

# Xk = .gc_unfold_keep(X, pred_mode), once per fit
.gc_sum_cross_keep <- function(Xk, T, pred_mode) {
  out <- crossprod(.gc_unfold_keep(T, pred_mode), Xk)
  (out+t(out))/2
}

.gc_predictor_component_init <- function(X, U_mu, Sigma_u, r) {
  K <- length(U_mu)

  # Mean contraction.
  st <- list(A = X, active = seq_len(K))
  for (k in seq_len(K))
    st <- .gc_contract_remove(st, U_mu[[k]][[r]], k)
  a <- as.vector(st$A)

  # Second-moment contraction.
  T <- X
  for (k in seq_len(K)) {
    S <- Sigma_u[[k]][[r]] +
      tcrossprod(U_mu[[k]][[r]])
    T <- .gc_mode_mat(T, S, k)
  }

  d <- rowSums(matrix(X*T, nrow = dim(X)[1L]))

  list(a = a, d = d)
}

.gc_output_moment_suffix <- function(V_mu, tau_v, Q_dims, r) {
  L <- length(Q_dims)
  mom <- vapply(seq_len(L), function(l) sum(V_mu[[l]][[r]]^2) + Q_dims[l]*tau_v[l, r], numeric(1))

  suffix <- rep(1, L)
  if (L>1L) {
    for (l in (L-1L):1L)
      suffix[l] <- suffix[l+1L]*mom[l+1L]
  }

  list(moment = mom, suffix = suffix)
}

evbtot_general_cached <- function(X, Y, rank, init,
                                  obs_mask = NULL,
                                  eb_freeze = 0L,
                                  max_iter = 100L, tol = 1e-5,
                                  track_elbo = FALSE,
                                  verbose = FALSE,
                                  shared_scales = FALSE) {
  .evb_check_arrays(X, Y, rank)

  N <- dim(X)[1L]
  P_dims <- dim(X)[-1L]
  Q_dims <- dim(Y)[-1L]
  K <- length(P_dims)
  L <- length(Q_dims)
  P <- prod(P_dims)
  Q <- prod(Q_dims)
  R <- as.integer(rank)

  if (K<2L)
    stop("general cached engine is for K>=2", call. = FALSE)

  if (is.null(init) || is.null(init$U_mu) || is.null(init$V_mu) || is.null(init$Sigma_u))
    stop("General cached engine requires a complete warm state", call. = FALSE)

  prepared <- .evb_prepare_mask(Y, obs_mask)
  Y_mat <- matrix(as.vector(prepared$Y), nrow = N)
  mask <- prepared$mask
  has_missing <- !is.null(mask)

  if (has_missing) {
    N_obs <- sum(mask)
    Y_obs <- Y_mat
    Y_obs[!mask] <- 0
    Y_mat <- Y_obs
  } else {
    N_obs <- N*Q
  }

  U_mu <- init$U_mu
  V_mu <- init$V_mu
  Sigma_u <- init$Sigma_u
  tau_v <- init$tau_v
  c_u <- init$c_u
  c_v <- init$c_v
  sigma2 <- init$sigma2

  V_vecs <- matrix(0, Q, R)
  for (r in seq_len(R))
    V_vecs[, r] <- as.vector(build_cp_tensor(lapply(seq_len(L), function(l) V_mu[[l]][[r]])))

  Xk <- lapply(seq_len(K), function(k) .gc_unfold_keep(X, k))

  a_hat <- d_mat <- matrix(0, N, R)
  for (r in seq_len(R)) {
    q <- .gc_predictor_component_init(X, U_mu, Sigma_u, r)
    a_hat[, r] <- q$a
    d_mat[, r] <- q$d
  }

  B_old <- .evb_start_coef(init, P, Q)

  # missing-data E-step from the previous fitted values
  impute_pred <- if (has_missing && any(B_old != 0)) matrix(as.vector(X), nrow = N) %*% B_old else matrix(0, N, Q)

  elbo_trace <- if (track_elbo)
    numeric(max_iter)
  else
    NULL

  for (it in seq_len(max_iter)) {
    if (has_missing) {
      Y_mat <- Y_obs
      Y_mat[!mask] <- impute_pred[!mask]
    }

    # fitted response, updated one component at a time
    Yhat <- a_hat %*% t(V_vecs)

    for (r in seq_len(R)) {
      old_outer <- tcrossprod(a_hat[, r], V_vecs[, r])

      # leave-r-out residual without recomputing the others
      Rm <- Y_mat - Yhat + old_outer

      # response second moment, fixed during the U updates
      CrV <- C_V_r(V_mu, tau_v, Q_dims, r)
      Bvec <- as.vector(Rm %*% V_vecs[, r])

      # modes before k already use the new means (Gauss-Seidel)
      left_mean <- list(A = X, active = seq_len(K))
      left_second <- X

      for (k in seq_len(K)) {
        # Mean leave-one-mode environment.
        tmp_mean <- left_mean

        if (k<K) {
          for (j in K:(k+1L))
            tmp_mean <- .gc_contract_remove(tmp_mean, U_mu[[j]][[r]], j)
        }

        W <- matrix(tmp_mean$A, nrow = N, ncol = P_dims[k])

        b_uk <- as.vector(crossprod(W, Bvec))

        # Second-moment leave-one-mode environment.
        tmp_second <- left_second

        if (k<K) {
          for (j in (k+1L):K) {
            Sj <- Sigma_u[[j]][[r]] +
              tcrossprod(U_mu[[j]][[r]])
            tmp_second <- .gc_mode_mat(tmp_second, Sj, j)
          }
        }

        sum_M <- .gc_sum_cross_keep(Xk[[k]], tmp_second, k)

        A_uk <- diag(1/c_u[k, r], P_dims[k]) + (CrV/sigma2)*sum_M

        Sigma_u[[k]][[r]] <- solve_spd(A_uk)

        U_mu[[k]][[r]] <- as.vector((1/sigma2) * Sigma_u[[k]][[r]] %*% b_uk)

        # Strict Gauss-Seidel refresh.
        Sk_new <- Sigma_u[[k]][[r]] +
          tcrossprod(U_mu[[k]][[r]])

        # Update cached prefixes with the NEW mode-k values.
        left_mean <- .gc_contract_remove(left_mean, U_mu[[k]][[r]], k)

        left_second <- .gc_mode_mat(left_second, Sk_new, k)
      }

      # No separate vec_a_hat() or vec_d() pass is needed.
      a_hat[, r] <- as.vector(left_mean$A)
      d_mat[, r] <- rowSums(matrix(X*left_second, nrow = N))

      # response modes: same cached prefix
      out_state <- list(A = array(Rm, dim = c(N, Q_dims)), active = seq_len(L))

      om <- .gc_output_moment_suffix(V_mu, tau_v, Q_dims, r)
      left_moment <- 1

      for (l in seq_len(L)) {
        Cminus <- left_moment *
          om$suffix[l]

        tau_v[l, r] <- 1 / (1/c_v[l, r] + (Cminus/sigma2) * sum(d_mat[, r]))

        tmp_out <- out_state

        if (l<L) {
          for (j in L:(l+1L))
            tmp_out <- .gc_contract_remove(tmp_out, V_mu[[j]][[r]], j)
        }

        z_mat <- matrix(tmp_out$A, nrow = N, ncol = Q_dims[l])

        V_mu[[l]][[r]] <- as.vector((tau_v[l, r]/sigma2) * crossprod(z_mat, a_hat[, r]))

        # Prefix for l+1 uses the NEW v_l.
        out_state <- .gc_contract_remove(out_state, V_mu[[l]][[r]], l)

        left_moment <- left_moment * (sum(V_mu[[l]][[r]]^2) + Q_dims[l]*tau_v[l, r])
      }

      V_vecs[, r] <- as.vector(build_cp_tensor(lapply(seq_len(L), function(l) V_mu[[l]][[r]])))

      new_outer <- tcrossprod(a_hat[, r], V_vecs[, r])

      Yhat <- Yhat - old_outer + new_outer
    }

    # EB updates, held fixed for the first eb_freeze iterations
    if (it > eb_freeze) {
      for (r in seq_len(R)) {
        for (k in seq_len(K))
          c_u[k, r] <- max((sum(U_mu[[k]][[r]]^2) + tr_mat(Sigma_u[[k]][[r]]))/P_dims[k], 1e-12)

        for (l in seq_len(L))
          c_v[l, r] <- max((sum(V_mu[[l]][[r]]^2) + Q_dims[l]*tau_v[l, r])/Q_dims[l], 1e-12)
      }
      if (shared_scales) { sc <- .fast_share_scales(c_u, c_v, P_dims, Q_dims); c_u <- sc$c_u; c_v <- sc$c_v }

      YV <- Y_mat %*% V_vecs

      Cvec <- vapply(seq_len(R), function(r) C_V_r(V_mu, tau_v, Q_dims, r), numeric(1))

      ATA <- crossprod(a_hat)

      Vinner <- outer(seq_len(R), seq_len(R), Vectorize(function(f, g) Vhat_inner(V_mu, f, g)))

      sigma2 <- max(
        (
          sum(Y_mat^2) -
            2*sum(a_hat*YV) +
            sum(colSums(d_mat)*Cvec) +
            sum(ATA*Vinner) -
            sum(diag(ATA)*diag(Vinner))
        )/N_obs,
        1e-12
      )
    }

    if (track_elbo) {
      elbo_trace[it] <- compute_elbo(
        Y_mat, a_hat, d_mat, V_vecs, V_mu,
        U_mu, Sigma_u, tau_v, c_u, c_v,
        sigma2, P_dims, Q_dims
      )
    }

    B_hat <- compute_B_from_factors(U_mu, V_mu, P_dims, Q_dims)

    relchg <- fro(B_hat-B_old) /
      max(fro(B_old), 1e-12)

    if (verbose)
      cat("General cached iter", it, "sigma2", sigma2, "relchg", relchg, "\n")

    # same stop rule as the other engines
    converged <- relchg<tol && it>eb_freeze+1L
    if (converged) break

    B_old <- B_hat
    impute_pred <- Yhat
  }

  lambda_r <- vapply(seq_len(R), function(r)
    prod(vapply(seq_len(K), function(k) sqrt(sum(U_mu[[k]][[r]]^2)), numeric(1))) *
      prod(vapply(seq_len(L), function(l) sqrt(sum(V_mu[[l]][[r]]^2)), numeric(1))),
    numeric(1)
  )

  fit <- list(
    B_hat = B_hat,
    sigma2 = sigma2,
    U_mu = U_mu,
    V_mu = V_mu,
    Sigma_u = Sigma_u,
    tau_v = tau_v,
    c_u = c_u,
    c_v = c_v,
    lambda_r = lambda_r,
    iterations = it, converged = converged,
    elbo_trace = if(track_elbo)
      elbo_trace[seq_len(it)]
    else
      NULL,
    Y_imputed = NULL,
    obs_mask = if(has_missing) mask else NULL
  )

  fit <- .fast_sort_evb(fit, P_dims, Q_dims)

  if (has_missing) {
    Yi <- Y_obs
    pred <- matrix(as.vector(X), nrow = N) %*% fit$B_hat
    Yi[!mask] <- pred[!mask]
    fit$Y_imputed <- array(Yi, dim = dim(Y))
  }

  .fast_make_fit(fit, X, Y, R, tol, max_iter, "general", eb_freeze)
}

.compute_elbo_identity <- function(Y_mat, Umat, d_mat, V_vecs, V_mu,
                                   var_u, tau_v, c_u, c_v,
                                   sigma2, Q_dims) {
  N <- nrow(Y_mat)
  Q <- ncol(Y_mat)
  R <- ncol(Umat)
  L <- length(Q_dims)

  t1 <- sum(Y_mat^2)
  YV <- Y_mat %*% V_vecs
  t2 <- 2*sum(Umat*YV)
  Cvec <- vapply(seq_len(R), function(r) C_V_r(V_mu, tau_v, Q_dims, r), numeric(1))
  t3 <- sum(colSums(d_mat)*Cvec)
  ATA <- crossprod(Umat)
  Vinner <- outer(seq_len(R), seq_len(R), Vectorize(function(f, g) Vhat_inner(V_mu, f, g)))
  t4 <- sum(ATA*Vinner) - sum(diag(ATA)*diag(Vinner))

  E_RSS <- t1-t2+t3+t4
  E_loglik <- -N*Q/2*log(2*pi*sigma2) -
    E_RSS/(2*sigma2)

  kl_u <- 0
  for (r in seq_len(R)) {
    cu <- c_u[1L, r]
    su <- var_u[r]
    kl_u <- kl_u + 0.5*(N*su/cu + sum(Umat[, r]^2)/cu - N + N*log(cu) - N*log(su))
  }

  kl_v <- 0
  for (r in seq_len(R)) for (l in seq_len(L)) {
    Ql <- Q_dims[l]
    cv <- c_v[l, r]
    mu <- V_mu[[l]][[r]]
    tv <- tau_v[l, r]
    kl_v <- kl_v + 0.5*(Ql*tv/cv + sum(mu^2)/cv - Ql + Ql*log(cv/tv))
  }

  E_loglik-kl_u-kl_v
}

# sigma2_all_cells: RSS over all entries (first stage).
# prune_gamma: drop components with gamma_r / sigma at most
# prune_gamma, every prune_every iterations
evbtot_decomp_identity <- function(Y, rank, init,
                                   obs_mask = NULL,
                                   eb_freeze = 0L,
                                   max_iter = 100L, tol = 1e-5,
                                   track_elbo = FALSE,
                                   verbose = FALSE,
                                   sigma2_all_cells = FALSE,
                                   prune_gamma = NULL,
                                   prune_every = 10L,
                                   shared_scales = FALSE) {
  if (!is.array(Y) || length(dim(Y))<2L)
    stop("Y must be an array with sample mode first", call. = FALSE)

  N <- dim(Y)[1L]
  Q_dims <- dim(Y)[-1L]
  L <- length(Q_dims)
  Q <- prod(Q_dims)
  R <- as.integer(rank)

  if (is.null(init) || is.null(init$U_mu) || is.null(init$V_mu))
    stop("Identity fast engine requires a complete warm state", call. = FALSE)

  prepared <- .evb_prepare_mask(Y, obs_mask)
  Y_mat <- matrix(as.vector(prepared$Y), nrow = N)
  mask <- prepared$mask
  has_missing <- !is.null(mask)

  if (has_missing) {
    N_obs <- sum(mask)
    Y_obs <- Y_mat
    Y_obs[!mask] <- 0
    Y_mat <- Y_obs
  } else {
    N_obs <- N*Q
  }

  U_mu <- init$U_mu
  V_mu <- init$V_mu
  tau_v <- init$tau_v
  c_u <- init$c_u
  c_v <- init$c_v
  sigma2 <- init$sigma2

  Umat <- do.call(cbind, U_mu[[1L]])

  # identity-mode warm variances are isotropic (1e-3 I)
  var_u <- vapply(seq_len(R), function(r) {
    S <- init$Sigma_u[[1L]][[r]]
    mean(diag(S))
  }, numeric(1))

  V_vecs <- matrix(0, Q, R)
  for (r in seq_len(R))
    V_vecs[, r] <- as.vector(build_cp_tensor(lapply(seq_len(L), function(l) V_mu[[l]][[r]])))

  d_mat <- sweep(Umat^2, 2L, var_u, "+")

  B_old <- .evb_start_coef(init, N, Q)
  elbo_trace <- if (track_elbo) numeric(max_iter) else NULL
  n_pruned <- 0L

  for (it in seq_len(max_iter)) {
    if (has_missing) {
      Y_mat <- Y_obs
      Y_mat[!mask] <- B_old[!mask]
    }

    Yhat <- Umat %*% t(V_vecs)

    for (r in seq_len(R)) {
      old_outer <- tcrossprod(Umat[, r], V_vecs[, r])
      Rm <- Y_mat - Yhat + old_outer

      CrV <- C_V_r(V_mu, tau_v, Q_dims, r)

      var_u[r] <- 1 / (1/c_u[1L, r] + CrV/sigma2)

      Umat[, r] <- as.vector((var_u[r]/sigma2) * (Rm %*% V_vecs[, r]))
      U_mu[[1L]][[r]] <- Umat[, r]
      d_mat[, r] <- var_u[r] + Umat[, r]^2

      for (l in seq_len(L)) {
        Cminus <- C_V_r_minus_l(V_mu, tau_v, Q_dims, r, l)
        tau_v[l, r] <- 1 / (1/c_v[l, r] + (Cminus/sigma2)*sum(d_mat[, r]))

        z <- vec_z(Rm, V_mu, Q_dims, L, l, r)
        V_mu[[l]][[r]] <- as.vector((tau_v[l, r]/sigma2) * crossprod(z, Umat[, r]))
      }

      V_vecs[, r] <- as.vector(build_cp_tensor(lapply(seq_len(L), function(l) V_mu[[l]][[r]])))
      new_outer <- tcrossprod(Umat[, r], V_vecs[, r])
      Yhat <- Yhat - old_outer + new_outer
    }

    if (it > eb_freeze) {
      for (r in seq_len(R)) {
        c_u[1L, r] <- max((sum(Umat[, r]^2)+N*var_u[r])/N, 1e-12)

        for (l in seq_len(L))
          c_v[l, r] <- max((sum(V_mu[[l]][[r]]^2) + Q_dims[l]*tau_v[l, r])/Q_dims[l], 1e-12)
      }
      if (shared_scales) { sc <- .fast_share_scales(c_u, c_v, N, Q_dims); c_u <- sc$c_u; c_v <- sc$c_v }

      YV <- Y_mat %*% V_vecs
      Cvec <- vapply(seq_len(R), function(r) C_V_r(V_mu, tau_v, Q_dims, r), numeric(1))
      ATA <- crossprod(Umat)
      Vinn <- outer(seq_len(R), seq_len(R), Vectorize(function(f, g) Vhat_inner(V_mu, f, g)))

      sigma2 <- max(
        (
          sum(Y_mat^2) -
            2*sum(Umat*YV) +
            sum(colSums(d_mat)*Cvec) +
            sum(ATA*Vinn) -
            sum(diag(ATA)*diag(Vinn))
        )/(if (sigma2_all_cells) N*Q else N_obs),
        1e-12
      )
    }

    if (track_elbo)
      elbo_trace[it] <- .compute_elbo_identity(
        Y_mat, Umat, d_mat, V_vecs, V_mu,
        var_u, tau_v, c_u, c_v, sigma2, Q_dims
      )

    B_hat <- Umat %*% t(V_vecs)
    pruned_now <- FALSE
    if (!is.null(prune_gamma) && it>eb_freeze+1L && it %% prune_every==0L) {
      repeat {
        lam <- sqrt(colSums(Umat^2))*apply(matrix(vapply(seq_len(L), function(l)
          vapply(seq_len(R), function(r) sqrt(sum(V_mu[[l]][[r]]^2)), numeric(1)), numeric(R)), nrow = R), 1L, prod)
        live <- which(lam>1e-6*max(lam, 1e-300))
        if (length(live)<2L) break
        g <- vapply(live, function(r) {
          w <- as.vector(build_cp_tensor(lapply(seq_len(L), function(l) V_mu[[l]][[r]]/sqrt(sum(V_mu[[l]][[r]]^2)))))
          Rm <- Y_mat-B_hat+tcrossprod(Umat[, r], V_vecs[, r])
          sum((Umat[, r]/sqrt(sum(Umat[, r]^2)))*(Rm %*% w))/sqrt(sigma2)
        }, numeric(1))
        if (min(g)>prune_gamma) break
        r <- live[which.min(g)]
        # zero means, floored variances and scales: stays at zero
        Umat[, r] <- 0; U_mu[[1L]][[r]] <- Umat[, r]; var_u[r] <- 1e-12; c_u[1L, r] <- 1e-12
        for (l in seq_len(L)) { V_mu[[l]][[r]] <- 0*V_mu[[l]][[r]]; tau_v[l, r] <- 1e-12; c_v[l, r] <- 1e-12 }
        V_vecs[, r] <- 0; d_mat[, r] <- var_u[r]
        B_hat <- Umat %*% t(V_vecs)
        n_pruned <- n_pruned+1L; pruned_now <- TRUE
      }
    }
    relchg <- fro(B_hat-B_old)/max(fro(B_old), 1e-12)

    if (verbose)
      cat("Identity iter", it, "sigma2", sigma2, "relchg", relchg, "\n")

    # an iteration that prunes is never the last
    converged <- relchg<tol && it>eb_freeze+1L && !pruned_now
    if (converged) break
    B_old <- B_hat
  }

  lambda_r <- vapply(seq_len(R), function(r)
    sqrt(sum(Umat[, r]^2)) *
      prod(vapply(seq_len(L), function(l) sqrt(sum(V_mu[[l]][[r]]^2)), numeric(1))),
    numeric(1)
  )

  ord <- order(lambda_r, decreasing = TRUE)
  lambda_r <- lambda_r[ord]
  Umat <- Umat[, ord, drop = FALSE]
  V_mu <- lapply(V_mu, function(z) z[ord])
  V_vecs <- V_vecs[, ord, drop = FALSE]
  var_u <- var_u[ord]
  tau_v <- tau_v[, ord, drop = FALSE]
  c_u <- c_u[, ord, drop = FALSE]
  c_v <- c_v[, ord, drop = FALSE]
  B_hat <- Umat %*% t(V_vecs)

  U_mu <- list(lapply(seq_len(R), function(r) Umat[, r]))
  Sigma_u <- list(lapply(seq_len(R), function(r) diag(var_u[r], N)))

  Y_imputed <- NULL
  if (has_missing) {
    Yi <- Y_obs
    Yi[!mask] <- B_hat[!mask]
    Y_imputed <- array(Yi, dim = dim(Y))
  }

  out <- list(
    B_hat = B_hat, sigma2 = sigma2,
    U_mu = U_mu, V_mu = V_mu,
    Sigma_u = Sigma_u,
    tau_v = tau_v, c_u = c_u, c_v = c_v,
    lambda_r = lambda_r, iterations = it,
    elbo_trace = if(track_elbo) elbo_trace[seq_len(it)] else NULL,
    Y_imputed = Y_imputed,
    obs_mask = if(has_missing) mask else NULL,
    rank = R,
    P_dims = as.integer(N),
    Q_dims = as.integer(Q_dims),
    fitted.values = array(as.vector(B_hat), dim = dim(Y)),
    converged = converged,
    tolerance = tol, max_iter = as.integer(max_iter),
    initialization = "user",
    engine = "identity",
    eb_freeze = as.integer(eb_freeze),
    n_pruned = n_pruned
  )
  class(out) <- "evbtot_fit"
  out
}


.evb_is_identity_design <- function(X, tol = 1e-14) {
  d <- dim(X)
  if (length(d)!=2L || d[1L]!=d[2L])
    return(FALSE)

  N <- d[1L]
  Xm <- matrix(as.vector(X), nrow = N)

  dg <- diag(Xm)
  if (max(abs(dg-1))>tol)
    return(FALSE)

  off_mass <- sum(abs(Xm)) - sum(abs(dg))
  is.finite(off_mass) && off_mass <= tol
}

evbtot_fast <- function(X, Y, rank, init,
                        obs_mask = NULL,
                        eb_freeze = 0L,
                        max_iter = 100L, tol = 1e-5,
                        track_elbo = FALSE,
                        seed = NULL,
                        verbose = FALSE,
                        engine = c("auto", "identity", "k1", "general", "reference"),
                        sigma2_all_cells = FALSE,
                        prune_gamma = NULL,
                        shared_scales = FALSE) {
  engine <- match.arg(engine)

  if (!is.null(seed))
    set.seed(seed)

  K <- length(dim(X))-1L

  if (engine=="auto") {
    if (.evb_is_identity_design(X)) {
      engine <- "identity"
    } else if (K==1L) {
      engine <- "k1"
    } else {
      engine <- "general"
    }
  }

  if ((sigma2_all_cells || !is.null(prune_gamma)) && engine!="identity")
    stop("sigma2_all_cells and prune_gamma are available only for the identity design", call. = FALSE)
  if (shared_scales && engine=="reference")
    stop("shared_scales is not available for the reference engine", call. = FALSE)

  if (engine=="identity") {
    return(evbtot_decomp_identity(
      Y, rank = rank, init = init,
      obs_mask = obs_mask,
      eb_freeze = eb_freeze,
      max_iter = max_iter, tol = tol,
      track_elbo = track_elbo,
      verbose = verbose,
      sigma2_all_cells = sigma2_all_cells,
      prune_gamma = prune_gamma,
      shared_scales = shared_scales
    ))
  }

  if (engine=="k1") {
    return(evbtot_k1(
      X, Y, rank = rank, init = init,
      obs_mask = obs_mask,
      eb_freeze = eb_freeze,
      max_iter = max_iter, tol = tol,
      track_elbo = track_elbo,
      verbose = verbose,
      shared_scales = shared_scales
    ))
  }

  if (engine=="general") {
    return(evbtot_general_cached(
      X, Y, rank = rank, init = init,
      obs_mask = obs_mask,
      eb_freeze = eb_freeze,
      max_iter = max_iter, tol = tol,
      track_elbo = track_elbo,
      verbose = verbose,
      shared_scales = shared_scales
    ))
  }

  evbtot(
    X, Y, rank = rank,
    init = init,
    obs_mask = obs_mask,
    eb_freeze = eb_freeze,
    max_iter = max_iter,
    tol = tol,
    masked = FALSE,
    track_elbo = track_elbo,
    seed = seed,
    verbose = verbose
  )
}

