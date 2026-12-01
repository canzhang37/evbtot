# EVBTOT core engine and fixed-rank interface
# Can Zhang, zhan8639@umn.edu

fro <- function(M) sqrt(sum(M^2))

safe_normalize <- function(v) {
  v <- as.vector(v)
  nrm <- sqrt(sum(v^2))
  if (!is.finite(nrm) || nrm < 1e-12) {
    v <- rnorm(length(v))
    nrm <- sqrt(sum(v^2))
  }
  v / nrm
}

solve_spd <- function(A, B = NULL) {
  R <- chol(A)
  if (is.null(B)) return(chol2inv(R))
  backsolve(R, forwardsolve(t(R), B))
}

tr_mat <- function(A) sum(diag(A))

# tensor operations

tensor_mode_vec_prod <- function(A, v, mode) {
  v <- as.vector(v)
  dims <- dim(A)
  if (is.null(dims)) return(as.numeric(sum(A * v)))
  m <- length(dims)
  if (m == 1) return(as.numeric(sum(A * v)))
  perm <- c(mode, setdiff(seq_len(m), mode))
  A_mat <- matrix(aperm(A, perm), nrow = dims[mode])
  res <- crossprod(v, A_mat)
  res_dim <- dims[-mode]
  if (length(res_dim) == 0L) return(as.numeric(res))
  if (length(res_dim) == 1L) return(as.vector(res))
  array(res, dim = res_dim)
}

tensor_mode_mat_prod <- function(A, M, mode) {
  dims <- dim(A)
  if (is.null(dims)) return(as.vector(M %*% A))
  m <- length(dims)
  if (m == 1) return(as.vector(M %*% as.vector(A)))
  perm <- c(mode, setdiff(seq_len(m), mode))
  A_mat <- matrix(aperm(A, perm), nrow = dims[mode])
  res_mat <- M %*% A_mat
  new_dims <- c(nrow(M), dims[-mode])
  if (length(new_dims) == 1) return(as.vector(res_mat))
  aperm(array(res_mat, dim = new_dims), match(seq_len(m), perm))
}

build_cp_tensor <- function(vec_list) {
  L <- length(vec_list)
  dims <- vapply(vec_list, length, integer(1))
  if (L == 1) return(array(vec_list[[1]], dim = dims[1]))
  arr <- as.vector(vec_list[[1]])
  for (l in 2:L) arr <- outer(arr, as.vector(vec_list[[l]]))
  array(arr, dim = dims)
}

mode_unfold <- function(A, mode) {
  dims <- dim(A)
  if (is.null(dims)) return(matrix(A, nrow = length(A)))
  m <- length(dims)
  if (m == 1) return(matrix(A, nrow = length(A)))
  perm <- c(mode, setdiff(seq_len(m), mode))
  matrix(aperm(A, perm), nrow = dims[mode])
}

kronecker_list <- function(vec_list) {
  res <- as.vector(vec_list[[1]])
  if (length(vec_list) >= 2) {
    for (j in 2:length(vec_list)) res <- kronecker(as.vector(vec_list[[j]]), res)
  }
  res
}

kronecker_list_mat <- function(mat_list) {
  res <- mat_list[[1]]
  if (length(mat_list) >= 2) {
    for (j in 2:length(mat_list)) res <- kronecker(mat_list[[j]], res)
  }
  res
}

compute_B_from_factors <- function(U_mu, V_mu, P_dims, Q_dims) {
  K <- length(P_dims)
  L <- length(Q_dims)
  R <- length(U_mu[[1]])
  B <- matrix(0, prod(P_dims), prod(Q_dims))
  for (r in 1:R) {
    U_r <- lapply(1:K, function(k) U_mu[[k]][[r]])
    V_r <- lapply(1:L, function(l) V_mu[[l]][[r]])
    B <- B + kronecker_list(U_r) %*% t(kronecker_list(V_r))
  }
  B
}

# posterior moments

C_V_r <- function(V_mu, tau_v, Q_dims, r) {
  L <- length(Q_dims)
  prod(vapply(1:L, function(l) sum(V_mu[[l]][[r]]^2) + Q_dims[l] * tau_v[l, r], numeric(1)))
}

C_V_r_minus_l <- function(V_mu, tau_v, Q_dims, r, l) {
  L <- length(Q_dims)
  if (L == 1) return(1)
  idx <- setdiff(1:L, l)
  prod(vapply(idx, function(j) sum(V_mu[[j]][[r]]^2) + Q_dims[j] * tau_v[j, r], numeric(1)))
}

Vhat_inner <- function(V_mu, f, g) {
  L <- length(V_mu)
  prod(vapply(1:L, function(l) sum(V_mu[[l]][[f]] * V_mu[[l]][[g]]), numeric(1)))
}

# vectorized contractions

precompute_X_unfold <- function(X, P_dims) {
  K <- length(P_dims)
  N <- dim(X)[1]
  out <- vector("list", K)
  for (k in 1:K) {
    perm <- c(1L, k + 1L, setdiff(2:(K + 1L), k + 1L))
    X_perm <- aperm(X, perm)
    out[[k]] <- array(X_perm, dim = c(N, P_dims[k], prod(P_dims[-k])))
  }
  out
}

vec_a_hat <- function(X_mat, U_mu, K, r) {
  kron_u <- kronecker_list(lapply(1:K, function(k) U_mu[[k]][[r]]))
  as.vector(X_mat %*% kron_u)
}

vec_d <- function(X_mat, U_mu, Sigma_u, K, r) {
  N      <- nrow(X_mat)
  P_dims <- sapply(1:K, function(k) nrow(Sigma_u[[k]][[r]]))
  Su_list <- lapply(1:K, function(k) Sigma_u[[k]][[r]] + tcrossprod(U_mu[[k]][[r]]))
  T <- array(X_mat, c(N, P_dims))
  for (k in 1:K) {
    Sk <- Su_list[[k]]; Pk <- P_dims[k]; d_T <- dim(T); n_total <- prod(d_T)
    mode_k1  <- k + 1L; all_modes <- seq_along(d_T)
    perm_fwd <- c(1L, mode_k1, setdiff(all_modes, c(1L, mode_k1)))
    T_perm   <- aperm(T, perm_fwd)
    T_mat    <- matrix(aperm(T_perm, c(2L, 1L, seq_along(d_T)[-(1:2)])), Pk, n_total / Pk)
    T_mat2   <- Sk %*% T_mat
    T_perm2  <- aperm(array(T_mat2, c(Pk, d_T[-mode_k1])), c(2L, 1L, seq_along(d_T)[-(1:2)]))
    T        <- aperm(T_perm2, order(perm_fwd))
  }
  X_arr <- array(X_mat, c(N, P_dims))
  rowSums(matrix(X_arr * T, N, prod(P_dims)))
}

vec_W <- function(Xk_3d, U_mu, K, k, r) {
  minus_k <- setdiff(1:K, k)
  if (length(minus_k) == 0L) {
    return(matrix(Xk_3d, nrow = dim(Xk_3d)[1], ncol = dim(Xk_3d)[2]))
  }
  kron_vec <- kronecker_list(lapply(minus_k, function(j) U_mu[[j]][[r]]))
  N  <- dim(Xk_3d)[1]
  Pk <- dim(Xk_3d)[2]
  Xk_2d <- matrix(Xk_3d, nrow = N * Pk)
  W_flat <- Xk_2d %*% kron_vec
  matrix(W_flat, nrow = N, ncol = Pk)
}

vec_W_vecs <- function(Xk_3d, u_list, K, k) {
  minus_k <- setdiff(1:K, k)
  if (length(minus_k) == 0L) {
    return(matrix(Xk_3d, nrow = dim(Xk_3d)[1], ncol = dim(Xk_3d)[2]))
  }
  kron_vec <- kronecker_list(lapply(minus_k, function(j) u_list[[j]]))
  N  <- dim(Xk_3d)[1]
  Pk <- dim(Xk_3d)[2]
  Xk_2d <- matrix(Xk_3d, nrow = N * Pk)
  W_flat <- Xk_2d %*% kron_vec
  matrix(W_flat, nrow = N, ncol = Pk)
}

vec_sum_M <- function(Xk_3d, Su_list, K, k) {
  N   <- dim(Xk_3d)[1]
  Pk  <- dim(Xk_3d)[2]
  Pmk <- dim(Xk_3d)[3]
  minus_k <- setdiff(1:K, k)
  if (length(minus_k) == 0L) {
    Xk_2d <- matrix(Xk_3d, nrow = N, ncol = Pk)
    return(crossprod(Xk_2d))
  }
  Kron_mk <- kronecker_list_mat(lapply(minus_k, function(j) Su_list[[j]]))
  Xk_2d <- matrix(Xk_3d, nrow = N * Pk, ncol = Pmk)
  T_2d <- Xk_2d %*% Kron_mk
  T_arr <- array(T_2d, dim = c(N, Pk, Pmk))
  T_inter  <- matrix(aperm(T_arr,  c(1L, 3L, 2L)), nrow = N * Pmk, ncol = Pk)
  Xk_inter <- matrix(aperm(Xk_3d, c(1L, 3L, 2L)), nrow = N * Pmk, ncol = Pk)
  M <- crossprod(T_inter, Xk_inter)
  (M + t(M)) / 2
}

vec_z <- function(R_mat_r, V_mu, Q_dims, L, l, r) {
  N  <- nrow(R_mat_r)
  Ql <- Q_dims[l]
  if (L == 1) return(R_mat_r)
  minus_l <- setdiff(1:L, l)
  kron_vec <- kronecker_list(lapply(minus_l, function(j) V_mu[[j]][[r]]))
  Qml <- prod(Q_dims[-l])
  R_arr <- array(R_mat_r, dim = c(N, Q_dims))
  perm <- c(1L, l + 1L, setdiff(2:(L + 1L), l + 1L))
  R_perm <- aperm(R_arr, perm)
  Rl_3d <- array(R_perm, dim = c(N, Ql, Qml))
  Rl_2d <- matrix(Rl_3d, nrow = N * Ql, ncol = Qml)
  z_flat <- Rl_2d %*% kron_vec
  matrix(z_flat, nrow = N, ncol = Ql)
}

vec_Yz_vecs <- function(M_mat, v_list, Q_dims, l) {
  L  <- length(Q_dims)
  N  <- nrow(M_mat)
  Ql <- Q_dims[l]
  if (L == 1) return(M_mat)
  minus_l <- setdiff(1:L, l)
  kron_vec <- kronecker_list(lapply(minus_l, function(j) v_list[[j]]))
  Qml <- prod(Q_dims[-l])
  M_arr <- array(M_mat, dim = c(N, Q_dims))
  perm <- c(1L, l + 1L, setdiff(2:(L + 1L), l + 1L))
  M_perm <- aperm(M_arr, perm)
  Ml_3d <- array(M_perm, dim = c(N, Ql, Qml))
  Ml_2d <- matrix(Ml_3d, nrow = N * Ql, ncol = Qml)
  z_flat <- Ml_2d %*% kron_vec
  matrix(z_flat, nrow = N, ncol = Ql)
}

# same as vec_Yz_vecs(), in two steps
.yz_unfold <- function(M_mat, Q_dims, l) {
  L <- length(Q_dims)
  if (L == 1) return(NULL)
  N <- nrow(M_mat)
  perm <- c(1L, l + 1L, setdiff(2:(L + 1L), l + 1L))
  matrix(aperm(array(M_mat, dim = c(N, Q_dims)), perm),
         nrow = N * Q_dims[l], ncol = prod(Q_dims[-l]))
}

.yz_apply <- function(Ml_2d, M_mat, v_list, Q_dims, l) {
  if (length(Q_dims) == 1) return(M_mat)
  kron_vec <- kronecker_list(v_list[-l])
  matrix(Ml_2d %*% kron_vec, nrow = nrow(M_mat), ncol = Q_dims[l])
}

# tournament start

init_tournament <- function(X_mat, Y_mat, X_unfold, P_dims, Q_dims, R,
                            n_candidates = 50, n_finalists = 5,
                            warm_iter = 2, full_iter = 10) {
  K <- length(P_dims)
  L <- length(Q_dims)
  N <- nrow(X_mat)

  U_mu <- lapply(1:K, function(k) vector("list", R))
  V_mu <- lapply(1:L, function(l) vector("list", R))
  Yr_mat <- Y_mat                        # residual (deflated after each r)

  for (r in 1:R) {
    candidates <- vector("list", n_candidates)
    scores <- numeric(n_candidates)
    # the residual is fixed for component r, so unfold it once
    Yr_unf <- lapply(1:L, function(l) .yz_unfold(Yr_mat, Q_dims, l))

    for (cand in 1:n_candidates) {
      u <- lapply(P_dims, function(d) safe_normalize(rnorm(d)))
      v <- lapply(Q_dims, function(d) safe_normalize(rnorm(d)))

      for (iter in 1:warm_iter) {
        kron_v <- kronecker_list(v)
        b_vec <- as.vector(Yr_mat %*% kron_v)

        for (k in 1:K) {
          W <- vec_W_vecs(X_unfold[[k]], u, K, k)    # N x P_k
          grad <- as.vector(crossprod(W, b_vec))      # P_k
          u[[k]] <- safe_normalize(grad)
        }

        kron_u <- kronecker_list(u)
        a_vec <- as.vector(X_mat %*% kron_u)

        for (l in 1:L) {
          Z <- .yz_apply(Yr_unf[[l]], Yr_mat, v, Q_dims, l)   # N x Q_l
          grad <- as.vector(crossprod(Z, a_vec))      # Q_l
          v[[l]] <- safe_normalize(grad)
        }
      }

      kron_u <- kronecker_list(u)
      kron_v <- kronecker_list(v)
      a_vec <- as.vector(X_mat %*% kron_u)
      b_vec <- as.vector(Yr_mat %*% kron_v)
      scores[cand] <- sum(abs(a_vec * b_vec))
      candidates[[cand]] <- list(u = u, v = v)
    }

    top <- order(scores, decreasing = TRUE)[1:min(n_finalists, n_candidates)]
    best_sc <- -Inf
    best_u <- best_v <- NULL

    for (idx in top) {
      u <- candidates[[idx]]$u
      v <- candidates[[idx]]$v

      for (iter in 1:(full_iter - warm_iter)) {
        kron_v <- kronecker_list(v)
        b_vec <- as.vector(Yr_mat %*% kron_v)
        for (k in 1:K) {
          W <- vec_W_vecs(X_unfold[[k]], u, K, k)
          grad <- as.vector(crossprod(W, b_vec))
          u[[k]] <- safe_normalize(grad)
        }
        kron_u <- kronecker_list(u)
        a_vec <- as.vector(X_mat %*% kron_u)
        for (l in 1:L) {
          Z <- .yz_apply(Yr_unf[[l]], Yr_mat, v, Q_dims, l)
          grad <- as.vector(crossprod(Z, a_vec))
          v[[l]] <- safe_normalize(grad)
        }
      }

      kron_u <- kronecker_list(u)
      kron_v <- kronecker_list(v)
      a_vec <- as.vector(X_mat %*% kron_u)
      b_vec <- as.vector(Yr_mat %*% kron_v)
      sc <- sum(abs(a_vec * b_vec))
      if (sc > best_sc) { best_sc <- sc; best_u <- u; best_v <- v }
    }

    kron_u <- kronecker_list(best_u)
    kron_v <- kronecker_list(best_v)
    a_vec <- as.vector(X_mat %*% kron_u)
    b_vec <- as.vector(Yr_mat %*% kron_v)
    num <- sum(a_vec * b_vec)
    den <- sum(a_vec^2)
    scale <- num / max(den, 1e-12)
    for (k in 1:K) U_mu[[k]][[r]] <- best_u[[k]]
    for (l in 1:L) V_mu[[l]][[r]] <- best_v[[l]]

    Yr_mat <- Yr_mat - scale * tcrossprod(a_vec, kron_v)
  }

  list(U = U_mu, V = V_mu)
}

# ELBO

compute_elbo <- function(Y_mat, a_hat, d_mat, V_vecs, V_mu,
                         U_mu, Sigma_u, tau_v, c_u, c_v,
                         sigma2, P_dims, Q_dims) {
  N <- nrow(Y_mat); Q <- ncol(Y_mat)
  K <- length(P_dims); L <- length(Q_dims); R <- ncol(a_hat)

  # expected RSS: data, cross term, own and pairwise moments
  t1 <- sum(Y_mat^2)
  YV <- Y_mat %*% V_vecs
  t2 <- 2 * sum(a_hat * YV)
  Cvec <- vapply(1:R, function(r) C_V_r(V_mu, tau_v, Q_dims, r), numeric(1))
  t3 <- sum(colSums(d_mat) * Cvec)
  ATA <- crossprod(a_hat)
  Vinner <- outer(1:R, 1:R, Vectorize(function(f, g) Vhat_inner(V_mu, f, g)))
  t4 <- sum(ATA * Vinner) - sum(diag(ATA) * diag(Vinner))
  E_RSS <- t1 - t2 + t3 + t4
  E_loglik <- -N * Q / 2 * log(2 * pi * sigma2) - E_RSS / (2 * sigma2)

  # KL of each Gaussian block from its N(0, c I) prior
  kl_u <- 0
  for (r in 1:R) for (k in 1:K) {
    Pk <- P_dims[k]; cu2 <- c_u[k, r]
    mu <- U_mu[[k]][[r]]; Sig <- Sigma_u[[k]][[r]]
    log_det_Sig <- as.numeric(determinant(Sig, logarithm = TRUE)$modulus)
    kl_u <- kl_u + 0.5 * (tr_mat(Sig)/cu2 + sum(mu^2)/cu2 - Pk + Pk*log(cu2) - log_det_Sig)
  }

  kl_v <- 0
  for (r in 1:R) for (l in 1:L) {
    Ql <- Q_dims[l]; cv2 <- c_v[l, r]
    mu <- V_mu[[l]][[r]]; tv <- tau_v[l, r]
    kl_v <- kl_v + 0.5 * (Ql*tv/cv2 + sum(mu^2)/cv2 - Ql + Ql*log(cv2/tv))
  }

  E_loglik - kl_u - kl_v
}

# CAVI

evb_reference <- function(X, Y, R,
                        max_iter          = 30,
                        conv_thresh       = 1e-5,
                        verbose           = FALSE,
                        init_n_candidates = 50,
                        init_n_finalists  = 5,
                        warm_init         = NULL,
                        track_elbo        = FALSE,
                        fix_sigma2        = FALSE,
                        fix_components    = integer(0),
                        obs_mask          = NULL,
                        eb_freeze         = 0L) {

  dimsX <- dim(X); N <- dimsX[1]; P_dims <- dimsX[-1]; K <- length(P_dims)
  dimsY <- dim(Y);                Q_dims <- dimsY[-1]; L <- length(Q_dims)
  P <- prod(P_dims); Q <- prod(Q_dims)

  X_mat <- matrix(as.vector(X), nrow = N)
  Y_mat <- matrix(as.vector(Y), nrow = N)
  X_unfold <- precompute_X_unfold(X, P_dims)

  has_missing <- !is.null(obs_mask)
  if (has_missing) {
    obs_mask <- matrix(as.logical(obs_mask), nrow = N)   # N x Q
    N_obs    <- sum(obs_mask)
    Y_obs    <- Y_mat
    Y_obs[!obs_mask] <- 0          # original observed values, missing zeroed
    Y_mat    <- Y_obs              # refilled each iteration
  } else {
    N_obs <- N * Q
  }

  if (is.null(warm_init)) {
    inits  <- init_tournament(X_mat, Y_mat, X_unfold, P_dims, Q_dims, R,
                              init_n_candidates, init_n_finalists)
    U_mu <- inits$U; V_mu <- inits$V
  } else {
    U_mu <- warm_init$U_mu; V_mu <- warm_init$V_mu
  }

  if (!is.null(warm_init) && !is.null(warm_init$Sigma_u)) {
    Sigma_u <- warm_init$Sigma_u; tau_v <- warm_init$tau_v
    c_u <- warm_init$c_u; c_v <- warm_init$c_v; sigma2 <- warm_init$sigma2
  } else {
    hyp <- .evb_cold_hyper(P_dims, Q_dims, R, Y_mat, if (has_missing) obs_mask else NULL)
    c_u <- hyp$c_u; c_v <- hyp$c_v; tau_v <- hyp$tau_v
    Sigma_u <- hyp$Sigma_u; sigma2 <- hyp$sigma2
  }

  V_tens <- lapply(1:R, function(r) build_cp_tensor(lapply(1:L, function(l) V_mu[[l]][[r]])))
  V_vecs <- matrix(0, Q, R)
  for (r in 1:R) V_vecs[, r] <- as.vector(V_tens[[r]])

  a_hat <- d_mat <- matrix(0, N, R)
  for (r in 1:R) {
    a_hat[, r] <- vec_a_hat(X_mat, U_mu, K, r)
    d_mat[, r] <- vec_d(X_mat, U_mu, Sigma_u, K, r)
  }

  B_old      <- .evb_start_coef(warm_init, P, Q)
  elbo_trace <- if (track_elbo) numeric(max_iter) else NULL
  free_comp  <- setdiff(seq_len(R), as.integer(fix_components))

  for (it in 1:max_iter) {

    # refill missing responses with the current fit
    if (has_missing) {
      Y_mat            <- Y_obs
      Y_mat[!obs_mask] <- (X_mat %*% B_old)[!obs_mask]
    }

    for (r in 1:R) {
      CrV     <- C_V_r(V_mu, tau_v, Q_dims, r)
      R_mat_r <- if (R == 1L) Y_mat else
        Y_mat - a_hat[, -r, drop = FALSE] %*% t(V_vecs[, -r, drop = FALSE])

      if (r %in% fix_components) next   # skip frozen components

      B_vec   <- as.vector(R_mat_r %*% V_vecs[, r])
      Su_list <- lapply(1:K, function(j) Sigma_u[[j]][[r]] + tcrossprod(U_mu[[j]][[r]]))

      # predictor blocks: 1/c_u + C_v sum_i M_i / sigma2
      for (k in 1:K) {
        Pk    <- P_dims[k]
        W     <- vec_W(X_unfold[[k]], U_mu, K, k, r)
        b_uk  <- as.vector(crossprod(W, B_vec))
        sum_M <- vec_sum_M(X_unfold[[k]], Su_list, K, k)
        A_uk  <- diag(1/c_u[k, r], Pk) + (CrV/sigma2) * sum_M
        Sigma_u[[k]][[r]] <- solve_spd(A_uk)
        U_mu[[k]][[r]]    <- as.vector((1/sigma2) * Sigma_u[[k]][[r]] %*% b_uk)
        Su_list[[k]] <- Sigma_u[[k]][[r]] + tcrossprod(U_mu[[k]][[r]])
      }
      a_hat[, r] <- vec_a_hat(X_mat, U_mu, K, r)
      d_mat[, r] <- vec_d(X_mat, U_mu, Sigma_u, K, r)

      # response blocks: scalar precision
      for (l in 1:L) {
        C_minus    <- C_V_r_minus_l(V_mu, tau_v, Q_dims, r, l)
        tau_v[l, r] <- 1/(1/c_v[l, r] + (C_minus/sigma2)*sum(d_mat[, r]))
        z_mat      <- vec_z(R_mat_r, V_mu, Q_dims, L, l, r)
        V_mu[[l]][[r]] <- as.vector((tau_v[l, r]/sigma2) * crossprod(z_mat, a_hat[, r]))
      }
      V_tens[[r]] <- build_cp_tensor(lapply(1:L, function(l) V_mu[[l]][[r]]))
      V_vecs[, r] <- as.vector(V_tens[[r]])
    }

    # scales and sigma2 fixed for the first eb_freeze iterations
    if (it > eb_freeze) {
      for (r in free_comp) {
        for (k in 1:K) c_u[k, r] <- max((sum(U_mu[[k]][[r]]^2) + tr_mat(Sigma_u[[k]][[r]]))/P_dims[k], 1e-12)
        for (l in 1:L) c_v[l, r] <- max((sum(V_mu[[l]][[r]]^2) + Q_dims[l]*tau_v[l, r])/Q_dims[l], 1e-12)
      }

      # sigma2 is the expected RSS per observed entry
      if (!fix_sigma2) {
        YV   <- Y_mat %*% V_vecs
        Cvec <- vapply(1:R, function(r) C_V_r(V_mu, tau_v, Q_dims, r), numeric(1))
        ATA  <- crossprod(a_hat)
        Vinn <- outer(1:R, 1:R, Vectorize(function(f, g) Vhat_inner(V_mu, f, g)))
        sigma2 <- max((sum(Y_mat^2) - 2*sum(a_hat*YV) +
                       sum(colSums(d_mat)*Cvec) +
                       sum(ATA*Vinn) - sum(diag(ATA)*diag(Vinn))) / N_obs, 1e-12)
      }
    }

    if (track_elbo)
      elbo_trace[it] <- compute_elbo(Y_mat, a_hat, d_mat, V_vecs, V_mu,
                                     U_mu, Sigma_u, tau_v, c_u, c_v, sigma2, P_dims, Q_dims)

    B_hat  <- compute_B_from_factors(U_mu, V_mu, P_dims, Q_dims)
    relchg <- fro(B_hat - B_old) / max(fro(B_old), 1e-12)
    if (verbose) cat("iter", it, "sigma2", round(sigma2, 6), "relchg", round(relchg, 8), "\n")
    # the first EB step moved the factors with frozen values,
    # so test the change from the next iteration
    converged <- relchg < conv_thresh && it > eb_freeze + 1L
    if (converged) break
    B_old <- B_hat
  }

  lambda_r <- vapply(1:R, function(r)
    prod(vapply(1:K, function(k) sqrt(sum(U_mu[[k]][[r]]^2)), numeric(1))) *
    prod(vapply(1:L, function(l) sqrt(sum(V_mu[[l]][[r]]^2)), numeric(1))), numeric(1))

  ord <- order(lambda_r, decreasing = TRUE)
  if (!identical(ord, seq_len(R))) {
    lambda_r <- lambda_r[ord]
    U_mu    <- lapply(seq_len(K), function(k) U_mu[[k]][ord])
    V_mu    <- lapply(seq_len(L), function(l) V_mu[[l]][ord])
    Sigma_u <- lapply(seq_len(K), function(k) Sigma_u[[k]][ord])
    tau_v   <- tau_v[, ord, drop = FALSE]
    c_u     <- c_u[,  ord, drop = FALSE]
    c_v     <- c_v[,  ord, drop = FALSE]
    B_hat   <- compute_B_from_factors(U_mu, V_mu, P_dims, Q_dims)
  }

  Y_imputed <- if (has_missing) {
    Yi <- Y_obs
    Yi[!obs_mask] <- (X_mat %*% B_hat)[!obs_mask]
    array(Yi, dim = dimsY)
  } else NULL

  list(B_hat = B_hat, sigma2 = sigma2, U_mu = U_mu, V_mu = V_mu, Sigma_u = Sigma_u,
       tau_v = tau_v, c_u = c_u, c_v = c_v, lambda_r = lambda_r, iterations = it, converged = converged,
       elbo_trace = if(track_elbo) elbo_trace[1:it] else NULL,
       Y_imputed = Y_imputed,
       obs_mask = if(has_missing) obs_mask else NULL)
}

# input handling

# plain vector = one value per sample
.evb_as_array <- function(A) if (is.null(dim(A)) && is.atomic(A)) matrix(A, ncol = 1L) else A

.evb_check_arrays <- function(X, Y, rank) {
  if (!is.array(X) || length(dim(X)) < 2L)
    stop("X must be a vector, matrix or array with the samples first (as.matrix() turns a data frame into one)",
         call. = FALSE)
  if (!is.array(Y) || length(dim(Y)) < 2L)
    stop("Y must be a vector, matrix or array with the samples first", call. = FALSE)
  if (dim(X)[1] != dim(Y)[1])
    stop("X and Y must have the same first dimension", call. = FALSE)
  if (length(rank) != 1L || !is.finite(rank) || rank < 1 || rank != as.integer(rank))
    stop("rank must be a positive integer", call. = FALSE)
  if (!all(is.finite(X)))
    stop("X has NA, NaN, or Inf entries. Missing predictors are not imputed: fill them in first, ",
         "for example with the Y_imputed of evbtot_auto(identity_design(N), X, rank), then fit the regression",
         call. = FALSE)
  invisible(TRUE)
}

.evb_matrix_factors_to_internal <- function(init, P_dims, Q_dims, rank) {
  if (is.null(init$U) || is.null(init$V))
    stop("A factor start must contain U and V", call. = FALSE)
  if (length(init$U) != length(P_dims) || length(init$V) != length(Q_dims))
    stop("Initial factor lists have incompatible numbers of modes", call. = FALSE)
  U <- lapply(seq_along(P_dims), function(k) {
    M <- as.matrix(init$U[[k]])
    if (!identical(dim(M), c(as.integer(P_dims[k]), as.integer(rank))))
      stop("An initial U factor has incompatible dimensions", call. = FALSE)
    lapply(seq_len(rank), function(r) as.vector(M[, r]))
  })
  V <- lapply(seq_along(Q_dims), function(l) {
    M <- as.matrix(init$V[[l]])
    if (!identical(dim(M), c(as.integer(Q_dims[l]), as.integer(rank))))
      stop("An initial V factor has incompatible dimensions", call. = FALSE)
    lapply(seq_len(rank), function(r) as.vector(M[, r]))
  })
  list(U_mu = U, V_mu = V)
}

.evb_random_start <- function(P_dims, Q_dims, rank) {
  U <- lapply(P_dims, function(d) {
    M <- matrix(stats::rnorm(d * rank), d, rank)
    sweep(M, 2L, pmax(sqrt(colSums(M^2)), 1e-12), "/")
  })
  V <- lapply(Q_dims, function(d) {
    M <- matrix(stats::rnorm(d * rank), d, rank)
    sweep(M, 2L, pmax(sqrt(colSums(M^2)), 1e-12), "/")
  })
  .evb_matrix_factors_to_internal(list(U = U, V = V), P_dims, Q_dims, rank)
}

.evb_prepare_mask <- function(Y, obs_mask) {
  N <- dim(Y)[1]
  Q <- prod(dim(Y)[-1])
  Ym <- matrix(as.vector(Y), nrow = N)
  if (is.null(obs_mask) && anyNA(Ym)) obs_mask <- !is.na(Ym)
  if (is.null(obs_mask)) {
    if (!all(is.finite(Ym)))
      stop("Y has Inf entries (mark missing entries with NA or obs_mask)", call. = FALSE)
    return(list(Y = Y, mask = NULL))
  }
  if (length(obs_mask) != N * Q)
    stop("obs_mask must have the same number of entries as Y", call. = FALSE)
  if (anyNA(obs_mask))
    stop("obs_mask has NA entries", call. = FALSE)
  mask <- matrix(as.logical(obs_mask), nrow = N)
  if (!any(mask))
    stop("obs_mask marks no entry as observed", call. = FALSE)
  if (!all(is.finite(Ym[mask])))
    stop("observed entries of Y must be finite (use NA or obs_mask for missing entries)", call. = FALSE)
  Ym[!mask] <- 0
  list(Y = array(as.vector(Ym), dim = dim(Y)), mask = mask)
}

# cold start: weak prior c_u = P_k, small variances,
# sigma2 from the data scale
.evb_cold_hyper <- function(P_dims, Q_dims, R, Y_mat, obs_mask = NULL) {
  K <- length(P_dims); L <- length(Q_dims)
  list(
    c_u = outer(P_dims, rep(1, R)),
    c_v = matrix(1, L, R),
    tau_v = matrix(0.01, L, R),
    Sigma_u = lapply(1:K, function(k) lapply(1:R, function(r) diag(1e-3, P_dims[k]))),
    sigma2 = if (is.null(obs_mask)) max(mean(Y_mat^2), 1e-12)
             else max(mean(Y_mat[obs_mask]^2), 1e-12)
  )
}

# tournament directions plus cold hyperparameters
# (Y zero-filled at missing entries)
.evb_tournament_state <- function(X, Y, mask, rank, candidates, finalists) {
  N <- dim(X)[1]; P_dims <- dim(X)[-1]; Q_dims <- dim(Y)[-1]
  X_mat <- matrix(as.vector(X), nrow = N)
  Y_mat <- matrix(as.vector(Y), nrow = N)
  ini <- init_tournament(X_mat, Y_mat, precompute_X_unfold(X, P_dims),
                         P_dims, Q_dims, rank,
                         as.integer(candidates), as.integer(finalists))
  c(list(U_mu = ini$U, V_mu = ini$V), .evb_cold_hyper(P_dims, Q_dims, rank, Y_mat, mask))
}

# complete warm state from U_mu/V_mu or U/V matrices
.evb_complete_state <- function(init, Y, mask, P_dims, Q_dims, rank) {
  st <- if (!is.null(init$U_mu) && !is.null(init$V_mu)) init
        else .evb_matrix_factors_to_internal(init, P_dims, Q_dims, rank)
  if (is.null(st$Sigma_u)) {
    Y_mat <- matrix(as.vector(Y), nrow = dim(Y)[1])
    st <- c(st[c("U_mu", "V_mu")], .evb_cold_hyper(P_dims, Q_dims, rank, Y_mat, mask))
  }
  st
}

# public interface

tournament_start <- function(X, Y, rank, obs_mask = NULL,
                             init_candidates = 50L, init_finalists = 5L,
                             seed = NULL) {
  X <- .evb_as_array(X); Y <- .evb_as_array(Y)
  .evb_check_arrays(X, Y, rank)
  if (!is.null(seed)) set.seed(seed)
  prepared <- .evb_prepare_mask(Y, obs_mask)
  .evb_tournament_state(X, prepared$Y, prepared$mask, as.integer(rank),
                        init_candidates, init_finalists)
}

evbtot <- function(X, Y, rank, init = c("tournament", "random"), obs_mask = NULL,
                   seed = NULL, verbose = FALSE, control = list(), ...) {
  # the paper's settings, as in evbtot_auto(); masked is set below once the mask is known
  ctl <- .evb_control(control, list(...),
                      list(max_iter = 5000L, tol = 1e-6, eb_freeze = 5L))
  max_iter <- ctl$max_iter; tol <- ctl$tol; eb_freeze <- ctl$eb_freeze; first_stage <- ctl$first_stage
  init_candidates <- ctl$init_candidates; init_finalists <- ctl$init_finalists
  track_elbo <- ctl$track_elbo; engine <- ctl$engine; masked <- ctl$masked
  X <- .evb_as_array(X); Y <- .evb_as_array(Y)
  .evb_check_arrays(X, Y, rank)
  rank <- as.integer(rank)
  if (engine == "identity" && !.evb_is_identity_design(X))
    stop("engine = \"identity\" needs X = identity_design(N)", call. = FALSE)
  if (engine == "k1" && length(dim(X)) != 2L)
    stop("engine = \"k1\" needs a single predictor mode", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  P_dims <- dim(X)[-1]
  Q_dims <- dim(Y)[-1]
  prepared <- .evb_prepare_mask(Y, obs_mask)
  Y_use <- prepared$Y
  mask <- prepared$mask
  if (is.null(masked)) masked <- ctl$masked <- !is.null(mask) && .evb_is_identity_design(X)
  if (masked && (is.null(mask) || !.evb_is_identity_design(X)))
    stop("masked = TRUE needs X = identity_design(N) and missing entries", call. = FALSE)

  warm <- NULL
  if (is.list(init)) {
    init_label <- "user"
    warm <- .evb_complete_state(init, Y_use, mask, P_dims, Q_dims, rank)
  } else {
    init <- match.arg(init)
    init_label <- init
    if (identical(init, "random")) warm <- .evb_random_start(P_dims, Q_dims, rank)
  }

  if (masked) {
    warm <- if (is.null(warm))
      .evb_tournament_state(X, Y_use, mask, rank, init_candidates, init_finalists)
    else .evb_complete_state(warm, Y_use, mask, P_dims, Q_dims, rank)
    ix <- .evb_masked_index(Y_use, mask)
    m <- .evb_masked_fit(Y_use, mask, warm, rank, as.integer(eb_freeze), as.integer(max_iter), tol,
                         as.integer(first_stage), track_elbo, verbose, ix)
    fit <- .evb_masked_as_fit(m, Y_use, mask, tol, max_iter, eb_freeze)
  } else if (engine == "reference") {
    fit <- evb_reference(
      X = X, Y = Y_use, R = rank,
      max_iter = as.integer(max_iter),
      conv_thresh = tol,
      verbose = verbose,
      init_n_candidates = as.integer(init_candidates),
      init_n_finalists = as.integer(init_finalists),
      warm_init = warm,
      track_elbo = track_elbo,
      fix_sigma2 = FALSE,
      fix_components = integer(0),
      obs_mask = mask,
      eb_freeze = as.integer(eb_freeze)
    )
  } else {
    # fast engines need a complete warm state; the tournament
    # uses the same RNG stream as the reference engine
    warm <- if (is.null(warm))
      .evb_tournament_state(X, Y_use, mask, rank, init_candidates, init_finalists)
    else .evb_complete_state(warm, Y_use, mask, P_dims, Q_dims, rank)
    fit <- evbtot_fast(X, Y_use, rank = rank, init = warm,
                       obs_mask = mask,
                       eb_freeze = as.integer(eb_freeze),
                       max_iter = as.integer(max_iter), tol = tol,
                       track_elbo = track_elbo, verbose = verbose,
                       engine = engine)
  }

  N <- dim(X)[1]
  fitted_matrix <- matrix(as.vector(X), nrow = N) %*% fit$B_hat
  fitted_array <- array(as.vector(fitted_matrix), dim = c(N, Q_dims))
  base <- fit[setdiff(names(fit), c("rank", "P_dims", "Q_dims", "fitted.values",
                                    "converged", "tolerance", "max_iter",
                                    "initialization", "eb_freeze", "engine", "call"))]
  out <- c(base, list(
    rank = rank,
    P_dims = as.integer(P_dims),
    Q_dims = as.integer(Q_dims),
    fitted.values = fitted_array,
    converged = fit$converged,
    tolerance = tol,
    max_iter = as.integer(max_iter),
    initialization = init_label,
    eb_freeze = as.integer(eb_freeze),
    engine = if (engine == "reference" && !masked) "reference" else fit$engine,
    control = ctl,
    call = match.call()
  ))
  class(out) <- "evbtot_fit"
  if (!out$converged) .evb_warn_not_converged("evbtot()", max_iter)
  out
}

# basic fit methods

predict.evbtot_fit <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) return(object$fitted.values)
  X <- .evb_as_array(newdata)
  if (!is.array(X) || length(dim(X)) < 2L)
    stop("newdata must be a vector, matrix or array with the samples first", call. = FALSE)
  if (!identical(as.integer(dim(X)[-1]), as.integer(object$P_dims)))
    stop("newdata predictor dimensions do not match the fitted model", call. = FALSE)
  N <- dim(X)[1]
  pred <- matrix(as.vector(X), nrow = N) %*% object$B_hat
  array(as.vector(pred), dim = c(N, object$Q_dims))
}

coef.evbtot_fit <- function(object, type = c("array", "matrix"), ...) {
  type <- match.arg(type)
  if (type == "matrix") return(object$B_hat)
  array(as.vector(object$B_hat), dim = c(object$P_dims, object$Q_dims))
}

fitted.evbtot_fit <- function(object, ...) object$fitted.values

print.evbtot_fit <- function(x, ...) {
  cat("EVBTOT fixed-rank fit\n")
  cat("  rank:", x$rank, "\n")
  cat("  predictor modes:", paste(x$P_dims, collapse = " x "), "\n")
  cat("  response modes:", paste(x$Q_dims, collapse = " x "), "\n")
  cat("  iterations:", x$iterations, "\n")
  cat("  sigma^2:", format(x$sigma2, digits = 5), "\n")
  cat("  component strengths:", paste(format(x$lambda_r, digits = 4), collapse = ", "), "\n")
  invisible(x)
}

summary.evbtot_fit <- function(object, ...) {
  out <- list(
    rank = object$rank,
    predictor_dimensions = object$P_dims,
    response_dimensions = object$Q_dims,
    sigma2 = object$sigma2,
    iterations = object$iterations,
    converged = object$converged,
    component_strengths = object$lambda_r,
    initialization = object$initialization,
    has_missing_response = !is.null(object$obs_mask)
  )
  class(out) <- "summary.evbtot_fit"
  out
}

print.summary.evbtot_fit <- function(x, ...) {
  cat("Summary of EVBTOT fit\n")
  cat("  rank:", x$rank, "\n")
  cat("  predictor dimensions:", paste(x$predictor_dimensions, collapse = " x "), "\n")
  cat("  response dimensions:", paste(x$response_dimensions, collapse = " x "), "\n")
  cat("  initialization:", x$initialization, "\n")
  cat("  iterations:", x$iterations, "\n")
  cat("  converged:", x$converged, "\n")
  cat("  sigma^2:", format(x$sigma2, digits = 6), "\n")
  cat("  component strengths:", paste(format(x$component_strengths, digits = 5), collapse = ", "), "\n")
  invisible(x)
}
