# Simulation data generation

# CP coefficient
simulate_cp_coefficient <- function(P_dims, Q_dims, rank,
                                    component_strengths = NULL,
                                    decay = 0.8, seed = NULL) {
  P_dims <- as.integer(P_dims); Q_dims <- as.integer(Q_dims); rank <- as.integer(rank)
  if (any(P_dims < 1L) || any(Q_dims < 1L) || rank < 1L)
    stop("Dimensions and rank must be positive", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  if (is.null(component_strengths)) component_strengths <- decay^(0:(rank - 1L))
  if (length(component_strengths) != rank || any(component_strengths < 0))
    stop("component_strengths must be nonnegative and have length rank", call. = FALSE)
  unit_columns <- function(d) {
    M <- matrix(stats::rnorm(d * rank), d, rank)
    sweep(M, 2L, pmax(sqrt(colSums(M^2)), 1e-12), "/")
  }
  U <- lapply(P_dims, unit_columns); V <- lapply(Q_dims, unit_columns)
  U[[1]] <- sweep(U[[1]], 2L, component_strengths, "*")
  kron_list <- function(vecs) {
    out <- as.vector(vecs[[1]])
    if (length(vecs) > 1L) for (j in 2:length(vecs)) out <- kronecker(vecs[[j]], out)
    out
  }
  B <- matrix(0, prod(P_dims), prod(Q_dims))
  for (r in seq_len(rank)) {
    u <- kron_list(lapply(U, function(M) M[, r]))
    v <- kron_list(lapply(V, function(M) M[, r]))
    B <- B + tcrossprod(u, v)
  }
  list(B = B, B_array = array(as.vector(B), dim = c(P_dims, Q_dims)),
       U = U, V = V, component_strengths = as.numeric(component_strengths),
       P_dims = P_dims, Q_dims = Q_dims, rank = rank)
}

.dg_ar1 <- function(d, rho) rho^abs(outer(seq_len(d), seq_len(d), "-"))
.dg_mode_multiply <- function(A, M, mode) {
  dd <- dim(A); perm <- c(mode, setdiff(seq_along(dd), mode))
  Am <- matrix(aperm(A, perm), nrow = dd[mode])
  out <- M %*% Am
  back <- array(out, dim = c(nrow(M), dd[-mode]))
  aperm(back, order(perm))
}

# regression data
simulate_tot_data <- function(n, P_dims, Q_dims, rank, snr,
                              decay = 0.8,
                              predictor = c("iid", "ar1"), rho_x = 0.5,
                              error = c("gaussian", "t", "response_ar1"),
                              error_df = 5, rho_y = 0.5,
                              seed = NULL) {
  predictor <- match.arg(predictor); error <- match.arg(error)
  if (!is.null(seed)) set.seed(seed)
  truth <- simulate_cp_coefficient(P_dims, Q_dims, rank, decay = decay,
                                   seed = if (is.null(seed)) NULL else seed + 1L)
  X <- array(stats::rnorm(n * prod(P_dims)), dim = c(n, P_dims))
  if (predictor == "ar1") {
    for (k in seq_along(P_dims))
      X <- .dg_mode_multiply(X, t(chol(.dg_ar1(P_dims[k], rho_x))), k + 1L)
  }
  Xmat <- matrix(as.vector(X), nrow = n)
  signal <- Xmat %*% truth$B
  E <- array(stats::rnorm(n * prod(Q_dims)), dim = c(n, Q_dims))
  if (error == "t") {
    E <- array(stats::rt(n * prod(Q_dims), df = error_df) /
                 sqrt(error_df / (error_df - 2)), dim = c(n, Q_dims))
  } else if (error == "response_ar1") {
    for (l in seq_along(Q_dims))
      E <- .dg_mode_multiply(E, t(chol(.dg_ar1(Q_dims[l], rho_y))), l + 1L)
  }
  Emat <- matrix(as.vector(E), nrow = n)
  sigma <- sqrt(mean(signal^2) / snr)
  Ymat <- signal + sigma * Emat
  list(X = X, Y = array(as.vector(Ymat), dim = c(n, Q_dims)),
       signal = array(as.vector(signal), dim = c(n, Q_dims)),
       sigma = sigma, B = truth$B, B_array = truth$B_array,
       U = truth$U, V = truth$V,
       component_strengths = truth$component_strengths,
       P_dims = as.integer(P_dims), Q_dims = as.integer(Q_dims),
       rank = as.integer(rank), snr = snr)
}

# missingness
make_observation_mask <- function(Y, missing_fraction,
                                  type = c("mcar", "fiber"),
                                  fiber_mode = length(dim(Y)) - 1L,
                                  seed = NULL) {
  type <- match.arg(type)
  if (missing_fraction < 0 || missing_fraction >= 1)
    stop("missing_fraction must lie in [0,1)", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  dd <- dim(Y); mask <- array(TRUE, dim = dd)
  if (type == "mcar") {
    mask[] <- stats::runif(length(mask)) > missing_fraction
  } else {
    L <- length(dd) - 1L
    fiber_mode <- as.integer(fiber_mode)
    if (fiber_mode < 1L || fiber_mode > L) stop("invalid fiber_mode", call. = FALSE)
    actual_mode <- fiber_mode + 1L
    other <- setdiff(seq_along(dd), actual_mode)
    grid <- as.matrix(expand.grid(lapply(dd[other], seq_len)))
    n_remove <- floor(nrow(grid) * missing_fraction)
    if (n_remove > 0L) {
      chosen <- sample.int(nrow(grid), n_remove)
      for (ii in chosen) {
        idx <- vector("list", length(dd)); idx[[actual_mode]] <- seq_len(dd[actual_mode])
        for (j in seq_along(other)) idx[[other[j]]] <- grid[ii, j]
        mask <- do.call(`[<-`, c(list(mask), idx, list(value = FALSE)))
      }
    }
  }
  if (!any(mask)) mask[sample.int(length(mask), 1L)] <- TRUE
  mask
}

# truth-near start used in simulations only
make_simulation_start <- function(truth, fitted_rank,
                                  perturbation = 0.05,
                                  extra_strength = 0.05,
                                  seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  U0 <- truth$U; V0 <- truth$V
  r0 <- ncol(U0[[1]]); fitted_rank <- as.integer(fitted_rank)
  if (fitted_rank < r0) stop("fitted_rank must be at least the truth rank", call. = FALSE)
  normalize <- function(v) v / max(sqrt(sum(v^2)), 1e-12)
  strengths <- truth$component_strengths
  U <- lapply(seq_along(U0), function(k) matrix(0, nrow(U0[[k]]), fitted_rank))
  V <- lapply(seq_along(V0), function(l) matrix(0, nrow(V0[[l]]), fitted_rank))
  for (r in seq_len(r0)) {
    for (k in seq_along(U)) U[[k]][, r] <- normalize(U0[[k]][, r] + perturbation * stats::rnorm(nrow(U[[k]])))
    for (l in seq_along(V)) V[[l]][, r] <- normalize(V0[[l]][, r] + perturbation * stats::rnorm(nrow(V[[l]])))
    U[[1]][, r] <- U[[1]][, r] * strengths[r]
  }
  if (fitted_rank > r0) {
    for (r in (r0 + 1L):fitted_rank) {
      for (k in seq_along(U)) U[[k]][, r] <- normalize(stats::rnorm(nrow(U[[k]])))
      for (l in seq_along(V)) V[[l]][, r] <- normalize(stats::rnorm(nrow(V[[l]])))
      U[[1]][, r] <- U[[1]][, r] * strengths[1] * extra_strength
    }
  }
  list(U = U, V = V)
}

identity_design <- function(n) array(diag(as.integer(n)), dim = c(as.integer(n), as.integer(n)))
