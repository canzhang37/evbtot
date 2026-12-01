# Observed-data ELBO for identity-design fits with missing
# entries (evb_reference() records the completed-array ELBO)

observed_decomp_elbo <- function(Y, mask, fit) {
  N <- dim(Y)[1L]
  if (!isTRUE(all(fit$P_dims == N)) || length(fit$U_mu) != 1L)
    stop("observed_decomp_elbo() needs an identity-design factorization fit", call. = FALSE)
  Ym <- matrix(as.vector(Y), nrow = N)
  M <- if (is.null(mask)) !is.na(Ym) else matrix(as.logical(mask), nrow = N)
  Q_dims <- dim(Y)[-1L]
  # masked fit: one variance per factor entry
  if (!is.null(fit$var_v))
    return(.evb_masked_elbo(.evb_masked_index(Y, M), .evb_masked_state(fit, N, Q_dims))$elbo)
  L <- length(Q_dims)
  R <- fit$rank

  U <- do.call(cbind, fit$U_mu[[1L]])
  Vm <- lapply(fit$V_mu, function(z) do.call(cbind, z))
  Vmean <- .khatri_rao(Vm)

  var_u <- vapply(seq_len(R), function(r) mean(diag(fit$Sigma_u[[1L]][[r]])), numeric(1))
  U2 <- sweep(U^2, 2L, var_u, "+")
  V2 <- .khatri_rao(lapply(seq_len(L), function(l) sweep(Vm[[l]]^2, 2L, fit$tau_v[l, ], "+")))

  meanB <- U %*% t(Vmean)
  secondB <- meanB^2 + U2 %*% t(V2) - (U^2) %*% t(Vmean^2)

  Y0 <- Ym
  Y0[!M] <- 0
  ERSS <- sum((Y0^2 - 2 * Y0 * meanB + secondB)[M])
  nobs <- sum(M)
  Eloglik <- -nobs / 2 * log(2 * pi * fit$sigma2) - ERSS / (2 * fit$sigma2)

  kl_u <- 0
  for (r in seq_len(R)) {
    cu <- fit$c_u[1L, r]; su <- var_u[r]
    kl_u <- kl_u + 0.5 * (N * su / cu + sum(U[, r]^2) / cu - N + N * log(cu) - N * log(su))
  }
  kl_v <- 0
  for (r in seq_len(R)) for (l in seq_len(L)) {
    Ql <- Q_dims[l]; cv <- fit$c_v[l, r]; tv <- fit$tau_v[l, r]
    kl_v <- kl_v + 0.5 * (Ql * tv / cv + sum(Vm[[l]][, r]^2) / cv - Ql + Ql * log(cv / tv))
  }
  Eloglik - kl_u - kl_v
}

# column r = vec of the outer product of the r-th columns
.khatri_rao <- function(mats) {
  R <- ncol(mats[[1L]])
  vapply(seq_len(R), function(r) kronecker_list(lapply(mats, function(M) M[, r])),
         numeric(prod(vapply(mats, nrow, integer(1)))))
}
