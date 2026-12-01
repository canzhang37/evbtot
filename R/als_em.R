# ALS-EM for missing tensor responses

# EM outer loop, ALS inner loop
als_em <- function(X, Y, rank, obs_mask = NULL, init = NULL,
                   max_em = 20L, max_iter = 100L,
                   tol = 1e-6, em_tol = 1e-4,
                   seed = 1L, verbose = FALSE) {
  .tot_validate(X, Y, rank)
  N <- dim(X)[1]; P_dims <- dim(X)[-1]; Q_dims <- dim(Y)[-1]
  K <- length(P_dims); L <- length(Q_dims); rank <- as.integer(rank)
  Xmat <- matrix(as.vector(X), nrow = N)
  Ym <- matrix(as.vector(Y), nrow = N)
  if (is.null(obs_mask)) obs_mask <- !is.na(Ym)
  obs <- matrix(as.logical(obs_mask), nrow = N)
  if (!identical(dim(obs), dim(Ym))) stop("obs_mask has incompatible dimensions", call. = FALSE)
  if (!all(is.finite(Ym[obs]))) stop("Observed responses must be finite", call. = FALSE)

  kron_list <- function(vecs) {
    out <- as.vector(vecs[[1]])
    if (length(vecs) > 1L) for (j in 2:length(vecs)) out <- kronecker(vecs[[j]], out)
    out
  }
  precompute_unfold <- function() {
    lapply(seq_len(K), function(k) {
      perm <- c(1L, k + 1L, setdiff(seq_len(K + 1L), c(1L, k + 1L)))
      array(aperm(X, perm), dim = c(N, P_dims[k], prod(P_dims[-k])))
    })
  }
  Xunf <- precompute_unfold()
  vec_W <- function(Xk, u, k) {
    rest <- setdiff(seq_len(K), k)
    if (!length(rest)) return(matrix(Xk, nrow = N, ncol = P_dims[k]))
    kv <- kron_list(lapply(rest, function(j) u[[j]]))
    matrix(matrix(Xk, nrow = N * P_dims[k]) %*% kv, nrow = N)
  }
  vec_Z <- function(Rm, v, l) {
    if (L == 1L) return(Rm)
    rest <- setdiff(seq_len(L), l)
    kv <- kron_list(lapply(rest, function(j) v[[j]]))
    Ra <- array(Rm, dim = c(N, Q_dims))
    perm <- c(1L, l + 1L, setdiff(2:(L + 1L), l + 1L))
    Rp <- aperm(Ra, perm)
    matrix(matrix(Rp, nrow = N * Q_dims[l]) %*% kv, nrow = N)
  }
  build_B <- function(U, V) {
    Uk <- vapply(seq_len(rank), function(r) kron_list(lapply(U, function(A) A[, r])),
                 numeric(prod(P_dims)))
    Vk <- vapply(seq_len(rank), function(r) kron_list(lapply(V, function(A) A[, r])),
                 numeric(prod(Q_dims)))
    list(B = Uk %*% t(Vk), Uk = Uk, Vk = Vk)
  }
  make_start <- function() {
    if (!is.null(init)) return(.tot_init(P_dims, Q_dims, rank, seed, init))
    .tot_init(P_dims, Q_dims, rank, seed, NULL)
  }
  complete_fit <- function(Yfill, start) {
    U <- lapply(start$U, as.matrix); V <- lapply(start$V, as.matrix)
    b <- build_B(U, V); Uk <- b$Uk; Vk <- b$Vk
    Ahat <- Xmat %*% Uk
    old <- Inf; converged <- FALSE
    for (it in seq_len(max_iter)) {
      for (r in seq_len(rank)) {
        oth <- setdiff(seq_len(rank), r)
        Rm <- if (length(oth)) Yfill - Ahat[, oth, drop = FALSE] %*% t(Vk[, oth, drop = FALSE]) else Yfill
        vr <- Vk[, r]
        for (k in seq_len(K)) {
          W <- vec_W(Xunf[[k]], lapply(U, function(A) A[, r]), k)
          G <- crossprod(W) * sum(vr^2)
          rhs <- crossprod(W, as.vector(Rm %*% vr))
          U[[k]][, r] <- as.vector(solve(G + diag(1e-8, P_dims[k]), rhs))
        }
        Uk[, r] <- kron_list(lapply(U, function(A) A[, r]))
        Ahat[, r] <- as.vector(Xmat %*% Uk[, r])
      }
      for (r in seq_len(rank)) {
        oth <- setdiff(seq_len(rank), r)
        Rm <- if (length(oth)) Yfill - Ahat[, oth, drop = FALSE] %*% t(Vk[, oth, drop = FALSE]) else Yfill
        a <- Ahat[, r]; a2 <- sum(a^2)
        for (l in seq_len(L)) {
          Z <- vec_Z(Rm, lapply(V, function(A) A[, r]), l)
          rest_norm <- if (L == 1L) 1 else prod(vapply(setdiff(seq_len(L), l),
            function(j) sum(V[[j]][, r]^2), numeric(1)))
          den <- a2 * rest_norm
          if (den > 1e-12) V[[l]][, r] <- colSums(a * Z) / den
        }
        Vk[, r] <- kron_list(lapply(V, function(A) A[, r]))
      }
      B <- Uk %*% t(Vk)
      loss <- sum((Yfill - Xmat %*% B)^2)
      rel <- abs(loss - old) / max(abs(old), 1e-12)
      if (is.finite(rel) && rel < tol) { converged <- TRUE; break }
      old <- loss
    }
    list(U = U, V = V, B_hat = Uk %*% t(Vk), iterations = it, converged = converged, loss = loss)
  }

  start <- make_start()
  Yfill <- Ym
  col_mean <- colMeans(replace(Ym, !obs, NA_real_), na.rm = TRUE)
  col_mean[!is.finite(col_mean)] <- 0
  for (j in seq_len(ncol(Ym))) Yfill[!obs[, j], j] <- col_mean[j]
  fit <- complete_fit(Yfill, start)
  old_imp <- Yfill[!obs]
  em_converged <- FALSE
  for (em in seq_len(max_em)) {
    pred <- Xmat %*% fit$B_hat
    Yfill <- Ym; Yfill[!obs] <- pred[!obs]
    delta <- sqrt(sum((Yfill[!obs] - old_imp)^2)) / max(sqrt(sum(old_imp^2)), 1e-12)
    fit <- complete_fit(Yfill, list(U = fit$U, V = fit$V))
    if (verbose) cat(sprintf("ALS-EM cycle %d, imputation change %.6g\n", em, delta))
    old_imp <- Yfill[!obs]
    if (is.finite(delta) && delta < em_tol) { em_converged <- TRUE; break }
  }
  pred <- Xmat %*% fit$B_hat
  Yimp <- Ym; Yimp[!obs] <- pred[!obs]
  strengths <- vapply(seq_len(rank), function(r)
    prod(vapply(fit$U, function(M) sqrt(sum(M[, r]^2)), numeric(1))) *
      prod(vapply(fit$V, function(M) sqrt(sum(M[, r]^2)), numeric(1))), numeric(1))
  ord <- order(strengths, decreasing = TRUE)
  fit$U <- lapply(fit$U, function(M) M[, ord, drop = FALSE])
  fit$V <- lapply(fit$V, function(M) M[, ord, drop = FALSE])
  fit$lambda_r <- strengths[ord]
  b <- build_B(fit$U, fit$V); fit$B_hat <- b$B
  fit$Y_imputed <- array(as.vector(Yimp), dim = dim(Y))
  fit$obs_mask <- obs; fit$rank <- rank; fit$P_dims <- as.integer(P_dims)
  fit$Q_dims <- as.integer(Q_dims); fit$em_iterations <- em
  fit$em_converged <- em_converged; fit$call <- match.call()
  class(fit) <- "als_em_fit"
  fit
}

predict.als_em_fit <- function(object, newdata, ...) {
  N <- dim(newdata)[1]
  pred <- matrix(as.vector(newdata), nrow = N) %*% object$B_hat
  array(as.vector(pred), dim = c(N, object$Q_dims))
}

coef.als_em_fit <- function(object, type = c("array", "matrix"), ...) {
  type <- match.arg(type)
  if (type == "matrix") return(object$B_hat)
  array(as.vector(object$B_hat), dim = c(object$P_dims, object$Q_dims))
}

print.als_em_fit <- function(x, ...) {
  cat("ALS-EM missing-response fit\n")
  cat("  rank:", x$rank, "\n")
  cat("  EM cycles:", x$em_iterations, "\n")
  cat("  component strengths:", paste(format(x$lambda_r, digits = 4), collapse = ", "), "\n")
  invisible(x)
}

summary.als_em_fit <- function(object, ...) {
  list(rank = object$rank, em_iterations = object$em_iterations,
       em_converged = object$em_converged,
       component_strengths = object$lambda_r)
}
