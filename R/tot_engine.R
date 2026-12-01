# reduced-rank tensor-on-tensor engine

.tot_outer_vec <- function(vecs) {
  if (!length(vecs)) return(1)
  if (length(vecs)==1L) return(as.vector(vecs[[1L]]))
  out <- as.vector(vecs[[1L]])
  for (j in 2:length(vecs))
    out <- as.vector(outer(out, as.vector(vecs[[j]])))
  out
}

.tot_build_vmat <- function(V, Q_dims, rank) {
  out <- matrix(0, prod(Q_dims), rank)
  for (r in seq_len(rank))
    out[, r] <- .tot_outer_vec(lapply(V, function(A) A[, r]))
  out
}

.tot_build_bmat <- function(U, P_dims, rank) {
  out <- matrix(0, rank, prod(P_dims))
  for (r in seq_len(rank))
    out[r, ] <- .tot_outer_vec(lapply(U, function(A) A[, r]))
  out
}

.tot_balance <- function(U, V, rank) {
  K <- length(U); L <- length(V)
  norms <- matrix(1, K+L, rank)

  for (k in seq_len(K))
    norms[k, ] <- sqrt(colSums(U[[k]]^2))
  for (l in seq_len(L))
    norms[K+l, ] <- sqrt(colSums(V[[l]]^2))

  norms <- pmax(norms, 1e-12)
  target <- apply(norms, 2L, prod)^(1/(K+L))

  for (k in seq_len(K))
    U[[k]] <- sweep(U[[k]], 2L, norms[k, ]/target, "/")
  for (l in seq_len(L))
    V[[l]] <- sweep(V[[l]], 2L, norms[K+l, ]/target, "/")

  list(U = U, V = V)
}

.tot_solve <- function(A, b = NULL) {
  A <- (A+t(A))/2
  p <- nrow(A)
  jitter <- max(mean(abs(diag(A))), 1)*1e-10

  for (j in 0:7) {
    Aj <- A + diag(jitter*10^j, p)
    ans <- tryCatch(if (is.null(b)) solve(Aj) else solve(Aj, b), error = function(e) NULL)
    if (!is.null(ans) && all(is.finite(ans)))
      return(ans)
  }

  stop("A reduced-rank update could not solve its normal equations", call. = FALSE)
}

.tot_validate <- function(X, Y, rank) {
  if (!is.array(X) || length(dim(X))<2L)
    stop("X must be an array", call. = FALSE)
  if (!is.array(Y) || length(dim(Y))<2L)
    stop("Y must be an array", call. = FALSE)
  if (dim(X)[1]!=dim(Y)[1])
    stop("X and Y must have the same first dimension", call. = FALSE)
  if (length(rank)!=1L || rank<1L || rank!=as.integer(rank))
    stop("rank must be a positive integer", call. = FALSE)
  invisible(TRUE)
}

.tot_init <- function(P_dims, Q_dims, rank, seed, init = NULL) {
  if (!is.null(init)) {
    if (is.null(init$U) || is.null(init$V))
      stop("init must contain U and V factor lists", call. = FALSE)

    U <- lapply(init$U, as.matrix)
    V <- lapply(init$V, as.matrix)

    if (length(U)!=length(P_dims) ||
        length(V)!=length(Q_dims) ||
        any(vapply(U, ncol, integer(1))!=rank) ||
        any(vapply(V, ncol, integer(1))!=rank))
      stop("init factors have incompatible dimensions", call. = FALSE)

    return(.tot_balance(U, V, rank))
  }

  set.seed(seed)
  U <- lapply(P_dims, function(d) matrix(stats::rnorm(d*rank), d, rank))
  V <- lapply(Q_dims, function(d) matrix(stats::rnorm(d*rank), d, rank))
  .tot_balance(U, V, rank)
}

.tot_precompute_unfold <- function(X, P_dims) {
  K <- length(P_dims)
  N <- dim(X)[1L]
  lapply(seq_len(K), function(k) {
    perm <- c(1L, k+1L, setdiff(2:(K+1L), k+1L))
    array(aperm(X, perm), dim = c(N, P_dims[k], prod(P_dims[-k])))
  })
}

.tot_vec_W <- function(Xk, u_list, K, k) {
  rest <- setdiff(seq_len(K), k)
  N <- dim(Xk)[1L]
  Pk <- dim(Xk)[2L]

  if (!length(rest))
    return(matrix(Xk, nrow = N, ncol = Pk))

  kv <- .tot_outer_vec(lapply(rest, function(j) u_list[[j]]))
  matrix(matrix(Xk, nrow = N*Pk) %*% kv, nrow = N, ncol = Pk)
}

.tot_engine <- function(X, Y, rank, lambda = 0,
                        max_iter = 200L, tol = 1e-5,
                        seed = 1L, init = NULL,
                        anneal_iter = 0L, anneal_add = 100,
                        verbose = FALSE) {
  .tot_validate(X, Y, rank)

  rank <- as.integer(rank)
  dimsX <- dim(X); dimsY <- dim(Y)
  K <- length(dimsX)-1L
  L <- length(dimsY)-1L
  N <- dimsX[1L]
  P_dims <- dimsX[-1L]
  Q_dims <- dimsY[-1L]

  Xmat <- matrix(as.vector(X), nrow = N)
  Ymat <- matrix(as.vector(Y), nrow = N)
  Xunf <- .tot_precompute_unfold(X, P_dims)

  iv <- .tot_init(P_dims, Q_dims, rank, seed, init)
  U <- iv$U
  V <- iv$V
  Vmat <- .tot_build_vmat(V, Q_dims, rank)
  Bmat <- .tot_build_bmat(U, P_dims, rank)

  Ymats <- vector("list", L)
  for (l in seq_len(L)) {
    perm <- c(l+1L, setdiff(seq_len(L+1L), l+1L))
    Yp <- aperm(Y, perm)
    Qrest <- if (L==1L) 1L else prod(Q_dims[-l])
    Ymats[[l]] <- array(Yp, dim = c(Q_dims[l], N*Qrest))
  }

  obj_hist <- numeric(max_iter)
  lambda_final <- as.numeric(lambda)
  converged <- FALSE

  for (it in seq_len(max_iter)) {
    lam_it <- if (anneal_iter>0L && it<=anneal_iter)
      lambda_final + anneal_add*(anneal_iter-it)/anneal_iter
    else
      lambda_final

    for (k in seq_len(K)) {
      Prest <- if (K==1L) 1L else prod(P_dims[-k])

      B_red <- matrix(1, Prest, rank)
      if (K>1L) {
        for (r in seq_len(rank))
          B_red[, r] <- .tot_outer_vec(lapply(U[-k], function(A) A[, r]))
      }

      # vectorized form of the per-observation X_red loop
      Wlist <- lapply(seq_len(rank), function(r)
        .tot_vec_W(
          Xunf[[k]],
          lapply(U, function(A) A[, r]),
          K, k
        ))
      X_red <- do.call(cbind, Wlist)

      rhs <- numeric(P_dims[k]*rank)
      for (r in seq_len(rank)) {
        idx <- ((r-1L)*P_dims[k]+1L):(r*P_dims[k])
        target <- as.vector(Ymat %*% Vmat[, r])
        rhs[idx] <- as.vector(crossprod(X_red[, idx, drop = FALSE], target))
      }

      gramV <- crossprod(Vmat)
      gramB <- crossprod(B_red)

      penalty <- kronecker(gramV*gramB, lam_it*diag(P_dims[k]))

      normal <- crossprod(X_red) *
        kronecker(gramV, matrix(1, P_dims[k], P_dims[k]))

      Uvec <- .tot_solve(normal+penalty, rhs)
      U[[k]] <- matrix(Uvec, nrow = P_dims[k])
      Bmat <- .tot_build_bmat(U, P_dims, rank)
    }

    for (l in seq_len(L)) {
      Qrest <- if (L==1L) 1L else prod(Q_dims[-l])
      BRmat <- matrix(0, prod(P_dims)*Qrest, rank)
      D <- matrix(0, N*Qrest, rank)

      for (r in seq_len(rank)) {
        vecs <- c(
          lapply(U, function(A) A[, r]),
          if (L==1L) list()
          else lapply(V[-l], function(A) A[, r])
        )

        Br <- array(.tot_outer_vec(vecs), dim = c(prod(P_dims), Qrest))

        BRmat[, r] <- as.vector(Br)
        D[, r] <- as.vector(Xmat %*% Br)
      }

      reg <- .tot_solve(crossprod(D) + lam_it*crossprod(BRmat))

      V[[l]] <- Ymats[[l]] %*% D %*% reg
      Vmat <- .tot_build_vmat(V, Q_dims, rank)
    }

    bal <- .tot_balance(U, V, rank)
    U <- bal$U
    V <- bal$V
    Vmat <- .tot_build_vmat(V, Q_dims, rank)
    Bmat <- .tot_build_bmat(U, P_dims, rank)
    B <- t(Bmat) %*% t(Vmat)

    resid <- Ymat - Xmat %*% B
    obj <- sum(resid^2) + lambda_final*sum(B^2)
    obj_hist[it] <- obj

    if (verbose)
      cat(sprintf("TOT iteration %d objective %.6g\n", it, obj))

    if (it>1L) {
      rel <- abs(obj_hist[it]-obj_hist[it-1L]) /
        max(abs(obj_hist[it-1L]), 1e-12)
      if (is.finite(rel) && rel<tol && it>=anneal_iter) {
        converged <- TRUE
        break
      }
    }
  }

  strengths <- vapply(seq_len(rank), function(r)
    prod(vapply(U, function(M) sqrt(sum(M[, r]^2)), numeric(1))) *
    prod(vapply(V, function(M) sqrt(sum(M[, r]^2)), numeric(1))),
    numeric(1)
  )

  ord <- order(strengths, decreasing = TRUE)
  U <- lapply(U, function(M) M[, ord, drop = FALSE])
  V <- lapply(V, function(M) M[, ord, drop = FALSE])
  strengths <- strengths[ord]

  Bmat <- .tot_build_bmat(U, P_dims, rank)
  Vmat <- .tot_build_vmat(V, Q_dims, rank)
  B <- t(Bmat) %*% t(Vmat)

  list(
    B_hat = B, U = U, V = V, lambda_r = strengths,
    objective = obj_hist[it],
    objective_trace = obj_hist[seq_len(it)],
    iterations = it, converged = converged,
    lambda = lambda_final,
    P_dims = as.integer(P_dims),
    Q_dims = as.integer(Q_dims)
  )
}
