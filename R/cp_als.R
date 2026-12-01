# CP-ALS with vectorized MTTKRP
# starts run in parallel except on Windows

.cp_kron_cols <- function(F) {
  R <- ncol(F[[1L]])
  if (length(F) == 1L) return(F[[1L]])
  out <- vapply(seq_len(R), function(r) {
    z <- as.vector(F[[1L]][, r])
    for (j in 2:length(F))
      z <- kronecker(as.vector(F[[j]][, r]), z)
    z
  }, numeric(prod(vapply(F, nrow, integer(1)))))
  matrix(out, ncol = R)
}

.cp_unfold <- function(Y, mode) {
  d <- dim(Y)
  p <- c(mode, setdiff(seq_along(d), mode))
  matrix(aperm(Y, p), nrow = d[mode])
}

.cp_loss_fast <- function(Y2, Y_unfold1, Fac) {
  R <- ncol(Fac[[1L]])
  rest <- Fac[-1L]
  KR <- .cp_kron_cols(rest)
  G1 <- Y_unfold1 %*% KR
  inner <- sum(Fac[[1L]] * G1)

  gram <- matrix(1, R, R)
  for (A in Fac)
    gram <- gram * crossprod(A)

  max(Y2 - 2*inner + sum(gram), 0)
}

cp_als <- function(Y, rank, init = NULL, n_starts = 1L,
                   max_iter = 200L, tol = 1e-6, ridge = 1e-8,
                   seed = 1L, cores = NULL,
                   return_reconstruction = FALSE,
                   verbose = FALSE) {
  if (!is.array(Y) || length(dim(Y)) < 2L)
    stop("Y must be an array", call. = FALSE)

  dims <- dim(Y)
  M <- length(dims)
  rank <- as.integer(rank)
  n_starts <- as.integer(n_starts)

  if (rank < 1L || n_starts < 1L)
    stop("rank and n_starts must be positive", call. = FALSE)

  if (is.null(cores)) {
    z <- Sys.getenv("EVBTOT_CORES", Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
    cores <- suppressWarnings(as.integer(z))
    if (!is.finite(cores) || cores < 1L) cores <- 1L
  }
  cores <- min(as.integer(cores), n_starts)

  Y_unfold <- lapply(seq_len(M), function(m) .cp_unfold(Y, m))
  Y2 <- sum(Y^2)

  make_start <- function(s) {
    if (s == 1L && !is.null(init)) {
      Fac <- lapply(init$factors, as.matrix)
      if (length(Fac) != M || any(vapply(Fac, ncol, integer(1)) != rank))
        stop("init$factors has incompatible dimensions", call. = FALSE)
      return(Fac)
    }

    set.seed(seed + s - 1L)
    lapply(dims, function(d) {
      A <- matrix(stats::rnorm(d*rank), d, rank)
      sweep(A, 2L, pmax(sqrt(colSums(A^2)), 1e-12), "/")
    })
  }

  fit_one <- function(s) {
    Fac <- make_start(s)
    old_loss <- Inf
    converged <- FALSE

    for (it in seq_len(max_iter)) {
      for (m in seq_len(M)) {
        rest <- setdiff(seq_len(M), m)
        KR <- .cp_kron_cols(Fac[rest])
        G <- Y_unfold[[m]] %*% KR

        H <- matrix(1, rank, rank)
        for (j in rest)
          H <- H * crossprod(Fac[[j]])

        Fac[[m]] <- t(solve(H + diag(ridge, rank), t(G)))
      }

      # balance the column norms across modes
      for (r in seq_len(rank)) {
        nr <- vapply(Fac, function(A) sqrt(sum(A[, r]^2)), numeric(1))
        target <- prod(pmax(nr, 1e-12))^(1/M)
        for (m in seq_len(M))
          Fac[[m]][, r] <- Fac[[m]][, r] *
            target/max(nr[m], 1e-12)
      }

      loss <- .cp_loss_fast(Y2, Y_unfold[[1L]], Fac)
      rel <- abs(loss-old_loss)/max(abs(old_loss), 1e-12)

      if (verbose)
        cat(sprintf("CP-ALS start %d iter %d loss %.6g\n", s, it, loss))

      if (is.finite(rel) && rel < tol) {
        converged <- TRUE
        break
      }
      old_loss <- loss
    }

    strengths <- vapply(seq_len(rank), function(r)
      prod(vapply(Fac, function(A)
        sqrt(sum(A[, r]^2)), numeric(1))), numeric(1))

    ord <- order(strengths, decreasing = TRUE)
    Fac <- lapply(Fac, function(A) A[, ord, drop = FALSE])
    strengths <- strengths[ord]
    loss <- .cp_loss_fast(Y2, Y_unfold[[1L]], Fac)

    list(
      factors = Fac,
      loss = loss,
      iterations = it,
      converged = converged,
      lambda_r = strengths,
      start = s
    )
  }

  ids <- seq_len(n_starts)
  fits <- if (cores > 1L && .Platform$OS.type != "windows") {
    parallel::mclapply(ids, fit_one, mc.cores = cores, mc.preschedule = FALSE, mc.set.seed = FALSE)
  } else {
    lapply(ids, fit_one)
  }

  losses <- vapply(fits, `[[`, numeric(1), "loss")
  best <- which.min(losses)
  out <- fits[[best]]

  if (isTRUE(return_reconstruction)) {
    rec <- array(0, dim = dims)
    for (r in seq_len(rank)) {
      atom <- as.vector(out$factors[[1L]][, r])
      if (M > 1L)
        for (m in 2:M)
          atom <- as.vector(outer(atom, out$factors[[m]][, r]))
      rec <- rec + array(atom, dim = dims)
    }
    out$reconstruction <- rec
  } else {
    out$reconstruction <- NULL
  }

  out$rank <- rank
  out$best_start <- out$start
  out$all_start_losses <- losses
  out$cores <- cores
  out$call <- match.call()
  class(out) <- "cp_als_fit"
  out
}

print.cp_als_fit <- function(x, ...) {
  cat("CP-ALS decomposition\n")
  cat("  rank:", x$rank, "\n")
  cat("  iterations:", x$iterations, "\n")
  cat("  loss:", format(x$loss, digits = 6), "\n")
  cat("  component strengths:", paste(format(x$lambda_r, digits = 4), collapse = ", "), "\n")
  invisible(x)
}

summary.cp_als_fit <- function(object, ...) {
  list(rank = object$rank, iterations = object$iterations,
       converged = object$converged, loss = object$loss,
       component_strengths = object$lambda_r)
}
