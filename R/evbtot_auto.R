# Backward deletion from a generous working rank.
# factorization: prune during the fit, then delete
# imputation: refill stage, masked fits, revival, then delete
# regression: fit, then delete (observed-data ELBO if Y has NAs)
# All routes end with a check against the empty model.

# gamma / sigma above which a rank-one term can raise the ELBO
.evb_gamma_evb <- function(n) {
  K <- length(n)
  psi <- function(a) prod(a + n) / a^(K - 1)
  h <- function(a) a - sum(n * log1p(a / n))
  lo <- stats::uniroot(function(a) sum(a / (a + n)) - (K - 1), c(1e-9, 1e9) * c(min(n), max(n)))$root
  hi <- 2 * lo
  while (h(hi) <= 0) hi <- 2 * hi
  sqrt(psi(stats::uniroot(h, c(lo, hi), tol = 1e-12 * max(n))$root))
}

.evb_live <- function(fit) which(fit$lambda_r > 1e-6 * max(fit$lambda_r, 1e-300))

# warm state of the kept components; B_hat keeps the imputation
.evb_subset_state <- function(fit, keep) {
  st <- list(U_mu = lapply(fit$U_mu, function(z) z[keep]), V_mu = lapply(fit$V_mu, function(z) z[keep]),
             Sigma_u = lapply(fit$Sigma_u, function(z) z[keep]), tau_v = fit$tau_v[, keep, drop = FALSE],
             c_u = fit$c_u[, keep, drop = FALSE], c_v = fit$c_v[, keep, drop = FALSE], sigma2 = fit$sigma2)
  st$B_hat <- compute_B_from_factors(st$U_mu, st$V_mu, fit$P_dims, fit$Q_dims)
  st
}

# complete-data ELBO of a fixed state
.evb_state_elbo <- function(X_mat, Y_mat, st, P_dims, Q_dims) {
  K <- length(P_dims); L <- length(Q_dims); R <- length(st$U_mu[[1L]]); N <- nrow(X_mat)
  V_vecs <- vapply(seq_len(R), function(r) as.vector(build_cp_tensor(lapply(seq_len(L), function(l) st$V_mu[[l]][[r]]))),
                   numeric(prod(Q_dims)))
  a_hat <- vapply(seq_len(R), function(r) vec_a_hat(X_mat, st$U_mu, K, r), numeric(N))
  d_mat <- vapply(seq_len(R), function(r) vec_d(X_mat, st$U_mu, st$Sigma_u, K, r), numeric(N))
  compute_elbo(Y_mat, matrix(a_hat, N, R), matrix(d_mat, N, R), matrix(V_vecs, ncol = R), st$V_mu, st$U_mu,
               st$Sigma_u, st$tau_v, st$c_u, st$c_v, st$sigma2, P_dims, Q_dims)
}

# observed-data ELBO for regression with missing Y:
# loglik over observed entries, same KL terms
.evb_state_elbo_obs <- function(X_mat, Y_mat, mask, st, P_dims, Q_dims) {
  K <- length(P_dims); L <- length(Q_dims); R <- length(st$U_mu[[1L]]); N <- nrow(X_mat)
  cp_vec <- function(r, f) as.vector(build_cp_tensor(lapply(seq_len(L), function(l) f(l, r))))
  V_vecs <- matrix(vapply(seq_len(R), cp_vec, numeric(prod(Q_dims)), f = function(l, r) st$V_mu[[l]][[r]]), ncol = R)
  V2 <- matrix(vapply(seq_len(R), cp_vec, numeric(prod(Q_dims)),
                      f = function(l, r) st$V_mu[[l]][[r]]^2 + st$tau_v[l, r]), ncol = R)
  a_hat <- matrix(vapply(seq_len(R), function(r) vec_a_hat(X_mat, st$U_mu, K, r), numeric(N)), N, R)
  d_mat <- matrix(vapply(seq_len(R), function(r) vec_d(X_mat, st$U_mu, st$Sigma_u, K, r), numeric(N)), N, R)
  fit <- a_hat %*% t(V_vecs)
  # E[fit^2] entry by entry: components are independent under q
  rss <- Y_mat^2 - 2 * Y_mat * fit + fit^2 + d_mat %*% t(V2) - a_hat^2 %*% t(V_vecs^2)
  s2 <- st$sigma2
  kl <- -length(Y_mat) / 2 * log(2 * pi * s2) - sum(rss) / (2 * s2) -
    compute_elbo(Y_mat, a_hat, d_mat, V_vecs, st$V_mu, st$U_mu, st$Sigma_u, st$tau_v, st$c_u, st$c_v, s2, P_dims, Q_dims)
  -sum(mask) / 2 * log(2 * pi * s2) - sum(rss[mask]) / (2 * s2) - kl
}

# a subset state in the form observed_decomp_elbo() reads
.evb_state_fit <- function(fit, keep) {
  st <- .evb_subset_state(fit, keep)
  st$P_dims <- fit$P_dims; st$Q_dims <- fit$Q_dims; st$rank <- length(keep)
  st
}

# revival for the refilling route (masked = FALSE)
.evb_revive_state <- function(fit, Y_mat, mask, Q_dims) {
  dead <- which(fit$lambda_r <= 0.01 * max(fit$lambda_r))
  if (!length(dead)) return(NULL)
  N <- nrow(Y_mat)
  resid <- Y_mat - fit$B_hat
  resid[!mask] <- 0
  X <- identity_design(N)
  new <- init_tournament(matrix(as.vector(X), nrow = N), resid, precompute_X_unfold(X, N), N, Q_dims,
                         length(dead), 50L, 5L)
  st <- .evb_subset_state(fit, seq_along(fit$lambda_r))
  st$B_hat <- fit$B_hat
  for (j in seq_along(dead)) {
    r <- dead[j]
    st$U_mu[[1L]][[r]] <- new$U[[1L]][[j]]
    for (l in seq_along(Q_dims)) st$V_mu[[l]][[r]] <- new$V[[l]][[j]]
    st$Sigma_u[[1L]][[r]] <- diag(1e-3, N)
  }
  st$tau_v[, dead] <- 0.01
  st$c_u[1L, dead] <- N
  st$c_v[, dead] <- 1
  st
}

evbtot_auto <- function(X, Y, rank = 6L, obs_mask = NULL, init = "tournament",
                        seed = NULL, verbose = FALSE, control = list(), ...) {
  ctl <- .evb_control(control, list(...), list(max_iter = 5000L, tol = 1e-6, eb_freeze = 5L))
  max_iter <- ctl$max_iter; tol <- ctl$tol; eb_freeze <- ctl$eb_freeze; first_stage <- ctl$first_stage
  init_candidates <- ctl$init_candidates; init_finalists <- ctl$init_finalists
  masked <- ctl$masked; prune <- ctl$prune; delete <- ctl$delete; revive <- ctl$revive
  screen <- ctl$screen; null_check <- ctl$null_check
  # search fits may stop early; the final fit runs to tol
  stol <- if (is.null(ctl$search_tol)) tol else ctl$search_tol
  X <- .evb_as_array(X); Y <- .evb_as_array(Y)
  .evb_check_arrays(X, Y, rank)
  rank <- as.integer(rank)
  if (!is.null(seed)) set.seed(seed)
  N <- dim(X)[1L]
  P_dims <- dim(X)[-1L]
  Q_dims <- dim(Y)[-1L]
  prepared <- .evb_prepare_mask(Y, obs_mask)
  Y_use <- prepared$Y
  mask <- prepared$mask
  has_missing <- !is.null(mask)
  identity <- .evb_is_identity_design(X)
  if (is.null(masked)) masked <- identity && has_missing
  if (masked && !(identity && has_missing))
    stop("masked updates are available only for the identity design with missing entries", call. = FALSE)
  if (is.null(prune)) prune <- identity && !masked
  if (is.null(revive)) revive <- identity && has_missing
  if (prune && !identity) stop("pruning is available only for the identity design", call. = FALSE)
  if (prune && masked) stop("pruning is not available with the masked updates", call. = FALSE)
  if (revive && !(identity && has_missing))
    stop("revival is available only for the identity design with missing entries", call. = FALSE)
  procedure <- if (!identity) "regression" else if (has_missing) "imputation" else "factorization"
  Y_mat <- matrix(as.vector(Y_use), nrow = N)
  ge <- if (prune) .evb_gamma_evb(c(N, Q_dims)) else NULL

  warm <- if (is.list(init)) .evb_complete_state(init, Y_use, mask, P_dims, Q_dims, rank)
          else if (identical(init, "random"))
            .evb_complete_state(.evb_random_start(P_dims, Q_dims, rank), Y_use, mask, P_dims, Q_dims, rank)
          else .evb_tournament_state(X, Y_use, mask, rank, init_candidates, init_finalists)

  y_obs <- if (has_missing) Y_mat[mask] else Y_mat
  null_score <- -length(y_obs) / 2 * (log(2 * pi * mean(y_obs^2)) + 1)
  # pruned components are exactly zero; masked fits have
  # no pruning, so all components are candidates
  live_of <- if (masked) function(f) seq_along(f$lambda_r) else .evb_live
  # verbose = 2 also prints every iteration
  every_iter <- isTRUE(verbose >= 2)
  t0 <- proc.time()[["elapsed"]]
  say <- function(...) if (verbose) { cat(sprintf(...), "\n", sep = ""); utils::flush.console() }
  say("evbtot_auto: %s, working rank %d, %d samples%s", procedure, rank, N,
      if (has_missing) sprintf(", %d of %d entries observed%s", sum(mask), length(mask),
                               if (masked) ", masked updates" else "") else "")
  if (masked) {
    # after the first stage every fit is masked
    ix <- .evb_masked_index(Y_use, mask)
    refit <- function(st) .evb_masked_cavi(ix, st, eb_freeze, max_iter, stol, verbose = every_iter)
    subset_state <- function(f, keep) .evb_masked_subset(f$state, keep)
    revive_fit <- function(f) {
      st <- .evb_masked_revive(f, Y_mat, mask, Q_dims)
      if (is.null(st)) NULL else refit(st)
    }
    score <- function(f) f$obs_elbo
    state_score <- function(f, keep) .evb_masked_elbo(ix, .evb_masked_subset(f$state, keep))$elbo
  } else {
    fit_at <- function(st, freeze, iters = max_iter, prune_gamma = NULL, all_cells = FALSE, fit_tol = stol)
      evbtot_fast(X, Y_use, length(st$U_mu[[1L]]), init = st, obs_mask = mask, eb_freeze = freeze,
                  max_iter = iters, tol = fit_tol, track_elbo = TRUE, verbose = every_iter,
                  engine = if (identity) "identity" else "auto",
                  sigma2_all_cells = all_cells, prune_gamma = prune_gamma)
    refit <- function(st) fit_at(st, eb_freeze)
    subset_state <- .evb_subset_state
    revive_fit <- function(f) {
      st <- .evb_revive_state(f, Y_mat, mask, Q_dims)
      if (is.null(st)) NULL else fit_at(st, eb_freeze, prune_gamma = ge)
    }
    X_mat <- matrix(as.vector(X), nrow = N)
    state_score <- if (identity) function(f, keep) observed_decomp_elbo(Y_use, mask, .evb_state_fit(f, keep))
                   else if (has_missing) function(f, keep) .evb_state_elbo_obs(X_mat, Y_mat, mask, .evb_subset_state(f, keep), P_dims, Q_dims)
                   else function(f, keep) .evb_state_elbo(X_mat, Y_mat, .evb_subset_state(f, keep), P_dims, Q_dims)
    score <- function(f) if (has_missing && identity) observed_decomp_elbo(Y_use, mask, f)
                         else if (has_missing) state_score(f, seq_along(f$lambda_r)) else utils::tail(f$elbo_trace, 1L)
  }
  steps <- list()
  log_step <- function(step, f) {
    steps[[length(steps) + 1L]] <<- data.frame(step = step, live = length(live_of(f)), elbo = score(f))
    its <- if (is.null(f$first_stage_iterations)) f$iterations else paste(f$first_stage_iterations, "+", f$iterations)
    say("  %-7s %2d components  ELBO %.10g  %s iterations  %6.1f s", step, length(live_of(f)), score(f),
        its, proc.time()[["elapsed"]] - t0)
  }
  # every fit tried, with its cost; steps = accepted ones
  tried <- list()
  now <- function() proc.time()[["elapsed"]]
  record <- function(step, f, sec, accepted, extra_iterations = 0L)
    tried[[length(tried) + 1L]] <<- data.frame(
      step = step, live = length(live_of(f)), elbo = score(f),
      iterations = as.integer(f$iterations + (f$first_stage_iterations %||% 0L) + extra_iterations),
      converged = isTRUE(f$converged), sec = sec, accepted = accepted)
  n_pruned <- 0L

  t1 <- now(); first_iterations <- 0L
  if (masked) {
    cur <- .evb_masked_fit(Y_use, mask, warm, rank, eb_freeze, max_iter, stol, first_stage, verbose = every_iter,
                          ix = ix)
  } else if (procedure == "imputation") {
    f1 <- fit_at(warm, eb_freeze, iters = min(first_stage, max_iter), all_cells = TRUE)
    st <- .evb_subset_state(f1, seq_along(f1$lambda_r))
    st$B_hat <- f1$B_hat
    # rescale sigma2 to the observed entries
    st$sigma2 <- f1$sigma2 * N * prod(Q_dims) / sum(mask)
    cur <- fit_at(st, 0L, iters = max(max_iter - f1$iterations, 1L), prune_gamma = ge)
    first_iterations <- f1$iterations
  } else {
    cur <- fit_at(warm, eb_freeze, prune_gamma = ge)
  }
  n_pruned <- n_pruned + cur$n_pruned %||% 0L
  record("fit", cur, now() - t1, TRUE, first_iterations)
  log_step("fit", cur)

  n_revived <- 0L
  if (revive) for (round in 1:2) {
    t1 <- now()
    cand <- revive_fit(cur)
    if (is.null(cand)) break
    n_pruned <- n_pruned + cand$n_pruned %||% 0L
    record("revive", cand, now() - t1, score(cand) > score(cur))
    if (score(cand) > score(cur)) {
      cur <- cand; n_revived <- n_revived + 1L; log_step("revive", cur)
    } else {
      say("  revival did not raise the ELBO")
      break
    }
  }

  n_deleted <- 0L; n_screened <- 0L
  if (delete) repeat {
    live <- live_of(cur)
    if (length(live) < 2L) break
    # negative gain: dropping the component raises the ELBO
    if (screen) {
      full <- state_score(cur, live)
      g <- vapply(live, function(r) full - state_score(cur, setdiff(live, r)), numeric(1))
      if (min(g) < 0) {
        t1 <- now()
        cand <- refit(subset_state(cur, setdiff(live, live[which.min(g)])))
        record("screen", cand, now() - t1, score(cand) > score(cur))
        if (score(cand) > score(cur)) {
          cur <- cand; n_deleted <- n_deleted + 1L; n_screened <- n_screened + 1L
          log_step("screen", cur)
          next
        }
      }
    }
    say("  trying each of the %d deletions", length(live))
    secs <- numeric(length(live))
    cands <- lapply(seq_along(live), function(i) {
      t1 <- now(); f <- refit(subset_state(cur, setdiff(live, live[i]))); secs[i] <<- now() - t1; f
    })
    sc <- vapply(cands, score, numeric(1))
    for (i in seq_along(cands)) record("delete", cands[[i]], secs[i], i == which.max(sc) && max(sc) > score(cur))
    if (max(sc) <= score(cur)) {
      say("  no deletion raises the ELBO  %6.1f s", proc.time()[["elapsed"]] - t0)
      break
    }
    cur <- cands[[which.max(sc)]]; n_deleted <- n_deleted + 1L
    log_step("delete", cur)
  }

  if (stol > tol && length(live_of(cur))) {
    t1 <- now()
    cur <- if (masked) .evb_masked_cavi(ix, cur$state, eb_freeze, max_iter, tol, verbose = every_iter)
           else fit_at(.evb_subset_state(cur, live_of(cur)), eb_freeze, prune_gamma = ge, fit_tol = tol)
    record("refit", cur, now() - t1, TRUE)
    log_step("refit", cur)
  }
  live <- live_of(cur)
  # no live component left: empty model
  null_model <- !length(live) || (null_check && null_score > score(cur))
  if (masked) cur <- .evb_masked_as_fit(cur, Y_use, mask, tol, max_iter, eb_freeze)
  if (null_model) {
    K <- length(P_dims); L <- length(Q_dims)
    cur$B_hat <- matrix(0, prod(P_dims), prod(Q_dims))
    cur$sigma2 <- mean(y_obs^2)
    cur$U_mu <- replicate(K, list(), simplify = FALSE); cur$V_mu <- replicate(L, list(), simplify = FALSE)
    cur$Sigma_u <- replicate(K, list(), simplify = FALSE)
    cur$tau_v <- matrix(0, L, 0); cur$c_u <- matrix(0, K, 0); cur$c_v <- matrix(0, L, 0)
    cur$lambda_r <- numeric(0)
    if (masked) {
      cur$var_v <- lapply(Q_dims, function(q) matrix(0, q, 0))
      cur$obs_elbo <- null_score
      cur$Y_imputed[!array(mask, dim(Y_use))] <- 0
    }
    steps[[length(steps) + 1L]] <- data.frame(step = "null", live = 0L, elbo = null_score)
  } else if (length(live) < length(cur$lambda_r)) {
    # pruned components are zero, so B_hat does not change
    st <- .evb_subset_state(cur, live)
    cur[c("U_mu", "V_mu", "Sigma_u", "tau_v", "c_u", "c_v")] <- st[c("U_mu", "V_mu", "Sigma_u", "tau_v", "c_u", "c_v")]
    cur$lambda_r <- cur$lambda_r[live]
  }
  cur$rank <- length(cur$lambda_r)
  fitted_matrix <- matrix(as.vector(X), nrow = N) %*% cur$B_hat
  cur$fitted.values <- array(as.vector(fitted_matrix), dim = c(N, Q_dims))
  cur$selected_rank <- cur$rank
  cur$working_rank <- rank
  cur$procedure <- procedure
  cur$steps <- do.call(rbind, steps)
  cur$candidates <- do.call(rbind, tried)
  cur$score_type <- if (has_missing) "observed" else "complete"
  cur$n_pruned <- n_pruned
  cur$n_deleted <- n_deleted
  cur$n_screened <- n_screened
  cur$n_revived <- n_revived
  cur$null_model <- null_model
  say("selected rank %d%s, %.1f s", cur$selected_rank,
      if (null_model) " (the model without components has the higher ELBO)" else "", proc.time()[["elapsed"]] - t0)
  cur$control <- ctl
  cur$call <- match.call()
  class(cur) <- c("evbtot_auto", "evbtot_fit")
  if (!null_model && !isTRUE(cur$converged)) .evb_warn_not_converged("evbtot_auto()", max_iter)
  # all components kept; the working rank may be too small
  if (cur$selected_rank == rank)
    warning("evbtot_auto kept all ", rank, " components of the working rank; ",
            "refit with a larger rank, since the ELBO may prefer more components", call. = FALSE)
  cur
}

`%||%` <- function(a, b) if (is.null(a)) b else a

print.evbtot_auto <- function(x, ...) {
  cat("EVBTOT fit with rank reduction (", x$procedure, ")\n", sep = "")
  cat("  working rank:", x$working_rank, " selected rank:", x$selected_rank, "\n")
  cat("  pruned:", x$n_pruned, " deleted:", x$n_deleted, "(screened", paste0(x$n_screened %||% 0L, ")"), " revived:", x$n_revived,
      if (x$null_model) " (model without components)" else "", "\n")
  cat("  sigma^2:", format(x$sigma2, digits = 5), "\n")
  if (!is.null(x$candidates))
    cat("  search: ", nrow(x$candidates), " fits, ", sum(x$candidates$iterations), " iterations, ",
        sum(!x$candidates$converged), " stopped at max_iter, ELBO on ",
        if (identical(x$score_type, "observed")) "the observed entries" else "all entries", "\n", sep = "")
  if (x$selected_rank == x$working_rank)
    cat("  every component was kept: a larger working rank may give a higher ELBO\n")
  if (x$selected_rank > 0L)
    cat("  component strengths:", paste(format(x$lambda_r, digits = 4), collapse = ", "), "\n")
  invisible(x)
}
