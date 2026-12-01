# ELBO path over working ranks; no rank rule here

elbo_rank_path <- function(X, Y, ranks = 1:6, n_starts = 3L,
                           obs_mask = NULL, seed = 1L,
                           keep = c("best", "all", "none"), ...) {
  keep <- match.arg(keep)
  if (!length(ranks) || anyNA(ranks) || any(ranks < 1) || any(ranks != round(ranks)))
    stop("ranks must be positive integers", call. = FALSE)
  if (length(n_starts) != 1L || is.na(n_starts) || n_starts < 1)
    stop("n_starts must be at least 1", call. = FALSE)
  ranks <- as.integer(ranks)
  n_starts <- as.integer(n_starts)
  X <- .evb_as_array(X); Y <- .evb_as_array(Y)
  N <- dim(X)[1L]
  prepared <- .evb_prepare_mask(Y, obs_mask)
  Ym <- matrix(as.vector(prepared$Y), nrow = N)
  obs_mask <- prepared$mask
  identity_X <- .evb_is_identity_design(X)
  score_type <- if (is.null(obs_mask)) "final" else "observed"

  rows <- list(); fits <- list()
  for (r in ranks) {
    best <- NULL
    for (s in seq_len(n_starts)) {
      sd <- as.integer(seed) + 1000L * r + s
      t0 <- proc.time()[["elapsed"]]
      # convergence is in the table; drop the per-fit warning
      fit <- withCallingHandlers(
        evbtot(X, Y, rank = r, init = "tournament", obs_mask = obs_mask, track_elbo = TRUE, seed = sd, ...),
        evbtot_not_converged = function(w) invokeRestart("muffleWarning"))
      el <- proc.time()[["elapsed"]] - t0
      score <- if (score_type == "final") utils::tail(fit$elbo_trace, 1L)
               else if (identity_X) observed_decomp_elbo(Y, obs_mask, fit)
               else .evb_state_elbo_obs(matrix(as.vector(X), nrow = N), Ym, obs_mask,
                 .evb_subset_state(fit, seq_len(fit$rank)), fit$P_dims, fit$Q_dims)
      rows[[length(rows) + 1L]] <- data.frame(
        rank = r, start = s, seed = sd,
        elbo = score, score_type = score_type,
        elbo_trace_max = max(fit$elbo_trace),
        iterations = fit$iterations, converged = fit$converged,
        effective_rank = effective_component_count(fit$lambda_r, 0.01),
        elapsed_sec = el, stringsAsFactors = FALSE)
      if (keep == "all") fits[[paste(r, s, sep = "_")]] <- fit
      if (keep == "best" && (is.null(best) || score > best$score))
        best <- list(score = score, fit = fit)
    }
    if (keep == "best") fits[[as.character(r)]] <- best$fit
  }
  path <- do.call(rbind, rows)
  path$best_in_rank <- FALSE
  for (r in ranks) {
    i <- which(path$rank == r)
    path$best_in_rank[i[which.max(path$elbo[i])]] <- TRUE
  }
  list(path = path, fits = if (keep == "none") NULL else fits)
}
