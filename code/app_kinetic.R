## kinetic data (Section 5.2, online Appendix D.2), leave one solution out (27)
##  cv      ranks and ridge penalties from five inner folds, refitted on the fold
##  fit     ALS, and EVBTOT from the ALS fit, ranks 1-10, 5 tournament starts
##  ridge   rank-constrained ridge, ranks 1-10, same starts, penalty from cv
##          (run cv first); rank 1 also fits plain ridge and the training mean
##  auto    deletion from working rank 10 (folds 0-27) and 20 (folds 1-27)
##  npls    N-PLS with 1-10 components
##  comp    components of the fits to all 49 measurements, working rank 10
## (650 tasks)
#Rscript code/app_kinetic.R <task> [out dir]    then    Rscript code/app_kinetic.R merge [out dir]

source("code/app_functions.R")
MAX_ITER <- 20000L; RANKS <- 1:10; RIDGE_GRID <- c(0.01, 0.1, 1, 10); INNER <- 5L
tasks <- rbind(data.frame(kind = "cv", fold = 1:27, rank = NA), data.frame(kind = "fit", fold = rep(1:27, each = 10), rank = RANKS),
               data.frame(kind = "ridge", fold = rep(1:27, each = 10), rank = RANKS),
               data.frame(kind = "auto", fold = c(0:27, 1:27), rank = c(rep(10L, 28), rep(20L, 27))),
               data.frame(kind = "npls", fold = 1:27, rank = NA), data.frame(kind = "comp", fold = 0, rank = 10L))

smse <- function(pp, B) mean((pp$Yte - predict_std(pp$Xte, B))^2)
state_UV <- function(st) list(U = lapply(st$U_mu, function(z) do.call(cbind, z)), V = lapply(st$V_mu, function(z) do.call(cbind, z)))
# ALS from a tournament start, EVBTOT from the ALS fit, ridge per penalty
fit_three <- function(pp, R, seed, lambdas, want = c("ALS", "EVBTOT", "RIDGE")) {
  st <- state_UV(tournament_start(pp$Xtr, pp$Ytr, R, seed = seed)); out <- list()
  if (any(c("ALS", "EVBTOT") %in% want)) {
    a <- tot_ls(pp$Xtr, pp$Ytr, R, init = st, n_starts = 1L, max_iter = MAX_ITER, tol = TOL, seed = seed)
    out$ALS <- a$B_hat
    if ("EVBTOT" %in% want) out$EVBTOT <- evbtot(pp$Xtr, pp$Ytr, R, init = list(U = a$U, V = a$V), eb_freeze = EB_FREEZE,
                                                  max_iter = MAX_ITER, tol = TOL, track_elbo = TRUE)$B_hat
  }
  if ("RIDGE" %in% want) for (l in lambdas)
    out[[paste0("RIDGE_", l)]] <- tot_ridge(pp$Xtr, pp$Ytr, R, lambda = l * ridge_scale(pp$Xtr), init = st,
                                             max_iter = MAX_ITER, tol = TOL, seed = seed)$B_hat
  out
}
fit_row <- function(ctx, R, method, start, f, score, sec, lambda_rel = NA) {
  lam <- if (!is.null(f$lambda_r)) f$lambda_r else numeric(0)
  data.frame(fold = ctx$fold, rank = R, method = method, start = start, score = score,
             iterations = if (is.null(f$iterations)) NA else f$iterations, converged = if (is.null(f$converged)) NA else f$converged,
             sec = sec, lambda_rel = lambda_rel, eff_rank = if (length(lam)) eff_of(lam) else NA,
             amplitudes = paste(signif(lam, 4), collapse = ";"),
             train_smse = mean((ctx$pp$Ytr - predict_std(ctx$pp$Xtr, f$B_hat))^2),
             test_smse = if (length(ctx$te)) smse(ctx$pp, f$B_hat) else NA)
}
auto_row <- function(ctx, f, sec) data.frame(fold = ctx$fold, working_rank = f$working_rank,
  test_smse = if (length(ctx$te)) smse(ctx$pp, f$B_hat) else NA, train_smse = mean((ctx$pp$Ytr - predict_std(ctx$pp$Xtr, f$B_hat))^2),
  selected_rank = f$selected_rank, iterations = f$iterations, converged = f$converged, elbo = utils::tail(f$steps$elbo, 1),
  amplitudes = paste(signif(f$lambda_r, 4), collapse = ";"), sec = sec)
# deletion from working rank R, started at the ALS fit from tournament start 1
kin_auto <- function(ctx, R) {
  pp <- ctx$pp; t0 <- proc.time()[[3]]
  a <- tot_ls(pp$Xtr, pp$Ytr, R, init = state_UV(tournament_start(pp$Xtr, pp$Ytr, R, seed = start_seed(ctx$fold, R, 1L))),
              n_starts = 1L, max_iter = MAX_ITER, tol = TOL, seed = start_seed(ctx$fold, R, 1L))
  f <- suppressWarnings(evbtot_auto(pp$Xtr, pp$Ytr, R, init = list(U = a$U, V = a$V), max_iter = MAX_ITER, tol = TOL))
  list(als = a, fit = f, sec = since(t0))
}

run_task <- function(i, out) {
  t <- tasks[i, ]; ctx <- fold_context(t$fold); pp <- ctx$pp; kd <- ctx$kd
  if (t$kind == "cv") {
    g <- inner_groups(kd$solution[ctx$tr], 92000000L + t$fold, INNER); rows <- list()
    for (k in seq_len(INNER)) {
      p <- preprocess(kd$X, kd$Y, ctx$tr[g != k], ctx$tr[g == k])
      for (R in RANKS) {
        B <- fit_three(p, R, 93000000L + 10000L * t$fold + 100L * R + k, RIDGE_GRID)
        for (m in names(B)) rows[[length(rows) + 1]] <- data.frame(fold = t$fold, stage = "inner", split = k,
          method = sub("_.*", "", m), rank = R, lambda_rel = if (startsWith(m, "RIDGE")) as.numeric(sub("RIDGE_", "", m)) else NA, smse = smse(p, B[[m]]))
      }
    }
    inner <- do.call(rbind, rows)
    for (m in c("ALS", "EVBTOT", "RIDGE")) {
      z <- inner[inner$method == m, ]; z$lambda_rel[is.na(z$lambda_rel)] <- 0
      s <- aggregate(smse ~ rank + lambda_rel, z, mean); s <- s[which.min(s$smse), ]
      B <- fit_three(pp, s$rank, start_seed(t$fold, s$rank, 1L), s$lambda_rel, want = m)
      rows[[length(rows) + 1]] <- data.frame(fold = t$fold, stage = "outer", split = NA, method = m, rank = s$rank,
        lambda_rel = if (m == "RIDGE") s$lambda_rel else NA, smse = smse(pp, if (m == "RIDGE") B[[paste0("RIDGE_", s$lambda_rel)]] else B[[m]]))
    }
    res <- do.call(rbind, rows)
  }
  if (t$kind == "fit") {
    R <- t$rank; rows <- list()
    for (s in 1:5) {
      t0 <- proc.time()[[3]]
      st <- state_UV(tournament_start(pp$Xtr, pp$Ytr, R, seed = start_seed(t$fold, R, s)))
      a <- tot_ls(pp$Xtr, pp$Ytr, R, init = st, n_starts = 1L, max_iter = MAX_ITER, tol = TOL, seed = start_seed(t$fold, R, s))
      sa <- since(t0); t0 <- proc.time()[[3]]
      e <- evbtot(pp$Xtr, pp$Ytr, R, init = list(U = a$U, V = a$V), eb_freeze = EB_FREEZE, max_iter = MAX_ITER, tol = TOL, track_elbo = TRUE)
      rows <- c(rows, list(fit_row(ctx, R, "ALS", s, a, -a$objective, sa), fit_row(ctx, R, "EVBTOT", s, e, utils::tail(e$elbo_trace, 1), since(t0) + sa)))
    }
    res <- do.call(rbind, rows)
  }
  if (t$kind == "ridge") {
    R <- t$rank; rows <- list()
    # the penalty with the smallest mean inner error at this rank
    cv <- read.csv(file.path(out, sprintf("cv_%02d.csv", t$fold)))
    cv <- aggregate(smse ~ lambda_rel, cv[cv$stage == "inner" & cv$method == "RIDGE" & cv$rank == R, ], mean)
    lr <- cv$lambda_rel[which.min(cv$smse)]
    for (s in 1:5) {
      t0 <- proc.time()[[3]]
      f <- tot_ridge(pp$Xtr, pp$Ytr, R, lambda = lr * ridge_scale(pp$Xtr), init = state_UV(tournament_start(pp$Xtr, pp$Ytr, R, seed = start_seed(t$fold, R, s))),
                     max_iter = MAX_ITER, tol = TOL, seed = start_seed(t$fold, R, s))
      rows[[length(rows) + 1]] <- fit_row(ctx, R, "RIDGE", s, f, -f$objective, since(t0), lr)
    }
    if (R == 1) {
      # ridge on the vectorized predictor, penalty from the same inner folds
      g <- inner_groups(kd$solution[ctx$tr], 92000000L + t$fold, INNER); t0 <- proc.time()[[3]]
      e <- vapply(RIDGE_GRID, function(l) mean(vapply(seq_len(INNER), function(k) {
        p <- preprocess(kd$X, kd$Y, ctx$tr[g != k], ctx$tr[g == k]); smse(p, ridge_dual(p$Xtr, p$Ytr, l * ridge_scale(p$Xtr)))
      }, numeric(1))), numeric(1))
      lr <- RIDGE_GRID[which.min(e)]
      rows[[length(rows) + 1]] <- fit_row(ctx, 1L, "RIDGE_FULL", NA, list(B_hat = ridge_dual(pp$Xtr, pp$Ytr, lr * ridge_scale(pp$Xtr))), NA, since(t0), lr)
      rows[[length(rows) + 1]] <- fit_row(ctx, 1L, "MEAN", NA, list(B_hat = matrix(0, prod(dim(pp$Xtr)[-1]), ncol(pp$Ytr))), NA, 0)
    }
    res <- do.call(rbind, rows)
  }
  if (t$kind == "auto") { a <- kin_auto(ctx, t$rank); res <- auto_row(ctx, a$fit, a$sec) }
  if (t$kind == "npls") {
    t0 <- proc.time()[[3]]
    models <- lapply(1:2, function(k) npls1(pp$Xtr, pp$Ytr[, k], 10L)); sec <- since(t0)
    res <- do.call(rbind, lapply(1:10, function(a) {
      z <- sapply(models, function(m) npls1_predict(m, pp$Xte, a)); ztr <- sapply(models, function(m) npls1_predict(m, pp$Xtr, a))
      data.frame(fold = t$fold, components = a, test_smse = mean((pp$Yte - matrix(z, ncol = 2))^2), train_smse = mean((pp$Ytr - ztr)^2), sec = sec)
    }))
  }
  if (t$kind == "comp") {
    a <- kin_auto(ctx, 10L)
    st <- state_UV(tournament_start(pp$Xtr, pp$Ytr, 10L, seed = start_seed(0L, 10L, 1L)))
    # penalty 1 (times the mean column sum of squares)
    g <- tot_ridge(pp$Xtr, pp$Ytr, 10L, lambda = ridge_scale(pp$Xtr), init = st, max_iter = MAX_ITER, tol = TOL, seed = start_seed(0L, 10L, 1L))
    fits <- list(EVB_AUTO = list(lapply(a$fit$U_mu, function(z) do.call(cbind, z)), do.call(cbind, a$fit$V_mu[[1]])),
                 ALS = list(lapply(a$als$U, as.matrix), as.matrix(a$als$V[[1]])), RIDGE = list(lapply(g$U, as.matrix), as.matrix(g$V[[1]])))
    modes <- c("emission", "excitation", "time")
    long <- function(m, U, V) rbind(do.call(rbind, lapply(1:3, function(k) data.frame(method = m, mode = modes[k],
      component = rep(seq_len(ncol(U[[k]])), each = nrow(U[[k]])), index = seq_len(nrow(U[[k]])), value = as.vector(U[[k]])))),
      data.frame(method = m, mode = "response", component = rep(seq_len(ncol(V)), each = 2), index = 1:2, value = as.vector(V)))
    write.csv(do.call(rbind, Map(function(f, m) long(m, f[[1]], f[[2]]), fits, names(fits))),
              file.path(out, "kinetic_components_loadings.csv"), row.names = FALSE)
    res <- do.call(rbind, Map(function(f, m) data.frame(method = m, component = seq_len(ncol(f[[2]])),
      amplitude = Reduce(`*`, lapply(c(f[[1]], list(f[[2]])), function(M) sqrt(colSums(M^2)))),
      purity = ifelse(colSums(f[[2]]^2) > 0, apply(abs(f[[2]]), 2, max) / sqrt(colSums(f[[2]]^2)), NA)), fits, names(fits)))
  }
  write.csv(res, file.path(out, sprintf("%s_%02d%s.csv", t$kind, t$fold, if (t$kind %in% c("fit", "ridge", "auto")) sprintf("_r%02d", t$rank) else "")),
            row.names = FALSE)
}

args <- commandArgs(TRUE)
out <- if (length(args) > 1) args[2] else "kinetic_out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (length(args) && args[1] == "merge") {
  for (k in c("cv", "fit", "auto", "npls", "comp")) {
    # the ridge fits go with the other fixed-rank fits
    f <- list.files(out, paste0("^", if (k == "fit") "(fit|ridge)" else k, "_.*csv$"), full.names = TRUE)
    if (length(f)) write.csv(do.call(rbind, lapply(f, read.csv)), file.path(out, paste0("kinetic_", k, ".csv")), row.names = FALSE)
  }
} else if (length(args)) run_task(as.integer(args[1]), out)
