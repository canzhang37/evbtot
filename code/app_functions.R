## functions shared by the application scripts

library(evbtot)
DATA <- Sys.getenv("EVBTOT_DATA", "data")
EB_FREEZE <- 5L; TOL <- 1e-6

amplitudes <- function(F) Reduce(`*`, lapply(F, function(M) sqrt(colSums(M^2))))
eff_of <- function(lam) if (length(lam) && max(lam) > 0) sum(lam > 0.01 * max(lam)) else 0L
rse <- function(truth, est, idx) sum((truth[idx] - est[idx])^2) / max(sum(truth[idx]^2), 1e-300)
unit_cols <- function(M) sweep(M, 2, pmax(sqrt(colSums(M^2)), 1e-300), "/")
factors_of <- function(fit) c(lapply(fit$U_mu, function(z) do.call(cbind, z)), lapply(fit$V_mu, function(z) do.call(cbind, z)))
als_factors <- function(fit) if (!is.null(fit$U_mu)) factors_of(fit) else c(fit$U, fit$V)
since <- function(t0) proc.time()[[3]] - t0

## missing entries: masked EVBTOT from several tournament starts (largest
## observed-data ELBO), ALS-EM from the same starts (smallest loss)
evb_starts <- function(Y, mask, R, seeds, max_iter, ...) {
  X <- identity_design(dim(Y)[1]); best <- NULL; starts <- list(); tab <- list()
  for (s in seq_along(seeds)) {
    starts[[s]] <- tournament_start(X, Y, R, obs_mask = mask, seed = seeds[s])
    t0 <- proc.time()[[3]]
    m <- suppressWarnings(evbtot(X, Y, R, init = starts[[s]], obs_mask = mask, masked = TRUE, eb_freeze = EB_FREEZE,
                                 max_iter = max_iter, tol = TOL, ...))
    tab[[s]] <- data.frame(start = s, score = m$obs_elbo, iterations = m$iterations, converged = m$converged, sec = since(t0))
    if (is.null(best) || m$obs_elbo > best$fit$obs_elbo) best <- list(fit = m, start = s)
  }
  list(fit = best$fit, start = best$start, starts = starts, table = do.call(rbind, tab))
}
alsem_starts <- function(Y, mask, R, starts, max_em) {
  Ym <- matrix(Y, nrow = dim(Y)[1]); M <- matrix(mask, nrow = dim(Y)[1]); best <- NULL; tab <- list()
  for (s in seq_along(starts)) {
    F <- factors_of(starts[[s]])
    t0 <- proc.time()[[3]]
    f <- cp_als_em(Y, R, obs_mask = mask, init = list(U = F[1], V = F[-1]), inner_sweeps = 2L, max_em = max_em, em_tol = TOL, seed = s)
    loss <- sum((Ym[M] - f$B_hat[M])^2)
    tab[[s]] <- data.frame(start = s, score = -loss, iterations = f$em_iterations, converged = isTRUE(f$em_converged), sec = since(t0))
    if (is.null(best) || loss < best$loss) best <- list(loss = loss, fit = f, start = s)
  }
  list(fit = best$fit, start = best$start, score = -best$loss, table = do.call(rbind, tab))
}
# deletion from working rank R; seed: tournament start, seed + 50000: revival;
# ... more settings of evbtot() or evbtot_auto(), e.g. first_stage = 0
evb_auto <- function(Y, mask, R, seed, max_iter, ...) {
  X <- identity_design(dim(Y)[1])
  st <- tournament_start(X, Y, R, obs_mask = mask, seed = seed)
  t0 <- proc.time()[[3]]
  f <- suppressWarnings(evbtot_auto(X, Y, R, obs_mask = mask, init = st, max_iter = max_iter, seed = seed + 50000L, ...))
  list(fit = f, sec = since(t0))
}

## amino-acid data
load_amino <- function() readRDS(file.path(DATA, "amino.rds"))
# match components to the reference, greedily by product of congruences
match_components <- function(ref, est) {
  C <- lapply(seq_along(ref), function(k) abs(crossprod(unit_cols(ref[[k]]), unit_cols(est[[k]]))))
  P <- Reduce(`*`, C)
  out <- matrix(NA_real_, ncol(ref[[1]]), length(ref) + 1, dimnames = list(NULL, c("match", paste0("cong", seq_along(ref)))))
  used <- integer(0)
  for (i in order(apply(P, 1, max), decreasing = TRUE)) {
    cand <- setdiff(seq_len(ncol(est[[1]])), used)
    if (!length(cand)) break
    j <- cand[which.max(P[i, cand])]; used <- c(used, j)
    out[i, ] <- c(j, vapply(C, function(Ck) Ck[i, j], numeric(1)))
  }
  out
}
# smallest product of congruences of two components (near -1: degenerate)
degeneracy_index <- function(F) {
  keep <- amplitudes(F) > 0
  if (sum(keep) < 2) return(NA_real_)
  G <- Reduce(`*`, lapply(F, function(M) crossprod(unit_cols(M[, keep, drop = FALSE]))))
  min(G[upper.tri(G)])
}
amino_row <- function(am, ref, method, rank, F, B, extra) {
  m <- if (!is.null(F) && ncol(F[[1]]) && max(amplitudes(F)) > 0) match_components(ref$factors, F) else NULL
  cc <- vapply(1:3, function(k) {
    j <- if (is.null(m)) NA else m[k, "match"]
    if (is.na(j)) 0 else abs(stats::cor(F[[1]][, j], am$conc[, ref$acid_col[k]]))
  }, numeric(1))
  lam <- if (is.null(F)) numeric(0) else amplitudes(F)
  cbind(data.frame(method = method, rank = rank, obs_rse = rse(am$Y, array(as.vector(B), dim(am$Y)), which(am$mask)),
                   min_conc_cor = min(cc), conc_cor = paste(round(cc, 4), collapse = ";"), eff_rank = eff_of(lam),
                   degeneracy = if (is.null(F)) NA_real_ else degeneracy_index(F)), as.data.frame(extra))
}
loadings_long <- function(am, ref, method, rank, seed, F) {
  m <- if (max(amplitudes(F)) > 0) match_components(ref$factors, F) else NULL
  acid <- rep("", ncol(F[[1]]))
  if (!is.null(m)) for (k in 1:3) if (!is.na(m[k, "match"])) acid[m[k, "match"]] <- colnames(am$conc)[ref$acid_col[k]]
  axes <- list(sample = seq_len(nrow(F[[1]])), emission = am$emission, excitation = am$excitation)
  do.call(rbind, lapply(1:3, function(n) data.frame(
    method = method, rank = rank, seed = seed, mode = names(axes)[n],
    component = rep(seq_len(ncol(F[[n]])), each = nrow(F[[n]])), index = seq_len(nrow(F[[n]])),
    wavelength = axes[[n]], value = as.vector(F[[n]]), acid = rep(acid, each = nrow(F[[n]])))))
}

## hematology data
load_irondef <- function() {
  Y <- readRDS(file.path(DATA, "hematology.rds"))
  list(Y = Y, native = !is.na(Y))
}
shuffle <- function(x) x[sample.int(length(x))]
# K folds that hold every eligible unit once: observed entries; complete
# visits of monkeys with another visit (one per monkey in any h neighbouring
# folds); or the 6-month visit of monkeys with every earlier visit.
# Mask k hides folds k, ..., k + h - 1 (cyclically), so each unit h times
fold_masks <- function(native, pattern, K, seed, h = 1L) {
  set.seed(seed)
  d <- dim(native); last <- d[2]
  seen <- apply(native, c(1, 2), any); full <- apply(native, c(1, 2), all)
  if (pattern == "cells") {
    obs <- which(native); f <- sample(rep(seq_len(K), length.out = length(obs)))
    masks <- lapply(seq_len(K), function(k) { m <- array(FALSE, d); m[obs[f == k]] <- TRUE; m })
  } else {
    vis <- replicate(K, matrix(FALSE, d[1], d[2]), simplify = FALSE)
    if (pattern == "visits") {
      size <- integer(K)
      for (i in shuffle(which(rowSums(full) >= 1 & rowSums(seen) >= 2))) {
        used <- integer(0)
        for (t in shuffle(which(full[i, ]))) {
          free <- setdiff(seq_len(K), unlist(lapply(used, function(u) (u + (1 - h):(h - 1) - 1) %% K + 1)))
          k <- shuffle(free[size[free] == min(size[free])])[1]   # the smallest masks first
          vis[[k]][i, t] <- TRUE; size[k] <- size[k] + 1L; used <- c(used, k)
        }
      }
    } else {
      ok <- which(full[, last] & rowSums(seen[, -last, drop = FALSE]) == last - 1)
      f <- sample(rep(seq_len(K), length.out = length(ok)))
      for (k in seq_len(K)) vis[[k]][ok[f == k], last] <- TRUE
    }
    masks <- lapply(vis, function(v) array(as.vector(v), d) & native)
  }
  masks <- lapply(seq_len(K), function(k) Reduce(`|`, masks[(k + seq_len(h) - 2) %% K + 1]))
  # every monkey, visit and index keeps some training entries
  for (m in masks) stopifnot(all(vapply(seq_along(d), function(j) all(apply(native & !m, j, any)), logical(1))))
  masks
}
# each index centered by visit means and scaled, from training entries
standardize <- function(Y, train) {
  d <- dim(Y); Z <- Y
  cen <- matrix(NA_real_, d[2], d[3]); sc <- fmean <- numeric(d[3])
  for (v in seq_len(d[3])) {
    fmean[v] <- mean(Y[, , v][train[, , v]])
    for (t in seq_len(d[2])) cen[t, v] <- mean(Y[train[, t, v], t, v])
    Z[, , v] <- sweep(Y[, , v], 2, cen[, v])
    sc[v] <- stats::sd(Z[, , v][train[, , v]])
    if (!is.finite(sc[v]) || sc[v] < 1e-8) sc[v] <- 1
    Z[, , v] <- Z[, , v] / sc[v]
  }
  list(Z = Z, center = cen, scale = sc, feature_mean = fmean)
}
restandardize <- function(Y, sz) {
  for (v in seq_len(dim(Y)[3])) Y[, , v] <- sweep(Y[, , v], 2, sz$center[, v]) / sz$scale[v]
  Y
}
impute_visit_mean <- function(Z, train) {
  d <- dim(Z); out <- Z
  for (v in seq_len(d[3])) {
    fm <- mean(Z[, , v][train[, , v]])
    for (t in seq_len(d[2])) { o <- train[, t, v]; out[, t, v] <- if (any(o)) mean(Z[o, t, v]) else fm }
  }
  out
}
impute_locf <- function(Z, train) {
  d <- dim(Z); vm <- impute_visit_mean(Z, train); out <- vm
  for (i in seq_len(d[1])) for (v in seq_len(d[3])) for (t in seq_len(d[2])) {
    if (train[i, t, v]) { out[i, t, v] <- Z[i, t, v]; next }
    prev <- rev(which(train[i, seq_len(t - 1), v])); nxt <- which(train[i, , v] & seq_len(d[2]) > t)
    out[i, t, v] <- if (length(prev)) Z[i, prev[1], v] else if (length(nxt)) Z[i, nxt[1], v] else vm[i, t, v]
  }
  out
}

## kinetic data
load_kinetic <- function() readRDS(file.path(DATA, "kinetic.rds"))
rows_of <- function(A, idx) { d <- dim(A); array(matrix(as.vector(A), nrow = d[1])[idx, , drop = FALSE], c(length(idx), d[-1])) }
# training fold only: missing X entries get the training mean, X is
# centered and divided by one RMS, each concentration standardized
preprocess <- function(X, Y, tr, te) {
  Xm <- matrix(as.vector(X), nrow = dim(X)[1])
  mu <- colMeans(Xm[tr, , drop = FALSE], na.rm = TRUE); mu[!is.finite(mu)] <- 0
  Xm[!is.finite(Xm)] <- mu[col(Xm)][!is.finite(Xm)]
  Xm <- sweep(Xm, 2, mu); Xm <- Xm / sqrt(mean(Xm[tr, ]^2))
  y_mu <- colMeans(Y[tr, , drop = FALSE]); y_sd <- apply(Y[tr, , drop = FALSE], 2, stats::sd)
  Ys <- sweep(sweep(Y, 2, y_mu), 2, y_sd, "/")
  Xa <- array(Xm, dim(X))
  list(Xtr = rows_of(Xa, tr), Ytr = Ys[tr, , drop = FALSE], Xte = rows_of(Xa, te), Yte = Ys[te, , drop = FALSE],
       y_mu = y_mu, y_sd = y_sd)
}
predict_std <- function(X, B) matrix(as.vector(X), nrow = dim(X)[1]) %*% B
# fold 0 has every measurement in training; fold f holds out the f-th solution
fold_context <- function(fold, kd = load_kinetic()) {
  sols <- sort(unique(kd$solution))
  te <- if (fold == 0) integer(0) else which(kd$solution == sols[fold])
  tr <- setdiff(seq_len(dim(kd$X)[1]), te)
  list(fold = fold, kd = kd, te = te, tr = tr, pp = preprocess(kd$X, kd$Y, tr, te))
}
start_seed <- function(fold, rank, s) 91000000L + 10000L * fold + 100L * rank + s
inner_groups <- function(sol, seed, K) {
  u <- unique(sol); set.seed(seed)
  g <- sample(rep(seq_len(K), length.out = length(u))); g[match(sol, u)]
}
ridge_scale <- function(X) { Xm <- matrix(as.vector(X), nrow = dim(X)[1]); max(mean(colSums(Xm^2)), 1e-12) }
ridge_dual <- function(X, Y, l) { Xm <- matrix(as.vector(X), nrow = dim(X)[1]); crossprod(Xm, solve(tcrossprod(Xm) + diag(l, nrow(Xm)), Y)) }

# tri-linear PLS1 (Bro 1996): weights from the leading rank-one term
# of sum_i y_i X_i on the deflated X
rank1_3way <- function(Z, tol = 1e-12, max_iter = 1000L) {
  d <- dim(Z)
  w <- lapply(1:3, function(k) svd(matrix(aperm(Z, c(k, setdiff(1:3, k))), nrow = d[k]), nu = 1, nv = 0)$u[, 1])
  for (it in seq_len(max_iter)) {
    old <- w
    w[[1]] <- apply(Z, 1, function(s) sum(s * outer(w[[2]], w[[3]]))); w[[1]] <- w[[1]] / sqrt(sum(w[[1]]^2))
    w[[2]] <- apply(Z, 2, function(s) sum(s * outer(w[[1]], w[[3]]))); w[[2]] <- w[[2]] / sqrt(sum(w[[2]]^2))
    w[[3]] <- apply(Z, 3, function(s) sum(s * outer(w[[1]], w[[2]]))); w[[3]] <- w[[3]] / sqrt(sum(w[[3]]^2))
    if (max(vapply(1:3, function(k) min(sum((w[[k]] - old[[k]])^2), sum((w[[k]] + old[[k]])^2)), numeric(1))) < tol) break
  }
  w
}
npls1 <- function(X, y, A) {
  N <- dim(X)[1]; Xm <- matrix(as.vector(X), nrow = N)
  W <- matrix(0, ncol(Xm), A); Tm <- matrix(0, N, A); b <- vector("list", A); r <- y
  for (a in seq_len(A)) {
    w <- rank1_3way(array(crossprod(Xm, r), dim(X)[-1]))
    W[, a] <- kronecker(w[[3]], kronecker(w[[2]], w[[1]]))
    Tm[, a] <- Xm %*% W[, a]
    Xm <- Xm - tcrossprod(Tm[, a], W[, a])
    Ta <- Tm[, seq_len(a), drop = FALSE]
    b[[a]] <- solve(crossprod(Ta), crossprod(Ta, y))
    r <- y - Ta %*% b[[a]]
  }
  list(W = W, b = b)
}
npls1_predict <- function(m, X, a) {
  Xm <- matrix(as.vector(X), nrow = dim(X)[1]); Tn <- matrix(0, nrow(Xm), a)
  for (k in seq_len(a)) { Tn[, k] <- Xm %*% m$W[, k]; Xm <- Xm - tcrossprod(Tn[, k], m$W[, k]) }
  as.vector(Tn %*% m$b[[a]])
}
