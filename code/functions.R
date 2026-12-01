## functions shared by the simulation scripts: data, starts, fits and errors
## (the data generators and seeds of the article)

library(evbtot)

SNR_GRID <- c(0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 5)
MISS_GRID <- c(0.2, 0.5, 0.8)
REG <- list(R1 = list(N = 100L, P = c(4L, 4L), Q = c(3L, 3L)),
            R2 = list(N = 500L, P = c(50L, 30L), Q = 20L),
            R3 = list(N = 500L, P = 20L, Q = c(50L, 30L)))
RIDGE_GRID <- c(0.001, 0.01, 0.1, 1, 10)
EB_FREEZE <- 5L; TOL <- 1e-6; MAX_ITER <- 5000L

unit <- function(v) v / max(sqrt(sum(v^2)), 1e-12)
comp_matrix <- function(F) {
  out <- matrix(0, prod(vapply(F, nrow, integer(1))), ncol(F[[1]]))
  for (r in seq_len(ncol(out))) {
    v <- F[[1]][, r]
    if (length(F) > 1) for (m in 2:length(F)) v <- kronecker(F[[m]][, r], v)
    out[, r] <- v
  }
  out
}
# random unit factors; the first mode carries the strengths 1, 0.6, 0.3
cp_factors <- function(dims, strengths = NULL, seed) {
  set.seed(seed)
  F <- lapply(dims, function(d) matrix(replicate(3, unit(rnorm(d))), nrow = d, ncol = 3))
  if (!is.null(strengths)) F[[1]] <- sweep(F[[1]], 2, strengths, "*")
  F
}

reg_data <- function(set, snr, rep) {
  s <- REG[[set]]
  seed <- 1000000L + 10000L * match(set, names(REG)) + 100L * match(snr, SNR_GRID) + as.integer(rep)
  U <- cp_factors(s$P, c(1, 0.6, 0.3), seed); V <- cp_factors(s$Q, NULL, seed + 100L)
  B0 <- comp_matrix(U) %*% t(comp_matrix(V))
  mkX <- function(n, sd) { set.seed(sd); array(rnorm(n * prod(s$P)), c(n, s$P)) }
  Xtr <- mkX(s$N, seed + 10L); Xva <- mkX(max(100L, ceiling(s$N / 2)), seed + 20L)
  sigma2 <- mean((matrix(Xtr, nrow = s$N) %*% B0)^2) / snr
  mkY <- function(X, sd) {
    set.seed(sd)
    S <- matrix(X, nrow = dim(X)[1]) %*% B0
    array(S + matrix(rnorm(length(S), sd = sqrt(sigma2)), nrow = nrow(S)), c(dim(X)[1], s$Q))
  }
  list(kind = "R", set = set, snr = snr, rep = rep, X = Xtr, Y = mkY(Xtr, seed + 40L), X_val = Xva,
       Y_val = mkY(Xva, seed + 50L), B0 = B0, U = U, V = V, P = s$P, Q = s$Q, sigma2 = sigma2,
       track = match(set, names(REG)))
}

# the 500 x 50 x 30 array; mr = share missing at random (NA: complete)
decomp_data <- function(snr, rep, mr = NA) {
  seed <- 2000000L + 100L * match(snr, SNR_GRID) + as.integer(rep) + if (is.na(mr)) 0L else 10000L * match(mr, MISS_GRID)
  dims <- c(500L, 50L, 30L)
  F <- cp_factors(dims, c(1, 0.6, 0.3), seed)
  S <- F[[1]] %*% t(comp_matrix(F[-1]))
  sigma2 <- mean(S^2) / snr
  set.seed(seed + 10L)
  Y <- array(S + matrix(rnorm(length(S), sd = sqrt(sigma2)), nrow = 500L), dims)
  mask <- array(TRUE, dims)
  if (!is.na(mr)) {
    set.seed(seed + 20L)
    M <- matrix(runif(length(S)) >= mr, nrow = 500L)
    for (i in which(rowSums(M) == 0)) M[i, sample.int(ncol(M), 1)] <- TRUE
    for (j in which(colSums(M) == 0)) M[sample.int(nrow(M), 1), j] <- TRUE
    mask <- array(M, dims)
  }
  list(kind = if (is.na(mr)) "F" else "M", set = if (is.na(mr)) "F" else paste0("M", round(100 * mr)),
       snr = snr, rep = rep, Y = Y, mask = mask, signal = array(S, dims), U = F[1], V = F[-1],
       Q = c(50L, 30L), sigma2 = sigma2, track = if (is.na(mr)) 10L else 20L + match(mr, MISS_GRID))
}

# complete array with 20% of mode-3 fibers missing (each row keeps one)
fiber_data <- function(snr, rep) {
  d <- decomp_data(snr, rep)
  set.seed(3000000L + 100L * match(snr, SNR_GRID) + rep)
  keep <- matrix(runif(500 * 50) >= 0.2, 500)
  for (i in which(rowSums(keep) == 0)) keep[i, sample.int(ncol(keep), 1)] <- TRUE
  d$mask <- array(rep(as.vector(keep), 30), dim(d$Y))
  d$kind <- "MF"; d$set <- "MF20"; d$track <- 21L
  d
}

sim_data <- function(set, snr, rep) {
  if (set %in% names(REG)) return(reg_data(set, snr, rep))
  if (set == "MF20") return(fiber_data(snr, rep))
  decomp_data(snr, rep, if (set == "F") NA else as.numeric(sub("M", "", set)) / 100)
}

# design, response and mask as evbtot() takes them (missing entries are NA)
design <- function(d) {
  if (d$kind == "R") return(list(X = d$X, Y = d$Y, mask = NULL))
  Y <- d$Y; if (d$kind != "F") Y[!d$mask] <- NA
  list(X = identity_design(dim(Y)[1]), Y = Y, mask = if (d$kind == "F") NULL else d$mask)
}

timed <- function(expr) { t0 <- proc.time()[[3]]; v <- expr; list(v = v, sec = proc.time()[[3]] - t0) }

# tournament start 1 of a rank, shared by every method
start_of <- function(d, des, R) {
  seed <- as.integer(50000000L + 1000000L * d$track + 100000L * match(d$snr, SNR_GRID) + 100L * d$rep + 10L * R + 1L)
  t <- timed(tournament_start(des$X, des$Y, R, obs_mask = des$mask, init_candidates = 50L, init_finalists = 5L, seed = seed))
  st <- t$v
  list(warm = st, sec = t$sec,
       start = list(U = lapply(st$U_mu, function(z) do.call(cbind, z)), V = lapply(st$V_mu, function(z) do.call(cbind, z))))
}

# the true factors as a start (EVB3-true)
oracle_start <- function(d) {
  U <- d$U; V <- d$V
  P <- if (d$kind == "R") d$P else nrow(U[[1]])
  tau <- cv <- matrix(0, length(V), 3)
  for (l in seq_along(V)) for (r in 1:3) {
    n2 <- sum(V[[l]][, r]^2)
    tau[l, r] <- max(1e-12, 0.1 * n2 / d$Q[l])
    cv[l, r] <- max(1e-6, (n2 + d$Q[l] * tau[l, r]) / d$Q[l])
  }
  list(U_mu = lapply(U, function(M) lapply(1:3, function(r) as.vector(M[, r]))),
       V_mu = lapply(V, function(M) lapply(1:3, function(r) as.vector(M[, r]))),
       Sigma_u = lapply(seq_along(U), function(k) lapply(1:3, function(r) diag(1e-3, P[k]))),
       tau_v = tau, c_u = outer(P, rep(1, 3)), c_v = cv, sigma2 = d$sigma2)
}

pred <- function(X, B) matrix(X, nrow = dim(X)[1]) %*% B
tail3 <- function(lam) { lam <- sort(lam, decreasing = TRUE); sum(utils::tail(lam, 3)) / max(sum(lam), 1e-300) }

# one result row; B is the coefficient or the fitted array as a matrix
row_of <- function(d, method, B, lam, sec, converged, elbo = NA, selected = NA, null_elbo = NA) {
  err <- if (d$kind == "R") relative_squared_error(d$B0, B)
         else if (d$kind == "F") relative_squared_error(d$signal, array(B, dim(d$Y)))
         else relative_squared_error(d$signal, array(B, dim(d$Y)), which(!d$mask))
  live <- length(lam) && all(is.finite(lam)) && max(lam) > 0
  data.frame(set = d$set, snr = d$snr, rep = d$rep, method = method, error = err,
             eff_rank = if (live) sum(lam > 0.01 * max(lam)) else 0L, converged = converged, sec = sec,
             selected_rank = selected, elbo = elbo, null_elbo = null_elbo,
             tail3 = if (live && length(lam) > 3) tail3(lam) else NA)
}
