## online Appendix B.2: computing time against size, SNR 1, 3 replicates (60 tasks):
## N x 50 x 30 factorization; 20 -> Q1 x 30 and P1 x 30 -> 20 regression (N = 500);
## 20 -> 50 x 30 regression with N from 250 to 4000
#Rscript code/sim_time.R <task> [out dir]    then    Rscript code/sim_time.R merge [out dir]

source("code/functions.R")
SIZES <- list(F_N = c(250L, 500L, 1000L, 2000L, 4000L), R3_Q = c(25L, 50L, 100L, 200L, 400L),
              R3_N = c(250L, 500L, 1000L, 2000L, 4000L), R2_P = c(25L, 50L, 100L, 200L, 400L))
tasks <- do.call(rbind, lapply(names(SIZES), function(a) expand.grid(axis = a, rep = 1:3, size = SIZES[[a]], stringsAsFactors = FALSE)))

size_data <- function(axis, size, rep) {
  seed <- 420000000L + 1000000L * match(axis, names(SIZES)) + 1000L * size + rep
  if (axis == "F_N") {
    F <- cp_factors(c(size, 50L, 30L), c(1, 0.6, 0.3), seed)
    S <- F[[1]] %*% t(comp_matrix(F[-1]))
    set.seed(seed + 1L)
    return(list(X = identity_design(size), Y = array(S + matrix(rnorm(length(S), sd = sqrt(mean(S^2))), nrow(S)), c(size, 50L, 30L)), reg = FALSE))
  }
  P <- switch(axis, R2_P = c(size, 30L), 20L); Q <- switch(axis, R3_Q = c(size, 30L), R3_N = c(50L, 30L), R2_P = 20L)
  N <- if (axis == "R3_N") size else 500L
  B0 <- comp_matrix(cp_factors(P, c(1, 0.6, 0.3), seed)) %*% t(comp_matrix(cp_factors(Q, NULL, seed + 100L)))
  set.seed(seed + 1L)
  X <- array(rnorm(N * prod(P)), c(N, P)); S <- matrix(X, N) %*% B0
  list(X = X, Y = array(S + matrix(rnorm(length(S), sd = sqrt(mean(S^2))), N), c(N, Q)), reg = TRUE)
}

run_task <- function(i, out) {
  t <- tasks[i, ]; d <- size_data(t$axis, t$size, t$rep)
  seed <- 430000000L + 1000L * t$size + t$rep
  t3 <- timed(tournament_start(d$X, d$Y, 3L, init_candidates = 50L, init_finalists = 5L, seed = seed))
  t6 <- timed(tournament_start(d$X, d$Y, 6L, init_candidates = 50L, init_finalists = 5L, seed = seed + 1L))
  # seconds per iteration from a short and a long random-start run;
  # small problems repeat both until the long runs reach about 2 s
  evb_run <- function(n) timed(evbtot(d$X, d$Y, 3L, init = "random", eb_freeze = EB_FREEZE, max_iter = n, tol = 1e-300, seed = seed))
  als_run <- function(n) timed(if (d$reg) tot_ls(d$X, d$Y, 3L, max_iter = n, tol = 1e-300, seed = seed)
                               else cp_als(d$Y, 3L, max_iter = n, tol = 1e-300, seed = seed, cores = 1L))
  its <- function(f) if (!is.null(f$iterations)) f$iterations else f$em_iterations
  per <- function(run, n1, n2) {
    a <- run(n1); b <- run(n2); sweeps <- its(b$v) - its(a$v)
    k <- max(1L, min(50L, ceiling(2 / max(b$sec, 0.01))))
    ta <- a$sec + sum(vapply(seq_len(k - 1), function(j) run(n1)$sec, 1))
    tb <- b$sec + sum(vapply(seq_len(k - 1), function(j) run(n2)$sec, 1))
    (tb - ta) / (k * sweeps)
  }
  e <- timed(suppressWarnings(evbtot(d$X, d$Y, 3L, init = t3$v, eb_freeze = EB_FREEZE, max_iter = MAX_ITER, tol = TOL)))
  a <- timed(suppressWarnings(evbtot_auto(d$X, d$Y, 6L, init = t6$v, max_iter = MAX_ITER, seed = seed + 2L)))
  write.csv(data.frame(axis = t$axis, size = t$size, rep = t$rep, evb_sweep_sec = per(evb_run, 10L, 60L),
                       als_sweep_sec = per(als_run, 3L, 220L), evb3_sec = e$sec, evb3_iter = e$v$iterations,
                       auto_sec = a$sec, auto_rank = a$v$selected_rank),
            file.path(out, sprintf("task_%02d.csv", i)), row.names = FALSE)
}

args <- commandArgs(TRUE)
out <- if (length(args) > 1) args[2] else "sim_time_out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (length(args) && args[1] == "merge") {
  write.csv(do.call(rbind, lapply(list.files(out, "^task_.*csv$", full.names = TRUE), read.csv)), file.path(out, "sim_time.csv"), row.names = FALSE)
} else if (length(args)) run_task(as.integer(args[1]), out)
