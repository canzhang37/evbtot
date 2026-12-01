## simulation of Section 4: every method on one data set per task
## R1-R3, F, M20, M50, M80, MF20 at eight SNRs, 100 replicates (6400 tasks)
#Rscript code/sim_main.R <task> [out dir]    then    Rscript code/sim_main.R merge [out dir]

source("code/functions.R")
SETS <- c("R1", "R2", "R3", "F", "M20", "M50", "M80", "MF20")
tasks <- expand.grid(set = SETS, snr = SNR_GRID, rep = 1:100, stringsAsFactors = FALSE)

run_task <- function(i, out) {
  t <- tasks[i, ]
  d <- sim_data(t$set, t$snr, t$rep)
  des <- design(d)
  st <- list("3" = start_of(d, des, 3L), "6" = start_of(d, des, 6L))
  rows <- list()
  add <- function(...) rows[[length(rows) + 1]] <<- row_of(d, ...)
  miss <- d$kind %in% c("M", "MF")

  # ALS (least squares, CP-ALS or ALS-EM) and ridge at ranks 3 and 6
  for (R in c(3L, 6L)) {
    s <- st[[as.character(R)]]
    if (d$kind == "R") {
      a <- timed(tot_ls(d$X, d$Y, R, init = s$start, max_iter = MAX_ITER, tol = TOL, seed = 800000L + 100L * d$rep + R))
      add(paste0("ALS", R), a$v$B_hat, a$v$lambda_r, a$sec, isTRUE(a$v$converged))
      # ridge penalty from validation data, relative to X's mean column SS
      a <- timed({
        sc <- max(mean(colSums(matrix(d$X, nrow = dim(d$X)[1])^2)), 1e-12)
        fits <- lapply(seq_along(RIDGE_GRID), function(j)
          tot_ridge(d$X, d$Y, R, lambda = RIDGE_GRID[j] * sc, init = s$start, max_iter = MAX_ITER, tol = TOL,
                    seed = 810000L + 1000L * R + 100L * d$rep + j))
        val <- sapply(fits, function(f) relative_squared_error(d$Y_val, array(pred(d$X_val, f$B_hat), dim(d$Y_val))))
        fits[[which.min(val)]]
      })
      add(paste0("RIDGE", R), a$v$B_hat, a$v$lambda_r, a$sec, isTRUE(a$v$converged))
    } else if (d$kind == "F") {
      a <- timed(cp_als(d$Y, R, init = list(factors = c(s$start$U, s$start$V)), max_iter = MAX_ITER, tol = TOL,
                        seed = 820000L + 100L * d$rep + R, cores = 1L, return_reconstruction = TRUE))
      add(paste0("ALS", R), matrix(a$v$reconstruction, nrow = 500), a$v$lambda_r, a$sec, isTRUE(a$v$converged))
    } else {
      a <- timed(cp_als_em(des$Y, R, obs_mask = d$mask, init = s$start, inner_sweeps = 2L, max_em = MAX_ITER,
                           em_tol = TOL, seed = 830000L + 100L * d$rep + R))
      add(paste0("ALS", R), a$v$B_hat, a$v$lambda_r, a$sec, isTRUE(a$v$converged) || isTRUE(a$v$em_converged))
    }
  }

  # EVBTOT at ranks 3 and 6; with missing entries masked (and *_FILL refilling)
  for (R in c(3L, 6L)) {
    s <- st[[as.character(R)]]
    for (m in if (miss) c(TRUE, FALSE) else FALSE) {
      a <- timed(suppressWarnings(evbtot(des$X, des$Y, R, init = s$warm, obs_mask = des$mask, masked = m,
                                         eb_freeze = EB_FREEZE, max_iter = MAX_ITER, tol = TOL, track_elbo = TRUE)))
      elbo <- if (m) a$v$obs_elbo else utils::tail(a$v$elbo_trace, 1)
      add(paste0("EVB", R, if (miss && !m) "_FILL"), a$v$B_hat, a$v$lambda_r, a$sec + s$sec, a$v$converged, elbo)
    }
  }

  # deletion from working rank 6, and EVBTOT at rank 3 from the truth
  s <- st[["6"]]
  for (m in if (miss) c(TRUE, FALSE) else NA) {
    a <- timed(suppressWarnings(evbtot_auto(des$X, des$Y, 6L, obs_mask = des$mask, init = s$warm, masked = if (is.na(m)) NULL else m,
                                            max_iter = MAX_ITER, seed = 100000L + 100L * d$rep)))
    y <- if (miss) des$Y[d$mask] else des$Y
    nul <- -length(y) / 2 * (log(2 * pi * mean(y^2)) + 1)
    add(if (isFALSE(m)) "AUTO_FILL" else "AUTO", a$v$B_hat, a$v$lambda_r, a$sec + s$sec, a$v$converged,
        utils::tail(a$v$steps$elbo, 1), a$v$selected_rank, nul)
  }
  a <- timed(suppressWarnings(evbtot(des$X, des$Y, 3L, init = oracle_start(d), obs_mask = des$mask, masked = miss,
                                     first_stage = 0L, eb_freeze = EB_FREEZE, max_iter = MAX_ITER, tol = TOL, track_elbo = TRUE)))
  add("ORACLE", a$v$B_hat, a$v$lambda_r, a$sec, a$v$converged, if (miss) a$v$obs_elbo else utils::tail(a$v$elbo_trace, 1))

  res <- do.call(rbind, rows)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(res, file.path(out, sprintf("task_%04d.csv", i)), row.names = FALSE)
}

args <- commandArgs(TRUE)
out <- if (length(args) > 1) args[2] else "sim_main_out"
if (length(args) && args[1] == "merge") {
  f <- list.files(out, "^task_.*csv$", full.names = TRUE)
  # set as text, or a file with only F rows reads it as FALSE
  write.csv(do.call(rbind, lapply(f, read.csv, colClasses = c(set = "character"))), file.path(out, "sim_main.csv"), row.names = FALSE)
} else if (length(args)) run_task(as.integer(args[1]), out)
