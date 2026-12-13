## hematology data (Section 5.1, online Appendix D.1). The observed entries,
## and apart from them the complete visits of monkeys with another visit, are
## split into 10 folds. Fold f of a design hides folds f to f + h - 1
## (cyclically) and is fitted on the rest: h = 2, 5 and 8 hide 20%, 50% and
## 80% of the observed entries (one split for the three), and h = 2 hides 20%
## of the complete visits, at most one visit of a monkey (40 fits in all):
##  main  visit mean, LOCF, feature mean, EVBTOT and ALS-EM at ranks
##        1-20 (5 starts), deletion from 20
##  cv    EVBTOT and ALS-EM ranks from 5 inner folds of the same kind,
##        refitted on the fold (20% designs); partitions 2-5 split the
##        training visits into other inner folds
##  del   deletion from working rank 10
##  cap   ALS-EM at ranks 2-12 and deletion from 20 with 30000 iterations
#Rscript code/app_hematology.R <task 1-180> [out dir]    then    Rscript code/app_hematology.R merge [out dir]

source("code/app_functions.R")
MAX_ITER <- 3000L; CAP <- 30000L; RANKS <- 1:20; INNER <- 5L
# seed of the split; 74001000 leaves the one-visit monkey without training
# entries in an 80% fit, so the entries take the next seed
designs <- data.frame(pattern = c("cells", "cells", "cells", "visits"), K = 10L, h = c(2L, 5L, 8L, 2L),
                      seed = c(74001001L, 74001001L, 74001001L, 74002000L))
grid <- do.call(rbind, lapply(1:4, function(p) data.frame(p = p, pattern = designs$pattern[p], K = designs$K[p], h = designs$h[p],
                                                          seed = designs$seed[p], fold = seq_len(designs$K[p]))))
tasks <- rbind(cbind(kind = "main", grid, wr = 20L, part = 1L), cbind(kind = "cv", grid[grid$h == 2, ], wr = NA, part = 1L),
               merge(cbind(kind = "cv", grid[grid$pattern == "visits", ], wr = NA), data.frame(part = 2:5)),
               cbind(kind = "del", grid, wr = 10L, part = 1L), cbind(kind = "cap", grid, wr = 20L, part = 1L))

run_task <- function(i, out) {
  q <- tasks[i, ]; ir <- load_irondef()
  hidden <- fold_masks(ir$native, q$pattern, q$K, q$seed, q$h)[[q$fold]]
  train <- ir$native & !hidden
  sz <- standardize(ir$Y, train); Z <- sz$Z
  Zt <- Z; Zt[!train] <- NA
  idx <- which(hidden)
  rows <- list()
  # sums of squares kept with the error, so a pattern's folds can be pooled
  add <- function(..., est) rows[[length(rows) + 1]] <<- data.frame(pattern = q$pattern, K = q$K, h = q$h, fold = q$fold, ...,
    rse_hidden = rse(Z, est, idx), sse = sum((Z[idx] - est[idx])^2), sst = sum(Z[idx]^2))
  seeds <- function(R) 75000000L + 100000L * q$p + 1000L * q$fold + 10L * R + 1:5

  if (q$kind == "main") {
    base <- list("feature mean" = restandardize(array(rep(sz$feature_mean, each = prod(dim(Z)[1:2])), dim(Z)), sz),
                 "visit mean" = impute_visit_mean(Z, train), "LOCF" = impute_locf(Z, train))
    for (m in names(base)) add(method = m, rank = NA, eff_rank = NA, score = NA, iterations = NA, converged = NA, sec = NA, est = base[[m]])
    for (R in RANKS) {
      ev <- evb_starts(Zt, train, R, seeds(R), MAX_ITER); te <- ev$table[ev$start, ]
      add(method = "EVBTOT", rank = R, eff_rank = eff_of(ev$fit$lambda_r), score = ev$fit$obs_elbo, iterations = te$iterations,
          converged = te$converged, sec = sum(ev$table$sec), est = array(ev$fit$B_hat, dim(Z)))
      al <- alsem_starts(Zt, train, R, ev$starts, MAX_ITER); ta <- al$table[al$start, ]
      add(method = "ALS-EM", rank = R, eff_rank = eff_of(amplitudes(als_factors(al$fit))), score = al$score, iterations = ta$iterations,
          converged = ta$converged, sec = sum(al$table$sec), est = array(al$fit$B_hat, dim(Z)))
    }
  }
  if (q$kind == "cap") {
    X <- identity_design(dim(Z)[1])
    for (R in 2:12) {
      al <- alsem_starts(Zt, train, R, lapply(seeds(R), function(s) tournament_start(X, Zt, R, obs_mask = train, seed = s)), CAP)
      ta <- al$table[al$start, ]
      add(method = "ALS-EM", rank = R, eff_rank = eff_of(amplitudes(als_factors(al$fit))), score = al$score, iterations = ta$iterations,
          converged = ta$converged, sec = sum(al$table$sec), est = array(al$fit$B_hat, dim(Z)))
    }
  }
  if (q$kind %in% c("main", "del", "cap")) {
    a <- evb_auto(Zt, train, q$wr, 75900000L + 1000L * q$p + q$fold, if (q$kind == "cap") CAP else MAX_ITER); f <- a$fit
    add(method = "EVB_AUTO", rank = q$wr, eff_rank = eff_of(f$lambda_r), score = if (f$selected_rank == 0) NA else f$obs_elbo,
        iterations = f$iterations, converged = f$converged, sec = a$sec, est = array(f$B_hat, dim(Z)))
  }
  if (q$kind == "cv") {
    inner <- list()
    vm <- fold_masks(train, q$pattern, INNER, 77000000L + 1000000L * (q$part - 1L) + 1000L * q$p + 10L * q$fold)
    for (k in seq_len(INNER)) {
      itr <- train & !vm[[k]]
      Zi <- standardize(ir$Y, itr)$Z; Zit <- Zi; Zit[!itr] <- NA
      for (R in RANKS) {
        ev <- evb_starts(Zit, itr, R, 76000000L + 100000L * q$p + 1000L * q$fold + 100L * k + 10L * R + 1:2, MAX_ITER)
        al <- alsem_starts(Zit, itr, R, ev$starts, MAX_ITER)
        inner[[length(inner) + 1]] <- data.frame(split = k, rank = R, method = c("EVBTOT", "ALS-EM"),
          rse = c(rse(Zi, array(ev$fit$B_hat, dim(Zi)), which(vm[[k]])), rse(Zi, array(al$fit$B_hat, dim(Zi)), which(vm[[k]]))))
      }
    }
    inner <- do.call(rbind, inner)
    pick <- function(m) { s <- aggregate(rse ~ rank, inner[inner$method == m, ], mean); s$rank[which.min(s$rse)] }
    Re <- pick("EVBTOT"); ev <- evb_starts(Zt, train, Re, seeds(Re), MAX_ITER)
    Ra <- pick("ALS-EM"); X <- identity_design(dim(Z)[1])
    al <- alsem_starts(Zt, train, Ra, lapply(seeds(Ra), function(s) tournament_start(X, Zt, Ra, obs_mask = train, seed = s)), MAX_ITER)
    for (j in seq_len(nrow(inner)))
      rows[[length(rows) + 1]] <- data.frame(pattern = q$pattern, K = q$K, h = q$h, fold = q$fold, partition = q$part, stage = "inner",
                                             split = inner$split[j], method = inner$method[j], rank = inner$rank[j], rse_hidden = inner$rse[j], sse = NA, sst = NA)
    add(partition = q$part, stage = "outer", split = NA, method = "EVBTOT", rank = Re, est = array(ev$fit$B_hat, dim(Z)))
    add(partition = q$part, stage = "outer", split = NA, method = "ALS-EM", rank = Ra, est = array(al$fit$B_hat, dim(Z)))
  }
  write.csv(cbind(kind = q$kind, do.call(rbind, rows)), file.path(out, sprintf("task_%03d.csv", i)), row.names = FALSE)
}

args <- commandArgs(TRUE)
out <- if (length(args) > 1) args[2] else "hematology_out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (length(args) && args[1] == "merge") {
  f <- list.files(out, "^task_.*csv$", full.names = TRUE)
  d <- lapply(f, read.csv); kind <- vapply(d, function(z) z$kind[1], "")
  write.csv(do.call(rbind, d[kind == "main"])[-1], file.path(out, "hematology.csv"), row.names = FALSE)
  write.csv(do.call(rbind, d[kind == "cv"])[-1], file.path(out, "hematology_cv.csv"), row.names = FALSE)
  write.csv(do.call(rbind, d[kind == "del"])[-1], file.path(out, "hematology_del.csv"), row.names = FALSE)
  write.csv(do.call(rbind, d[kind == "cap"])[-1], file.path(out, "hematology_cap.csv"), row.names = FALSE)
} else if (length(args)) run_task(as.integer(args[1]), out)
