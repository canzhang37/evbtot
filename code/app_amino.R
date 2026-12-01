## amino-acid data (online Appendix D.3): fixed ranks 1-10 from 20 starts, and deletion from
## working ranks 10, 20 and 30 (five seeds each)
#Rscript code/app_amino.R reference    (first: the reference fit)
#Rscript code/app_amino.R <task 1-25> [out dir]    then    Rscript code/app_amino.R merge [out dir]

source("code/app_functions.R")
MAX_ITER <- 20000L
REF <- file.path(Sys.getenv("EVBTOT_RESULTS", "results"), "amino_reference.rds")
tasks <- rbind(data.frame(kind = "fixed", rank = 1:10, seed = NA),
               data.frame(kind = "auto", rank = rep(c(10L, 20L, 30L), each = 5), seed = rep(1:5, 3)))

reference <- function() {
  am <- load_amino(); X <- identity_design(dim(am$Y)[1])
  starts <- lapply(70000000L + 1:30, function(s) tournament_start(X, am$Y, 3L, obs_mask = am$mask, seed = s))
  F <- als_factors(alsem_starts(am$Y, am$mask, 3L, starts, MAX_ITER)$fit)
  # spectra get unit norm and a positive sum; the scale goes to the samples
  for (m in 2:3) {
    nr <- sqrt(colSums(F[[m]]^2)); sg <- sign(colSums(F[[m]])); sg[sg == 0] <- 1
    F[[m]] <- sweep(F[[m]], 2, nr * sg, "/"); F[[1]] <- sweep(F[[1]], 2, nr * sg, "*")
  }
  cc <- abs(stats::cor(F[[1]], am$conc))
  acid <- integer(3); left <- seq_len(ncol(am$conc))
  for (r in order(apply(cc, 1, max), decreasing = TRUE)) { k <- left[which.max(cc[r, left])]; acid[r] <- k; left <- setdiff(left, k) }
  saveRDS(list(factors = F, acid = colnames(am$conc)[acid], acid_col = acid), REF)
}

run_task <- function(i, out) {
  t <- tasks[i, ]; am <- load_amino(); ref <- readRDS(REF)
  if (t$kind == "fixed") {
    R <- t$rank
    ev <- evb_starts(am$Y, am$mask, R, 73000000L + 1000L * R + 1:20, MAX_ITER)
    al <- alsem_starts(am$Y, am$mask, R, ev$starts, MAX_ITER)
    te <- ev$table[ev$start, ]; ta <- al$table[al$start, ]
    res <- rbind(amino_row(am, ref, "EVBTOT", R, factors_of(ev$fit), ev$fit$B_hat,
                           list(best_start = ev$start, score = ev$fit$obs_elbo, iterations = te$iterations, converged = te$converged,
                                sec = sum(ev$table$sec), seed = NA, selected_rank = NA)),
                 amino_row(am, ref, "ALS-EM", R, als_factors(al$fit), al$fit$B_hat,
                           list(best_start = al$start, score = al$score, iterations = ta$iterations, converged = ta$converged,
                                sec = sum(al$table$sec), seed = NA, selected_rank = NA)))
    # loadings of the rank-10 fits, for the amplitudes in Figure D3
    if (R == 10) write.csv(rbind(loadings_long(am, ref, "REFERENCE", 3L, NA, ref$factors),
                                 loadings_long(am, ref, "EVBTOT", R, ev$start, factors_of(ev$fit)),
                                 loadings_long(am, ref, "ALS-EM", R, al$start, als_factors(al$fit))),
                           file.path(out, "amino_rank10_loadings.csv"), row.names = FALSE)
  } else {
    a <- evb_auto(am$Y, am$mask, t$rank, 73500000L + t$seed, MAX_ITER)
    f <- a$fit; zero <- f$selected_rank == 0
    res <- amino_row(am, ref, "EVB_AUTO", t$rank, if (zero) NULL else factors_of(f), f$B_hat,
                     list(best_start = NA, score = if (zero) NA else f$obs_elbo, iterations = f$iterations, converged = f$converged,
                          sec = a$sec, seed = t$seed, selected_rank = f$selected_rank))
  }
  write.csv(res, file.path(out, sprintf("task_%02d.csv", i)), row.names = FALSE)
}

args <- commandArgs(TRUE)
out <- if (length(args) > 1) args[2] else "amino_out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (length(args) && args[1] == "reference") reference()
if (length(args) && args[1] == "merge") {
  d <- do.call(rbind, lapply(list.files(out, "^task_.*csv$", full.names = TRUE), read.csv))
  write.csv(d[d$method != "EVB_AUTO", ], file.path(out, "amino_fixed.csv"), row.names = FALSE)
  write.csv(d[d$method == "EVB_AUTO", ], file.path(out, "amino_auto.csv"), row.names = FALSE)
}
if (length(args) && !args[1] %in% c("reference", "merge")) run_task(as.integer(args[1]), out)
