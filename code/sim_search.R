## online Appendix C.3: deletion from rank 6 against a search that fits every
## rank from 1 to 6 (orders 6,1,...,5 and 1,...,6) and keeps the largest ELBO,
## three rounds of starts, 50 new data sets of R1, R2, R3 and F at SNR 0.05,
## 0.25, 1 and 5 (800 tasks). Every fit is timed for the time-budget comparison.
#Rscript code/sim_search.R <task> [out dir]    then    Rscript code/sim_search.R merge [out dir]

source("code/functions.R")
tasks <- expand.grid(set = c("R1", "R2", "R3", "F"), snr = c(0.05, 0.25, 1, 5), rep = 1:50, stringsAsFactors = FALSE)
clock <- function() proc.time()[[3]]
eff <- function(f) if (!length(f$lambda_r) || max(f$lambda_r) <= 0) 0L else sum(f$lambda_r > 0.01 * max(f$lambda_r))

search <- function(d, des, id) {
  rows <- ends <- list(); cache <- new.env()
  clocks <- c(PATH = 0, PATH_ASC = 0, DELETE = 0, AUTO_PRUNE = 0)
  start <- function(R, round) {
    key <- paste(R, round)
    if (is.null(cache[[key]])) {
      seed <- as.integer(300000000L + 1000L * id + 10L * R + round)
      t <- timed(tournament_start(des$X, des$Y, R, init_candidates = 50L, init_finalists = 5L, seed = seed))
      cache[[key]] <- list(state = t$v, sec = t$sec, seed = seed)
    }
    cache[[key]]
  }
  truth <- if (d$kind == "R") d$B0 else d$signal
  row <- function(f, method, round, event, score, done)
    data.frame(method = method, round = round, event = event, selected_rank = f$rank, effective_rank = eff(f),
               error = relative_squared_error(truth, f$B_hat), elbo = score, converged = isTRUE(f$converged), elapsed_sec = done)
  null_score <- -length(des$Y) / 2 * (log(2 * pi * mean(des$Y^2)) + 1)
  nf <- list(B_hat = matrix(0, prod(dim(des$X)[-1]), prod(dim(des$Y)[-1])), rank = 0L, lambda_r = numeric(), converged = TRUE)
  methods <- c("PATH", "PATH_ASC", "DELETE", if (d$kind == "F") "AUTO_PRUNE")
  for (m in methods) rows[[length(rows) + 1]] <- row(nf, m, 0L, "null", null_score, 0)
  for (round in 1:3) {
    # the order of the methods rotates, so no method always runs first
    for (m in methods[(seq_along(methods) + id + round - 3L) %% length(methods) + 1L]) {
      if (m %in% c("PATH", "PATH_ASC")) {
        for (R in if (m == "PATH_ASC") 1:6 else c(6L, 1:5)) {
          st <- start(R, round)
          a <- timed(evbtot(des$X, des$Y, R, init = st$state, eb_freeze = 5L, max_iter = MAX_ITER, tol = TOL, track_elbo = TRUE))
          clocks[m] <- clocks[m] + st$sec + a$sec
          rows[[length(rows) + 1]] <- row(a$v, m, round, "fit", utils::tail(a$v$elbo_trace, 1), clocks[m])
        }
      } else {
        # deletion; each fit inside evbtot_auto() is logged with its end time
        st <- start(6L, round); base <- clocks[m] + st$sec
        pkg <- environment(evbtot_auto); env <- new.env(parent = pkg); spent <- 0; t0 <- clock()
        env$evbtot_fast <- function(...) {
          f <- pkg$evbtot_fast(...); a <- clock()
          rows[[length(rows) + 1]] <<- row(f, m, round, "fit", utils::tail(f$elbo_trace, 1), base + clock() - t0 - spent)
          spent <<- spent + clock() - a
          f
        }
        auto <- evbtot_auto; environment(auto) <- env
        f <- suppressWarnings(auto(des$X, des$Y, 6L, init = st$state, prune = m == "AUTO_PRUNE", revive = FALSE,
                                   eb_freeze = 5L, max_iter = MAX_ITER, tol = TOL))
        # the returned fit, scored by the complete-data ELBO as the searches are
        score <- if (f$rank == 0) null_score else if (d$kind == "F") observed_decomp_elbo(des$Y, NULL, f) else
          evbtot:::.evb_state_elbo(matrix(des$X, nrow = dim(des$X)[1]), matrix(des$Y, nrow = dim(des$Y)[1]), f, f$P_dims, f$Q_dims)
        clocks[m] <- base + clock() - t0 - spent
        rows[[length(rows) + 1]] <- row(f, m, round, "return", score, clocks[m])
      }
      ends[[length(ends) + 1]] <- data.frame(method = m, round = round, end_sec = clocks[m])
    }
  }
  list(fits = do.call(rbind, rows), ends = do.call(rbind, ends))
}

contrasts <- function(methods) {
  x <- expand.grid(other = c("PATH_ASC", "DELETE", "AUTO_PRUNE"), base = c("PATH", "PATH_ASC"), stringsAsFactors = FALSE)
  x <- x[x$other %in% methods & x$base %in% methods & x$other != x$base, ]
  x$comparison <- paste0(x$other, "_vs_", x$base); x
}
# the fit with the largest ELBO among those finished within a time budget
select <- function(fits, ends) {
  rows <- list()
  add <- function(m, round, label, budget, view) {
    x <- fits[fits$method == m & fits$round <= round & fits$elapsed_sec <= budget + 1e-9, ]
    if (view == "converged") x <- x[x$converged, ]
    x <- x[is.finite(x$elbo), ]
    z <- x[order(-x$elbo, x$selected_rank, x$elapsed_sec), ][1, ]
    z$checkpoint <- label; z$view <- view; z$budget_sec <- budget
    rows[[length(rows) + 1]] <<- z
  }
  methods <- unique(ends$method)
  for (round in c(1L, 3L)) for (view in c("all", "converged")) {
    for (m in methods) add(m, round, paste0("full_round_", round), ends$end_sec[ends$method == m & ends$round == round], view)
    cc <- contrasts(methods)
    for (i in seq_len(nrow(cc))) {
      members <- c(cc$base[i], cc$other[i]); horizon <- min(ends$end_sec[ends$method %in% members & ends$round == round])
      for (fr in c(0.25, 0.5, 1)) for (m in members) add(m, round, paste0(cc$comparison[i], "_round_", round, "_fraction_", fr), horizon * fr, view)
    }
  }
  do.call(rbind, rows)
}

run_task <- function(i, out) {
  t <- tasks[i, ]
  d <- sim_data(t$set, t$snr, 100000L * i)    # new data sets, apart from those of the main simulation
  z <- search(d, design(d), i)
  s <- select(z$fits, z$ends)
  write.csv(cbind(data_id = i, setting = t$set, snr = t$snr, rep = t$rep, s), file.path(out, sprintf("selected_%03d.csv", i)), row.names = FALSE)
}

args <- commandArgs(TRUE)
out <- if (length(args) > 1) args[2] else "sim_search_out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (length(args) && args[1] == "merge") {
  s <- do.call(rbind, lapply(list.files(out, "^selected_.*csv$", full.names = TRUE), read.csv, colClasses = c(setting = "character")))
  keys <- c("data_id", "setting", "snr", "rep", "checkpoint", "view")
  vals <- c("error", "selected_rank", "effective_rank", "elbo", "converged", "budget_sec")
  p <- do.call(rbind, lapply(seq_len(nrow(cc <- contrasts(unique(s$method)))), function(i) {
    keep <- startsWith(s$checkpoint, "full_round_") | startsWith(s$checkpoint, paste0(cc$comparison[i], "_round_"))
    m <- merge(s[keep & s$method == cc$other[i], c(keys, vals)], s[keep & s$method == cc$base[i], c(keys, vals)], by = keys, suffixes = c("_new", "_base"))
    cbind(comparison = cc$comparison[i], m)
  }))
  p$error_ratio <- p$error_new / p$error_base
  p$time_ratio <- p$budget_sec_new / pmax(p$budget_sec_base, 1e-9)
  write.csv(p, file.path(out, "sim_search.csv"), row.names = FALSE)
} else if (length(args)) run_task(as.integer(args[1]), out)
