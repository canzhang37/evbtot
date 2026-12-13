## every number in the article and the online appendices, from the result files,
## with a check for each claim made in words; also prints the table rows
## run from the top folder: Rscript code/CollectResults.R
## (the first run writes results/numbers.csv, later runs compare with it)

RES <- Sys.getenv("EVBTOT_RESULTS", "results")
SETS <- c("R1", "R2", "R3", "F", "M20", "M50", "M80", "MF20")
SNR <- c(0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 5)
rd <- function(f, text = character(), ...)
  read.csv(file.path(RES, f), colClasses = setNames(rep("character", length(text)), text), stringsAsFactors = FALSE, ...)
out <- list()
put <- function(name, value) { out[[name]] <<- value; invisible(value) }
got <- function(name) out[[name]]
# a comparison with a missing value counts as false, as in pandas
nz <- function(b) !is.na(b) & b
fac <- function(x) factor(x, levels = sort(unique(x), method = "radix"))
by1 <- function(x, g, f = median) { v <- tapply(x, fac(g), f); setNames(as.vector(v), names(v)) }
by2 <- function(x, g1, g2, f = median) tapply(x, list(fac(g1), fac(g2)), f)
# pandas leaves out missing values in every summary, and so do these
min <- function(..., na.rm = TRUE) base::min(..., na.rm = na.rm)
max <- function(..., na.rm = TRUE) base::max(..., na.rm = na.rm)
sum <- function(..., na.rm = TRUE) base::sum(..., na.rm = na.rm)
range <- function(..., na.rm = TRUE) base::range(..., na.rm = na.rm)
mean <- function(x, ...) base::mean(x, na.rm = TRUE, ...)
median <- function(x, na.rm = TRUE, ...) stats::median(x, na.rm = na.rm, ...)
med <- median
mean_ <- mean
num <- function(x) as.numeric(as.character(x))
# Python's text for a float, as in labels like "month6 10.0"
py_float <- function(x) {
  if (is.na(x)) return("")
  for (p in 1:17) { s <- sprintf(paste0("%.", p - 1L, "e"), x); if (as.numeric(s) == x) break }
  m <- regmatches(s, regexec("^(-?)([0-9])\\.?([0-9]*)e([-+][0-9]+)$", s))[[1L]]
  dg <- sub("0+$", "", paste0(m[3L], m[4L])); if (dg == "") dg <- "0"
  e <- as.integer(m[5L])
  if (e >= 16L || e < -4L)
    return(paste0(m[2L], substr(dg, 1L, 1L), if (nchar(dg) > 1L) paste0(".", substring(dg, 2L)),
                  "e", if (e < 0L) "-" else "+", sprintf("%02d", abs(e))))
  if (e < 0L) return(paste0(m[2L], "0.", strrep("0", -e - 1L), dg))
  dg <- paste0(dg, strrep("0", max(0L, e + 1L - nchar(dg))))
  fp <- substring(dg, e + 2L)
  paste0(m[2L], substr(dg, 1L, e + 1L), ".", if (fp == "") "0" else fp)
}
py_text <- function(v) {
  if (is.logical(v)) return(if (v) "True" else "False")
  if (is.character(v)) return(v)
  if (is.integer(v)) return(as.character(v))
  py_float(v)
}
# rows keyed by idx, one column per value of col (as a pandas pivot)
pivot <- function(df, idx, val, col = "method") {
  df <- df[stats::complete.cases(df[idx]), , drop = FALSE]
  keys <- unique(df[idx])
  keys <- keys[do.call(order, c(unname(as.list(keys)), method = "radix")), , drop = FALSE]
  kk <- do.call(paste, c(keys, sep = "|")); dk <- do.call(paste, c(df[idx], sep = "|"))
  lev <- sort(unique(df[[col]]), method = "radix")
  stopifnot(!anyDuplicated(paste(dk, df[[col]])))
  m <- matrix(NA_real_, nrow(keys), length(lev), dimnames = list(kk, lev))
  m[cbind(match(dk, kk), match(df[[col]], lev))] <- as.numeric(df[[val]])
  rownames(keys) <- kk
  structure(m, keys = keys)
}
kcol <- function(p, name) attr(p, "keys")[[name]]

# ---- simulation
d <- rd("sim_main.csv", text = "set")
d$converged <- as.logical(d$converged)
ix <- unique(d[c("set", "snr", "rep")])
ix <- ix[order(ix$set, ix$snr, ix$rep, method = "radix"), ]
ikey <- paste(ix$set, ix$snr, ix$rep, sep = "|")
meths <- sort(unique(d$method), method = "radix")
wide <- function(v) {
  m <- matrix(NA_real_, nrow(ix), length(meths), dimnames = list(ikey, meths))
  m[cbind(match(paste(d$set, d$snr, d$rep, sep = "|"), ikey), match(d$method, meths))] <- as.numeric(d[[v]])
  m
}
w <- wide("error"); k <- wide("eff_rank"); sel <- wide("selected_rank")
gs <- ix$set
stopifnot(all(table(gs) == 800), nrow(w) == 6400)
REG <- c("R1", "R2", "R3")
IMP <- c("M20", "M50", "M80", "MF20")
md <- tapply(d$error, list(fac(d$set), fac(d$snr), fac(d$method)), med)
rows_of <- function(s, snr = NULL) gs == s & (if (is.null(snr)) TRUE else ix$snr == snr)

# median paired ratio over the 800 replicates of each setting
pr <- function(a, b) {
  r <- w[, a] / w[, b]
  r[is.infinite(r)] <- NA
  by1(r, gs, med)
}
# ratio of the medians, by setting and SNR
rm_ <- function(a, b) md[, , a] / md[, , b]

tab <- data.frame(e3r = pr("EVB3", "RIDGE3")[SETS], e3a = pr("EVB3", "ALS3")[SETS], e6r = pr("EVB6", "RIDGE6")[SETS],
                  e6a = pr("EVB6", "ALS6")[SETS], u6 = pr("AUTO", "EVB6")[SETS], uo = pr("AUTO", "ORACLE")[SETS],
                  r3 = 100 * by1(nz(sel[, "AUTO"] == 3), gs, mean)[SETS], row.names = SETS)
for (s in SETS) for (cc in names(tab)) if (!is.na(tab[s, cc])) put(paste0("tab_", cc, "_", s), tab[s, cc])
stopifnot(all(sel[, "AUTO"] <= 3))                                   # never above the generating rank
dr <- d[!is.na(d$selected_rank), ]
stopifnot(nrow(dr) == 9600, dr$selected_rank == dr$eff_rank)         # every deletion fit: selected = effective rank

# Monte Carlo error of a plotted median, by bootstrap over replicates
set.seed(1)
rel <- numeric(0)
for (s in sort(unique(gs), method = "radix")) for (snr in SNR) {
  z <- w[rows_of(s, snr), , drop = FALSE]
  for (m in c("ALS3", "ALS6", "RIDGE3", "RIDGE6", "EVB3", "EVB6", "AUTO", "ORACLE")) {
    v <- if (m %in% colnames(z)) z[, m] else numeric(0)
    v <- v[!is.na(v)]
    if (length(v) && median(v) > 0) {
      b <- matrix(v[sample.int(length(v), 500L * length(v), replace = TRUE)], 500L)
      mb <- apply(b, 1L, median)
      rel <- c(rel, sqrt(mean((mb - mean(mb))^2)) / median(v))
    }
  }
}
put("mcse_share_below5", mean(rel < 0.05))
# only the plotted points; the share moves between 97.0% and 97.5%
# with the random numbers, so the text gives it rounded
stopifnot(length(rel) == 432, round(100 * got("mcse_share_below5")) == 97)

# correct rank: EVBTOT against least squares and ridge
e3a <- rm_("EVB3", "ALS3"); e3r <- rm_("EVB3", "RIDGE3")
low <- colnames(e3a)[num(colnames(e3a)) <= 1]
stopifnot(e3a[c("R1", "R2"), low] < 1, colnames(e3a)[apply(e3a[c("R1", "R2"), ], 1L, which.min)] == "0.01")
stopifnot(rowSums(e3r[REG, ] < 1) >= 5)
stopifnot(md["R2", "0.01", "RIDGE3"] < min(md["R2", "0.01", "EVB3"], md["R2", "0.01", "ALS3"]))
f3 <- mean(nz(w[rows_of("F"), "EVB3"] < w[rows_of("F"), "ALS3"]))
put("F_evb3_beats_als3", f3)
stopifnot(round(100 * f3) == 93, names(which.min(e3a["F", ])) == "0.01")
# overspecified rank
stopifnot(as.matrix(tab[REG, c("e6a", "e6r")]) < 0.5)
stopifnot(sapply(c("F", IMP), function(s) all(nz(w[rows_of(s), "EVB6"] < w[rows_of(s), "ALS6"]))))
r63 <- pr("EVB6", "EVB3")
b63 <- c(pr("ALS6", "ALS3"), na.omit(pr("RIDGE6", "RIDGE3")))
put("r63_evb_min", min(r63)); put("r63_evb_max", max(r63)); put("r63_base_min", min(b63)); put("r63_base_max", max(b63))
stopifnot(round(min(r63), 2) == 1.00, round(max(r63), 2) == 1.22)
stopifnot(round(min(b63), 1) == 1.8, round(max(b63), 1) == 3.2)
f6 <- d[d$set == "F" & d$method == "EVB6", ]
put("F_evb6_eff", mean(f6$eff_rank)); put("F_evb6_tail3", median(f6$tail3))
stopifnot(round(mean(f6$eff_rank), 2) == 5.27, round(100 * median(f6$tail3), 1) == 3.8)
stopifnot(r63[c("R3", "F", "M20", "M50", "MF20")] > 1.05)
# the same ratios by setting, as the sentence gives them
stopifnot(round(r63[c("R1", "R2", "M80")], 2) == 1.00)
r63o <- r63[setdiff(names(r63), c("R1", "R2", "M80"))]
stopifnot(round(min(r63o), 2) == 1.11, round(max(r63o), 2) == 1.22)
a63 <- pr("ALS6", "ALS3"); g63 <- na.omit(pr("RIDGE6", "RIDGE3"))
stopifnot(round(c(min(a63), max(a63), min(g63), max(g63)), 1) == c(2.1, 3.2, 1.8, 2.9))

# backward deletion against the oracle fit and against EVB6
uo <- rm_("AUTO", "ORACLE"); u6 <- rm_("AUTO", "EVB6")
short <- c(paste("R1", c("0.05", "0.1", "0.25", "0.5", "1")), "R2 0.25", "F 0.01", paste("M80", c("0.01", "0.05", "0.1")))
hi5 <- which(nz(uo > 1.05), arr.ind = TRUE)
stopifnot(setequal(paste(rownames(uo)[hi5[, 1]], colnames(uo)[hi5[, 2]]), short))   # the only cells more than 5% above the oracle fit
for (cl in strsplit(short, " ")) {
  r <- rows_of(cl[1], num(cl[2]))
  stopifnot(mean(k[r, "AUTO"]) < mean(k[r, "ORACLE"]))
}
FM <- c("F", "M20", "M50", "MF20")
stopifnot(u6[FM, ] < 1)
stopifnot(sapply(c(2, 5), function(s) mean(nz(k[rows_of("R3", s), "EVB6"] > 3)) > 0.5))
stopifnot(k[rows_of("R3"), "AUTO"] == 3)
# ALS3 at the generating rank against deletion, SNR 0.1 or lower
ua <- rm_("AUTO", "ALS3")
stopifnot(ua[, c("0.01", "0.05", "0.1")] < 1)
# the masked against the refilling updates
uf <- rm_("AUTO", "AUTO_FILL")[IMP, ]
put("auto_fill_min", min(uf)); put("auto_fill_max", max(uf))
stopifnot(abs(uf - 1) <= 0.04)
# supplement: masked against refilling updates, by setting and SNR
stopifnot(round(min(uf), 2) == 0.96, round(max(uf), 2) == 1.00)
r3f <- rm_("EVB3", "EVB3_FILL")[IMP, ]
m80w <- r3f["M80", c("0.25", "0.5", "1")]
stopifnot(round(100 * (1 - c(max(m80w), min(m80w)))) == c(26, 83))
rest <- r3f; rest["M80", c("0.25", "0.5", "1")] <- NA
stopifnot(abs(rest[!is.na(rest)] - 1) < 0.10)
stopifnot(u6["R1", c("0.05", "0.1", "0.25", "0.5", "1")] > 1)          # in R1 the fit at rank 6 was more accurate
# 80% missing: the ELBO of the deletion fit against that of the oracle fit
ea <- d[d$set == "M80" & d$method == "AUTO", ]
eo <- d[d$set == "M80" & d$method == "ORACLE", ]
pair80 <- function(snr) {
  a8 <- ea[ea$snr == snr, ]; o8 <- eo[eo$snr == snr, ]
  o8 <- o8[match(a8$rep, o8$rep), ]
  list(a = a8, o = o8, bad = nz(a8$error > 1.05 * o8$error))
}
for (p in list(list(0.05, TRUE), list(0.1, FALSE))) {
  z <- pair80(p[[1]]); b <- z$bad
  stopifnot(sum(b) > 0, if (p[[2]]) all(z$a$elbo[b] >= z$o$elbo[b] - 1e-6) else all(z$o$elbo[b] > z$a$elbo[b]))
}
for (p in list(c(0.01, 59), c(0.05, 66), c(0.1, 54))) {
  z <- pair80(p[1]); b <- z$bad
  stopifnot(sum(b) == p[2], z$a$eff_rank[b] < z$o$eff_rank[b])
  stopifnot(p[1] != 0.01 || sum(z$a$eff_rank[b] == 0) == 58)
}
# computing time, median seconds per data set
sec <- by2(as.numeric(d$sec), d$set, d$method, med)
cv <- by2(d$converged, d$set, d$method, mean)
put("sec_auto_min", min(sec[, "AUTO"])); put("sec_auto_max", max(sec[, "AUTO"]))
stopifnot(names(which.min(sec[, "AUTO"])) == "R1", round(min(sec[, "AUTO"])) == 1,
          names(which.max(sec[, "AUTO"])) == "M50", round(max(sec[, "AUTO"]) / 60) == 8)
# Discussion: on complete data EVBTOT is slower than ALS, at rank 3 and at rank 6
cd <- c("R1", "R2", "R3", "F")
stopifnot(sec[cd, "EVB3"] > sec[cd, "ALS3"], sec[cd, "EVB6"] > sec[cd, "ALS6"])
stopifnot(sec["M80", "ALS6"] > sec["M80", "AUTO"], cv["M80", "ALS6"] < 0.5)
# fits that did not converge within 5000 iterations
CM <- c("ALS3", "RIDGE3", "EVB3", "ALS6", "RIDGE6", "EVB6", "AUTO", "ORACLE")
nc <- by2(!d$converged, d$set, d$method, sum)[SETS, CM]
storage.mode(nc) <- "double"
stopifnot(sum(nc[c("M80", "MF20"), "ALS6"]) > sum(nc, na.rm = TRUE) / 2)                    # "most of them"
put("conv_als6_m80", 800 - nc["M80", "ALS6"]); put("conv_als6_mf20", 800 - nc["MF20", "ALS6"])
put("conv_als6_mf20_snr5", as.integer(sum(d$converged[d$set == "MF20" & d$method == "ALS6" & d$snr == 5])))
put("conv_als6_mf20_snr2", as.integer(sum(d$converged[d$set == "MF20" & d$method == "ALS6" & d$snr == 2])))
# Figure 2 caption: stopped at the cap in 35 and 90 of the 100 data sets at SNR 2 and 5
stopifnot(100 - got("conv_als6_mf20_snr2") == 35, 100 - got("conv_als6_mf20_snr5") == 90)
both <- list()
for (s in c("M80", "MF20")) {
  z <- d[d$set == s & d$method %in% c("EVB6", "ALS6"), ]
  er <- pivot(z, c("snr", "rep"), "error"); cg <- pivot(z, c("snr", "rep"), "converged")
  ok <- apply(is.na(cg) | cg != 0, 1L, all)
  both[[s]] <- put(paste0("conv_both_e6a_", tolower(s)), median((er[, "EVB6"] / er[, "ALS6"])[ok], na.rm = TRUE))
  stopifnot(abs(both[[s]] - tab[s, "e6a"]) < 0.02)                                     # same comparison as the table
}
# backward deletion against a search over ranks 1 to 6 by the ELBO, on new
# data sets (sim_search.R)
dp <- rd("sim_search.csv", text = "setting")
sd_ <- dp[dp$comparison == "DELETE_vs_PATH_ASC" & dp$checkpoint == "full_round_3" & dp$view == "all", ]
sp <- dp[dp$comparison == "AUTO_PRUNE_vs_PATH_ASC" & dp$checkpoint == "full_round_3" & dp$view == "all", ]
stopifnot(nrow(sd_) == 800, nrow(sp) == 200)
put("search_err_within5", as.integer(sum(nz(abs(sd_$error_ratio - 1) <= 0.05))))
stopifnot(got("search_err_within5") == 799, round(by1(sd_$error_ratio, sd_$setting, med), 6) == 1)
tm <- by1(sd_$time_ratio, sd_$setting, med)
for (s in c("R1", "R2", "R3")) put(paste0("search_time_", s), tm[[s]])
stopifnot(round(100 * tm[c("R1", "R2", "R3")]) == c(38, 44, 48))
put("search_time_F_prune", median(sp$time_ratio))
stopifnot(round(1000 * median(sp$time_ratio)) == 48)
# introduction: less computing time in most settings (all but R3 at SNR 5)
tc <- by2(sd_$time_ratio, sd_$setting, sd_$snr, med)
slow <- which(nz(tc > 1), arr.ind = TRUE)
stopifnot(nrow(slow) == 1, rownames(tc)[slow[1, 1]] == "R3", colnames(tc)[slow[1, 2]] == "5")
r35 <- sd_[sd_$setting == "R3" & sd_$snr == 5, ]
put("search_r3_snr5_slower", as.integer(sum(r35$time_ratio > 1))); put("search_r3_snr5_ratio", median(r35$time_ratio))
stopifnot(got("search_r3_snr5_slower") == 50, round(median(r35$time_ratio), 1) == 8.3)

# the summary paragraph
stopifnot(tab[c(REG, "F", IMP), "e3a"] <= 1, tab[REG, "e3r"] <= 1)

# ---- applications
am <- rd("amino_fixed.csv")
ev <- am[am$method == "EVBTOT", ]; ev <- ev[order(ev$rank), ]; rownames(ev) <- ev$rank
al <- am[am$method == "ALS-EM", ]; al <- al[order(al$rank), ]; rownames(al) <- al$rank
ev4 <- ev[ev$rank >= 4, ]; al4 <- al[al$rank >= 4, ]
stopifnot(as.logical(ev$converged), !any(as.logical(al4$converged)))
stopifnot(ev4$eff_rank == 4, min(ev4$min_conc_cor) > 0.91)
put("amino_fixed_cor_min", min(ev4$min_conc_cor))
put("amino_als_deg_min", min(al$degeneracy)); put("amino_als_cor_min", min(al4$min_conc_cor))
# rank 3 leaves under 0.03% of the observed sum of squares
put("amino_rank3_obs_rse", ev["3", "obs_rse"]); stopifnot(ev["3", "obs_rse"] < 0.0003)
stopifnot(min(al$degeneracy) < -0.85)
aa <- rd("amino_auto.csv"); au <- aa[aa$rank == 20, ]
ad0 <- aa[aa$rank != 20, ]
# deletion fits from working ranks 10, 20 and 30
ar <- aa[order(aa$rank, aa$seed), ]
stopifnot(by1(ar$selected_rank, ar$rank, min) == c(9, 19, 29), by1(ar$selected_rank, ar$rank, max) == c(9, 20, 30))
stopifnot(ar$eff_rank %in% 6:7)        # only six or seven kept components above 1%
# from working rank 10, deletion beats the fixed rank-10 fit (same data,
# mask and score), so that fit is a local optimum
stopifnot(min(ar$score[ar$rank == 10]) > ev["10", "score"], as.logical(ev["10", "converged"]))
# online Appendix D.3: from working rank 10 the deletion fits reach an ELBO at least 18,772 higher
gain10 <- min(ar$score[ar$rank == 10]) - ev["10", "score"]
put("amino_del10_elbo_gain", gain10)
stopifnot(floor(gain10) == 18772, sum(ar$rank == 10) == 5, as.logical(ar$converged[ar$rank == 10]), ev["10", "eff_rank"] == 4)

h <- rd("hematology.csv")
h$cond <- paste(h$pattern, h$h)
# the error of a pattern pooled over its ten fits, so every hidden entry counts as often as it is hidden
pool <- function(z) sum(z$sse) / sum(z$sst)
by_pool <- function(z, g) vapply(split(z, fac(g)), pool, numeric(1))
fixed <- function(cond, m) {
  z <- h[h$cond == cond & h$method == m & !is.na(h$rank), ]
  by_pool(z, z$rank)
}
hb <- h[is.na(h$rank), ]
base <- tapply(seq_len(nrow(hb)), list(fac(hb$cond), fac(hb$method)), function(i) pool(hb[i, ]))
# each fit hides 2 of the 10 folds of complete visits, or 2, 5 or 8 of the 10 folds of observed entries
v20 <- "visits 2"; c20 <- "cells 2"; c50 <- "cells 5"; c80 <- "cells 8"
e <- fixed(v20, "EVBTOT"); al20 <- fixed(v20, "ALS-EM")
# whole visits: EVBTOT below the visit mean and LOCF at every rank
stopifnot(e < 1, e < base[v20, "LOCF"], round(e[["2"]], 2) == 0.77)
first_bad <- as.integer(min(num(names(al20))[al20 > 1])); put("irondef_alsem_worse_from", first_bad)
stopifnot(al20[num(names(al20)) >= first_bad] > 1, first_bad == 2)   # from rank 2 on
ec <- fixed(c20, "EVBTOT"); ac <- fixed(c20, "ALS-EM")
e50 <- fixed(c50, "EVBTOT"); a50 <- fixed(c50, "ALS-EM"); a80 <- fixed(c80, "ALS-EM")
cb <- min(num(names(ac))[ac > 1.05 * ec[names(ac)]])
# 20% of the entries: similar at the best ranks, ALS-EM behind at the higher ranks; 50% and 80%:
# ALS-EM above the visit mean at most ranks
stopifnot(abs(min(ac) / min(ec) - 1) < 0.05, ac[num(names(ac)) >= cb] > 1.05 * ec[num(names(ec)) >= cb],
          names(ac)[which.min(ac)] == "4", ac[as.character(6:20)] > ac[["5"]], sum(a50 > 1) > 10, sum(a80 > 1) > 10)
# ALS-EM's error at ranks 5-20 as a multiple of EVBTOT's, for whole visits and 50% of the entries
r520 <- as.character(5:20); rv <- al20[r520] / e[r520]; r50 <- a50[r520] / e50[r520]
put("irondef_v20_als_ratio_min", min(rv)); put("irondef_v20_als_ratio_max", max(rv))
put("irondef_c50_als_ratio_min", min(r50)); put("irondef_c50_als_ratio_max", max(r50))
stopifnot(round(c(min(rv), max(rv), min(r50), max(r50)), 1) == c(6.0, 11.4, 2.6, 5.4))
# Discussion: over ranks 1-20 ALS-EM is much further behind for whole visits and for 50% of the
# entries than for 20% or 80% of them (median error ratio to EVBTOT)
mr <- sapply(list(al20 / e, ac / ec, a50 / e50, a80 / fixed(c80, "EVBTOT")), median)
stopifnot(round(mr, 2) == c(8.59, 1.68, 4.39, 1.62))
ha <- h[h$method == "EVB_AUTO", ]
auto <- data.frame(rse = by_pool(ha, ha$cond), rank = by1(as.numeric(ha$eff_rank), ha$cond, med))
for (cc in c(v20, c20, c50, c80)) put(paste0("irondef_auto_rse_", cc), auto[cc, "rse"])
for (cc in c(c20, c50, c80))
  stopifnot(auto[cc, "rse"] < min(fixed(cc, "EVBTOT")))       # single entries: better than every fixed rank
stopifnot(auto[v20, "rse"] > 1)                                  # 20% visits, worse than the visit mean
stopifnot(round(auto[c(c20, c50, c80), "rse"], 2) == c(0.27, 0.47, 0.78))
stopifnot(e[num(names(e)) >= 3] > e[["2"]])                          # whole-visit error above rank 2 is higher

ka <- rd("kinetic_auto.csv"); kn <- ka[ka$working_rank == 10, ]
stopifnot(kn$selected_rank == 2, as.logical(kn$converged))
kf <- kn[kn$fold > 0, ]
put("kin_auto_smse", mean(kf$test_smse))
fits <- rd("kinetic_fit.csv")
# EVBTOT keeps the start with the highest ELBO, the others the lowest loss
first_of <- function(z, g, v) {
  o_ <- do.call(order, c(unname(as.list(z[g])), list(v), method = "radix"))
  z <- z[o_, ]
  z[!duplicated(z[g]), ]
}
fe <- fits[fits$method == "EVBTOT", ]; fo <- fits[fits$method != "EVBTOT", ]
best <- rbind(first_of(fe, c("fold", "rank"), -fe$score),
              first_of(fo, c("fold", "rank", "method"), fo$train_smse))
kmean <- by2(best$test_smse, best$rank, best$method, mean)
k2 <- num(rownames(kmean)) >= 2
put("kin_ridgefull", na.omit(kmean[, "RIDGE_FULL"])[[1]])
# online Appendix D.2: the error ranges over the fixed working ranks 2 to 10
for (m in c("EVBTOT", "RIDGE", "ALS")) {
  put(paste0("kin_", c(EVBTOT = "evb", RIDGE = "ridge", ALS = "als")[[m]], "_min"), min(kmean[k2, m]))
  put(paste0("kin_", c(EVBTOT = "evb", RIDGE = "ridge", ALS = "als")[[m]], "_max"), max(kmean[k2, m]))
}
stopifnot(round(100 * c(range(kmean[k2, "EVBTOT"]), range(kmean[k2, "RIDGE"]), range(kmean[k2, "ALS"])), 2) ==
          c(0.83, 0.84, 0.89, 0.97, 1.13, 3.75))
stopifnot(min(kmean[k2, "EVBTOT"]) <= mean(kf$test_smse), mean(kf$test_smse) <= max(kmean[k2, "EVBTOT"]))
ev_eff <- best[best$method == "EVBTOT", ]
put("kin_evb_two_comp", all(ev_eff$eff_rank[ev_eff$rank >= 2] == 2))
# fits without iterations (unconstrained ridge) leave the flag empty
put("kin_all_converged", all(as.logical(fits$converged), na.rm = TRUE))
stopifnot(got("kin_all_converged"))

# other working ranks, ranks chosen by CV, N-PLS, computing time
ad <- ad0[ad0$method == "EVB_AUTO", ]
alld <- c(au$min_conc_cor, ad$min_conc_cor)
put("amino_del_cor_min", min(alld)); put("amino_del_cor_max", max(alld))
stopifnot(round(range(alld), 2) == c(0.91, 0.93))
stopifnot(sum(ad$rank == 10) == 5, sum(ad$rank == 30) == 5)
# the ranks chosen by inner folds; partitions 2-5 only for the whole visits
hco <- rd("hematology_cv.csv"); hco <- hco[hco$stage == "outer", ]
hco$cond <- paste(hco$pattern, hco$h)
hcv <- hco[hco$cond == v20, ]; hco <- hco[hco$partition == 1, ]
hc <- hco[hco$method == "EVBTOT", ]
cvm <- by_pool(hc, hc$cond)
stopifnot(cvm[[v20]] < auto[v20, "rse"])                         # whole visits: the CV rank is more accurate
hd <- rd("hematology_del.csv"); hd$working_rank <- hd$rank
hd <- hd[hd$method == "EVB_AUTO", ]
hd$cond <- paste(hd$pattern, hd$h)
# whole visits: deletion keeps more components than the fit at the CV rank in any fold
hcf <- merge(hc[hc$cond == v20, c("fold", "rank")], h[h$cond == v20 & h$method == "EVBTOT", c("fold", "rank", "eff_rank")])
stopifnot(nrow(hcf) == 10, min(as.numeric(ha$eff_rank[ha$cond == v20])) > max(hcf$eff_rank))
# kinetic: time of the rank chosen by CV, estimated from single-fit times (five inner folds
# per rank, plus the refit at the chosen rank), against deletion from working rank 10
tmg <- local({
  rows <- list()
  ko_ <- rd("kinetic_cv.csv"); ko_ <- ko_[ko_$stage == "outer" & ko_$method == "EVBTOT", ]
  for (fold in sort(unique(fits$fold))) {
    z <- fits[fits$fold == fold & fits$method == "EVBTOT", ]
    evb <- apply(tapply(z$sec, list(z$rank, z$start), sum), 1, median, na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(data = "kinetic", group = "27 folds", method = c("EVBTOT, rank by CV", "deletion from 10"),
                                           sec = c(5 * sum(evb) + evb[[as.character(ko_$rank[ko_$fold == fold])]], kn$sec[kn$fold == fold]))
  }
  do.call(rbind, rows)
})
tk <- tmg[tmg$data == "kinetic", ]
kt <- by1(tk$sec, tk$method, median)
put("kin_cv_time_ratio", kt[["EVBTOT, rank by CV"]] / kt[["deletion from 10"]])
stopifnot(round(got("kin_cv_time_ratio")) == 29)
kd <- ka[ka$working_rank == 20, ]
stopifnot(as.logical(ka$converged))                                # every deletion fit converged
stopifnot(kd$selected_rank == 2, min(kmean[k2, "EVBTOT"]) <= mean(kd$test_smse), mean(kd$test_smse) <= max(kmean[k2, "EVBTOT"]))
kc <- rd("kinetic_cv.csv")
ko <- kc[kc$stage == "outer", ]
kcm <- by1(ko$smse, ko$method, mean)
# two components from every start; paired comparison with ridge-CV
fk <- fits
fk <- fk[fk$method == "EVBTOT" & fk$rank >= 2 & fk$fold > 0, ]
stopifnot(nrow(fk) == 27 * 9 * 5, fk$eff_rank == 2)
kr <- ko[ko$method == "RIDGE", ]
folds <- sort(union(kr$fold, kf$fold))
drr <- 100 * (kr$smse[match(folds, kr$fold)] - kf$test_smse[match(folds, kf$fold)])
put("kin_ridge_diff", mean(drr)); put("kin_ridge_diff_se", sd(drr) / sqrt(length(drr)))
stopifnot(length(drr) == 27, round(mean(drr), 2) == 0.17, round(sd(drr) / sqrt(length(drr)), 2) == 0.07)
put("kin_cv_evb", kcm[["EVBTOT"]]); put("kin_cv_ridge", kcm[["RIDGE"]]); put("kin_cv_als", kcm[["ALS"]])
stopifnot(abs(mean(kf$test_smse) / kcm[["EVBTOT"]] - 1) < 0.01)       # deletion matches the rank chosen by CV
stopifnot(min(kmean[k2, "EVBTOT"]) <= kcm[["EVBTOT"]], kcm[["EVBTOT"]] <= max(kmean[k2, "EVBTOT"]))
np0 <- rd("kinetic_npls.csv")
npl <- by1(np0$test_smse, np0$components, mean)
put("kin_npls_min", min(npl)); put("kin_npls_best", as.integer(names(npl)[which.min(npl)]))
stopifnot(min(npl) > mean(kf$test_smse), min(npl) > mean(kd$test_smse))
stopifnot(kcm[["RIDGE"]] > mean(kf$test_smse), kcm[["ALS"]] > mean(kf$test_smse))

# where deletion fell short of EVB3-true in R1 and R2 (replicates 1-50),
# which fit has the higher ELBO (the empty model scored by its own bound)
wk <- list()
for (cl in c("R1 0.05", "R1 0.25", "R1 1", "R2 0.25")) {
  st_ <- sub(" .*", "", cl); sn_ <- num(sub(".* ", "", cl))
  a_ <- d[d$set == st_ & d$snr == sn_ & d$method == "AUTO" & d$rep <= 50, ]
  o_ <- d[d$set == st_ & d$snr == sn_ & d$method == "ORACLE", ]; o_ <- o_[match(a_$rep, o_$rep), ]
  b_ <- nz(a_$error > 1.05 * o_$error)
  wk[[cl]] <- c(sum(b_), sum(nz(a_$elbo[b_] > o_$elbo[b_])), sum(a_$selected_rank[b_] == 0))
}
stopifnot(unlist(wk) == c(21, 21, 21, 16, 16, 0, 15, 13, 0, 31, 31, 0))
put("weak_elbo_cases", as.integer(sum(sapply(wk, `[`, 1)))); put("weak_elbo_higher", as.integer(sum(sapply(wk, `[`, 2))))

# ---- computing time against size
sz <- rd("sim_time.csv")
stopifnot(nrow(sz) == 60, sz$auto_rank == 3)
AX <- c("F_N", "R3_N", "R3_Q", "R2_P")
szm <- lapply(setNames(nm = AX), function(a) aggregate(cbind(evb_sweep_sec, als_sweep_sec, evb3_sec, auto_sec) ~ size,
                                                       sz[sz$axis == a, ], stats::median))
slope <- function(y, x) unname(stats::coef(stats::lm(log(y) ~ log(x)))[2L])
slp <- t(sapply(szm, function(z) c(EVB = slope(z$evb_sweep_sec, z$size), ALS = slope(z$als_sweep_sec, z$size))))
for (a in AX) for (m in colnames(slp)) put(paste0("scale_slope_", m, "_", a), slp[a, m])
stopifnot(round(slp[, "EVB"], 2) == c(0.76, 0.75, 0.93, 0.69))
stopifnot(round(range(unlist(lapply(szm[c("R3_N", "R3_Q")], `[[`, "auto_sec")))) == c(436, 5310))

# ---- checks for claims made in words only
stopifnot(kmean[k2, "EVBTOT"] < kmean[k2, "RIDGE"], kmean[k2, "EVBTOT"] < kmean[k2, "ALS"])
stopifnot(max(kmean[k2, "EVBTOT"]) < got("kin_ridgefull"))

ld <- rd("amino_rank10_loadings.csv", na.strings = character(0))
spec <- list()
for (m in sort(unique(ld$method), method = "radix")) {
  f_ <- ld[ld$method == m, ]
  FF <- lapply(setNames(nm = c("sample", "emission", "excitation")), function(mo) {
    z <- f_[f_$mode == mo, ]
    sapply(split(z, z$component), function(g) g$value[order(g$index)])
  })
  lam <- Reduce(`*`, lapply(FF, function(M) sqrt(colSums(M^2))))
  keep <- lam > 0.01 * max(lam)
  spec[[m]] <- list(kept = sum(keep), share = lam / max(lam))
}
stopifnot(spec$EVBTOT$kept == 4, spec[["ALS-EM"]]$kept == 10)
# EVBTOT: six components at zero; ALS-EM: all at 10% or more
stopifnot(sum(spec$EVBTOT$share < 1e-6) == 6, min(spec[["ALS-EM"]]$share) >= 0.10)

# components of the kinetic fits to all 49 measurements
kc4 <- rd("kinetic_comp.csv")
k4 <- split(kc4[kc4$amplitude > 0, ], kc4$method[kc4$amplitude > 0])
stopifnot(nrow(k4$EVB_AUTO) == 2)
stopifnot(k4$EVB_AUTO$purity > 0.999, nrow(k4$ALS) == 3, nrow(k4$RIDGE) == 10)
put("kin_purity_auto_min", min(k4$EVB_AUTO$purity))
put("kin_purity_ridge_max", max(k4$RIDGE$purity))
stopifnot(max(k4$ALS$purity) < 0.93, max(k4$RIDGE$purity) < 0.93)          # no entry above 93%
# components above 1%, median over the folds, against the working rank
effr <- by2(best$eff_rank, best$rank, best$method, median)
stopifnot(effr[k2, "EVBTOT"] == 2, effr[num(rownames(effr)) >= 5, "ALS"] == 3, effr["10", "RIDGE"] == 10)
dfr <- diff(effr[, "RIDGE"]); stopifnot(dfr[!is.na(dfr)] >= 0)          # rises with the working rank
# EVBTOT: exactly two components at any threshold from 0.1% to 10%
above <- function(s, t) {
  a <- as.numeric(strsplit(as.character(s), ";", fixed = TRUE)[[1]])
  # an empty record (ridge without a rank constraint) counts no components
  if (!any(a > 0, na.rm = TRUE)) 0L else sum(a > t * max(a))
}
TH <- c(0.001, 0.01, 0.05, 0.1)
ev2 <- best[best$method == "EVBTOT" & best$rank >= 2, ]
stopifnot(sapply(TH, function(t) all(sapply(ev2$amplitudes, above, t = t) == 2)))

# the hematology data, errors pooled over the ten fits of each pattern
hca <- hco[hco$method == "ALS-EM", ]
cva <- by_pool(hca, hca$cond)
CB <- c(v20, c20, c50, c80)
stopifnot(abs(base[CB, "visit mean"] - 1) <= 1e-8 + 1e-5)
# pooled errors of deletion and of the CV ranks (the two 20% patterns)
stopifnot(round(c(auto[c20, "rse"], cvm[[c20]], cva[[c20]]), 2) == c(0.27, 0.36, 0.38),
          round(c(cvm[[v20]], cva[[v20]], base[v20, "LOCF"]), 2) == c(0.85, 1.20, 1.02))
# 20% of the entries: EVBTOT's error falls up to rank 5, then levels off
stopifnot(round(ec[c("1", "5")], 2) == c(0.66, 0.36), !is.unsorted(-ec[as.character(1:5)]),
          max(abs(ec[num(names(ec)) > 5] - ec[["5"]])) < 0.01)
# 50% and 80% of the entries: deletion below EVBTOT and ALS-EM even at the rank that is best in
# each fit, chosen with the hidden entries
best_fit <- function(cc, m) {
  z <- h[h$cond == cc & h$method == m & !is.na(h$rank), ]
  sum(tapply(z$sse, z$fold, min)) / sum(tapply(z$sst, z$fold, `[`, 1))
}
bf <- c(evb50 = best_fit(c50, "EVBTOT"), als50 = best_fit(c50, "ALS-EM"), evb80 = best_fit(c80, "EVBTOT"), als80 = best_fit(c80, "ALS-EM"))
for (n in names(bf)) put(paste0("irondef_bestfit_", n), bf[[n]])
stopifnot(round(bf, 2) == c(0.49, 0.51, 0.81, 0.84), auto[c50, "rse"] < bf[1:2], auto[c80, "rse"] < bf[3:4])
# deletion keeps most of the 20 components when 20% is hidden and fewer when more entries are hidden
kept <- lapply(split(as.numeric(ha$eff_rank), ha$cond), range)
stopifnot(kept[[v20]][1] >= 15, kept[[c20]][1] >= 15, kept[[c50]] == c(7, 11), kept[[c80]] == c(2, 4))
# so do the fixed-rank fits at rank 20
hfx <- h[h$method == "EVBTOT" & !is.na(h$rank), ]
kf20 <- with(hfx[hfx$rank == 20, ], lapply(split(as.numeric(eff_rank), cond), range))
stopifnot(kf20[[c20]] == c(5, 6), kf20[[c50]] == c(3, 5), kf20[[c80]][2] <= 1)
stopifnot(names(e)[which.min(e)] == "2")                            # whole visits: best at rank 2
# online Appendix D.1: convergence within 3,000 iterations of the fixed-rank fits and of deletion
cvg <- function(m) as.logical(h$converged[h$method == m & !is.na(h$rank)])
hal <- h[h$method == "ALS-EM" & !is.na(h$rank), ]
put("irondef_conv_evb", sum(cvg("EVBTOT"))); put("irondef_conv_als", sum(cvg("ALS-EM")))
hal$ok <- as.logical(hal$converged); put("irondef_conv_del", sum(as.logical(ha$converged)))
put("irondef_conv_als_to12", sum(hal$ok & hal$rank <= 12)); put("irondef_conv_als_r12", sum(hal$ok & hal$rank <= 2))
put("irondef_conv_als_above12_c80", sum(hal$ok & hal$rank > 12 & hal$cond == c80))
stopifnot(length(cvg("EVBTOT")) == 800, length(cvg("ALS-EM")) == 800, nrow(ha) == 40, got("irondef_conv_evb") == 800,
          got("irondef_conv_als") == 140, got("irondef_conv_als_to12") == 64, got("irondef_conv_als_r12") == 61,
          got("irondef_conv_als_above12_c80") == 76, sum(hal$ok & hal$rank > 12) == 76, got("irondef_conv_del") == 38)
# online Appendix D.1: with 30,000 iterations ALS-EM at ranks 5-12 is higher still for whole visits and
# 50% of the entries, and deletion converges in all fits
hk <- rd("hematology_cap.csv"); hk$cond <- paste(hk$pattern, hk$h)
capped <- function(cond) { z <- hk[hk$cond == cond & hk$method == "ALS-EM" & hk$rank >= 5, ]; by_pool(z, z$rank) }
cap_del <- hk[hk$method == "EVB_AUTO", ]
cap_v <- capped(v20); cap_5 <- capped(c50); R5 <- as.character(5:12)
stopifnot(length(cap_v) == 8, length(cap_5) == 8, cap_v[R5] > al20[R5], cap_5[R5] > a50[R5])
put("irondef_cap_del_v20", pool(cap_del[cap_del$cond == v20, ]))
stopifnot(nrow(cap_del) == 40, as.logical(cap_del$converged), round(c(auto[v20, "rse"], got("irondef_cap_del_v20")), 2) == c(1.15, 1.09))
# the final fits at the ranks chosen by cross-validation are the fixed-rank fits at those ranks; all of
# EVBTOT's converged, and seven of ALS-EM's for whole visits and one for single entries
mm <- merge(hco[c("pattern", "h", "fold", "method", "rank", "rse_hidden")],
            h[!is.na(h$rank), c("pattern", "h", "fold", "method", "rank", "rse_hidden", "converged")], by = c("pattern", "h", "fold", "method", "rank"))
mv <- mm[mm$pattern == "visits", ]
stopifnot(nrow(mm) == 40, max(abs(mm$rse_hidden.x - mm$rse_hidden.y)) < 1e-12,
          as.logical(mm$converged[mm$method == "EVBTOT"]), sum(as.logical(mv$converged[mv$method == "ALS-EM"])) == 7,
          sum(as.logical(mm$converged[mm$method == "ALS-EM"])) == 8)
# Section 5.1: EVBTOT the most accurate for single entries (by deletion) and for whole visits
# (at the rank chosen by CV), while deletion is above the visit mean for whole visits
m1 <- c(base[c20, c("visit mean", "LOCF")], cvm[[c20]], cva[[c20]])
m2 <- c(base[v20, c("visit mean", "LOCF")], auto[v20, "rse"], cva[[v20]])
stopifnot(auto[c20, "rse"] < min(m1), cvm[[v20]] < min(m2), auto[v20, "rse"] > base[v20, "visit mean"])
# Section 5.1: deletion from working rank 10 against the fixed-rank fit at rank 10
d10 <- hd[hd$working_rank == 10, ]; f10 <- hfx[hfx$rank == 10, ]
j10 <- match(paste(d10$cond, d10$fold), paste(f10$cond, f10$fold)); g10 <- d10$score - f10$score[j10]
stopifnot(nrow(d10) == 40, !anyNA(j10), g10 > 0, d10$eff_rank > f10$eff_rank[j10], as.logical(d10$converged),
          as.logical(f10$converged[j10]))
# online Appendix D.1: the rank chosen for whole visits with five partitions into inner folds
pv <- by2(seq_len(nrow(hcv)), hcv$method, hcv$partition, function(i) pool(hcv[i, ]))
put("irondef_part_evb_min", min(pv["EVBTOT", ])); put("irondef_part_evb_max", max(pv["EVBTOT", ]))
put("irondef_part_als_min", min(pv["ALS-EM", ])); put("irondef_part_als_max", max(pv["ALS-EM", ]))
stopifnot(nrow(hcv) == 100, ncol(pv) == 5, round(range(pv["EVBTOT", ]), 2) == c(0.83, 0.85),
          round(range(pv["ALS-EM", ]), 2) == c(0.86, 1.38), pv["EVBTOT", ] < pv["ALS-EM", ], pv[, "1"] == c(cva[[v20]], cvm[[v20]]))

# amino acids: rank-3 fits, ALS-EM at ranks 4-10, deletion fits
am3 <- am[am$rank == 3, ]
stopifnot(abs(am3$min_conc_cor - am3$min_conc_cor[1]) <= 1e-5 + 1e-5 * abs(am3$min_conc_cor[1]), am3$eff_rank == 3)
stopifnot(round(am3$min_conc_cor, 2) == 1, round(range(al4$min_conc_cor), 2) == c(0.04, 0.74))
stopifnot(identical(as.integer(al4$rank[al4$degeneracy < -0.85]), 6L), round(al["6", "degeneracy"], 2) == -0.91)
stopifnot(!as.logical(al4$converged))                                 # ALS-EM does not converge at ranks 4 to 10
stopifnot(min(ar$degeneracy) > -0.85)                               # no deletion fit near two-factor degeneracy

# kinetic: mean errors times 100, paired differences from deletion
kd1 <- kd[kd$fold > 0, ]
kin_txt <- 100 * c(mean(kf$test_smse), mean(kd1$test_smse), kcm[["EVBTOT"]], kcm[["RIDGE"]], kcm[["ALS"]], got("kin_ridgefull"), min(npl))
stopifnot(round(kin_txt, 2) == c(0.83, 0.84, 0.84, 1.00, 1.51, 0.92, 0.87), got("kin_npls_best") == 3,
          round(100 * range(kmean[k2, "EVBTOT"]), 2) == c(0.83, 0.84))
pdiff <- function(z) {
  stopifnot(nrow(z) == 27, setequal(z$fold, kf$fold))
  d_ <- 100 * (z$test_smse[match(kf$fold, z$fold)] - kf$test_smse)
  c(mean(d_), sd(d_) / sqrt(length(d_)))
}
put("kin_ridgefull_diff", pdiff(best[best$method == "RIDGE_FULL", ])[1]); put("kin_ridgefull_diff_se", pdiff(best[best$method == "RIDGE_FULL", ])[2])
put("kin_npls_diff", pdiff(np0[np0$components == 3, ])[1]); put("kin_npls_diff_se", pdiff(np0[np0$components == 3, ])[2])
stopifnot(round(c(got("kin_ridgefull_diff"), got("kin_ridgefull_diff_se"), got("kin_npls_diff"), got("kin_npls_diff_se")), 2) == c(0.09, 0.05, 0.04, 0.05))
# full-rank ridge and N-PLS within two standard errors, ridge-CV beyond
stopifnot(abs(c(got("kin_ridgefull_diff"), got("kin_npls_diff"))) <= 2 * c(got("kin_ridgefull_diff_se"), got("kin_npls_diff_se")),
          got("kin_ridge_diff") > 2 * got("kin_ridge_diff_se"))
stopifnot(round(100 * max(kmean[k2, "EVBTOT"]), 2) < round(100 * min(min(kmean[k2, "RIDGE"]), min(kmean[k2, "ALS"]), min(npl[num(names(npl)) >= 2])), 2))
cat(sprintf("kinetic, mean prediction error x 100: %s\n", paste(sprintf("%.4f", kin_txt), collapse = " ")))

csv <- c("name,value", vapply(names(out), function(n) {
  f <- c(n, py_text(out[[n]]))
  f <- ifelse(grepl("[,\"\n]", f), paste0("\"", gsub("\"", "\"\"", f), "\""), f)
  paste(f, collapse = ",")
}, ""))
saved <- file.path(RES, "numbers.csv")
if (file.exists(saved)) {
  old <- read.csv(saved, colClasses = "character"); new <- read.csv(text = paste(csv, collapse = "\n"), colClasses = "character")
  a <- suppressWarnings(as.numeric(old$value)); b <- suppressWarnings(as.numeric(new$value))
  same <- identical(old$name, new$name) && all(ifelse(is.na(a) | is.na(b), old$value == new$value, abs(a - b) <= 1e-9 * pmax(abs(a), 1e-300)))
  cat("numbers equal to the saved results/numbers.csv:", same, "\n")
} else writeLines(csv, saved)
for (n in names(out)) {
  v <- out[[n]]
  cat(if (is.double(v)) sprintf("%-32s %.4g\n", n, v) else sprintf("%-32s %s\n", n, py_text(v)))
}

DES <- c(R1 = "$4\\times4\\to3\\times3$", R2 = "$50\\times30\\to20$", R3 = "$20\\to50\\times30$", F = "Factorization",
         M20 = "20\\% of entries", M50 = "50\\% of entries", M80 = "80\\% of entries", MF20 = "20\\% of fibers")
f2 <- function(v) sprintf("$%.2f$", v)
lab_of <- function(s) if (s == "MF20") "MF" else if (startsWith(s, "M")) "M" else s
cat("\nTable 1 rows:\n")
for (s in REG) with(tab[s, ], cat(sprintf("%s & %s & %s & %s & %s & %s & %s & %s & $%.0f$ \\\\\n", s, DES[[s]], f2(e3r), f2(e3a),
                                          f2(e6r), f2(e6a), f2(u6), f2(uo), r3)))
# RIDGE is not run without a design, hence the dashes in its two columns
for (s in c("F", IMP)) with(tab[s, ], cat(sprintf("%s & %s & -- & %s & -- & %s & %s & %s & $%.0f$ \\\\\n", lab_of(s), DES[[s]],
                                                  f2(e3a), f2(e6a), f2(u6), f2(uo), r3)))

cat("\nTiming table rows (median seconds per data set):\n")
TM <- c("ALS3", "RIDGE3", "EVB3", "ALS6", "RIDGE6", "EVB6", "AUTO")
for (s in SETS) {
  cl <- sapply(TM, function(m) if (m %in% colnames(sec) && !is.na(sec[s, m])) sprintf("$%.1f$", sec[s, m]) else "--")
  cat(lab_of(s), " & ", DES[[s]], " & ", paste(cl, collapse = " & "), " \\\\\n", sep = "")
}

cat("\nScaling table rows (slope of log seconds per iteration on log size; median seconds, smallest and largest size):\n")
AXL <- c(F_N = "Factorization & $N$ & 250--4000", R3_N = "Regression & $N$ & 250--4000",
         R3_Q = "Regression & $Q_1$ & 25--400", R2_P = "Regression & $P_1$ & 25--400")
for (a in AX) {
  z <- szm[[a]]; n <- nrow(z)
  cat(sprintf("%s & %s & %s & $%.1f$--$%.1f$ & $%.0f$--$%.0f$ \\\\\n", AXL[[a]], f2(slp[a, "EVB"]), f2(slp[a, "ALS"]),
              z$evb3_sec[1], z$evb3_sec[n], z$auto_sec[1], z$auto_sec[n]))
}

cat("\nTable D2 rows (kinetic regression: rank, mean prediction error and paired difference from deletion, times 100):\n")
kin_row <- function(z, err = "test_smse") {
  stopifnot(nrow(z) == 27, setequal(z$fold, kf$fold))
  e_ <- 100 * z[[err]][match(kf$fold, z$fold)]
  d_ <- e_ - 100 * kf$test_smse
  c(mean = mean(e_), diff = mean(d_), se = sd(d_) / sqrt(length(d_)))
}
rank_txt <- function(r) if (min(r) == max(r)) sprintf("%d", min(r)) else sprintf("%g (%d--%d)", median(r), min(r), max(r))
kcv_of <- function(m) ko[ko$method == m, ]
ktab <- list(
  list("EVB-auto, working rank 10", rank_txt(kf$selected_rank), kin_row(kf)),
  list("EVB-auto, working rank 20", rank_txt(kd$selected_rank[kd$fold > 0]), kin_row(kd[kd$fold > 0, ])),
  list("EVB-CV", rank_txt(kcv_of("EVBTOT")$rank), kin_row(kcv_of("EVBTOT"), "smse")),
  list("RIDGE-CV", rank_txt(kcv_of("RIDGE")$rank), kin_row(kcv_of("RIDGE"), "smse")),
  list("ALS-CV", rank_txt(kcv_of("ALS")$rank), kin_row(kcv_of("ALS"), "smse")),
  list("Full-rank ridge", "--", kin_row(best[best$method == "RIDGE_FULL", ])),
  list("N-PLS", "3", kin_row(np0[np0$components == 3, ])))
kv <- t(sapply(ktab, `[[`, 3))
# the same values as the text and the checks above
stopifnot(round(kv[, "mean"], 2) == c(0.83, 0.84, 0.84, 1.00, 1.51, 0.92, 0.87),
          abs(kv[4, "diff"] - got("kin_ridge_diff")) < 1e-12, abs(kv[6, "diff"] - got("kin_ridgefull_diff")) < 1e-12,
          abs(kv[7, "diff"] - got("kin_npls_diff")) < 1e-12, kv[1, c("diff", "se")] == 0)
print(cbind(kv, z = kv[, "diff"] / kv[, "se"]))
stopifnot(which.min(kv[, "mean"]) == 1)                             # deletion: the lowest mean error in Table D2
# deletion is nearly as accurate as EVB-CV and better than the other methods;
# the differences from RIDGE-CV and ALS-CV exceed two standard errors
stopifnot(round(kv[3, "diff"], 2) == 0.01, abs(kv[3, "diff"]) < 2 * kv[3, "se"], kv[4:7, "diff"] > 0,
          abs(kv[c(6, 7), "diff"]) < 2 * kv[c(6, 7), "se"], kv[4:5, "diff"] > 2 * kv[4:5, "se"])
for (i in seq_along(ktab)) {
  r <- ktab[[i]]
  dd <- sub("^-(0[.]00)$", "\\1", sprintf("%.2f", r[[3]][["diff"]]))   # no minus sign on a rounded zero
  cat(sprintf("%s & %s & $%.2f$ & %s \\\\\n", r[[1]], r[[2]], r[[3]][["mean"]],
              if (i == 1) "--" else sprintf("$%s$ ($%.2f$)", dd, r[[3]][["se"]])))
}

cat("\nTable D1 rows (hematology: RSE on the hidden entries, pooled over the ten fits):\n")
hem <- rbind(`visit mean` = base[CB, "visit mean"], locf = base[CB, "LOCF"], del = auto[CB, "rse"], ecv = cvm[CB], acv = cva[CB])
stopifnot(round(hem["del", c20], 2) == 0.27, round(hem["ecv", c20], 2) == 0.36, round(hem["acv", c20], 2) == 0.38,
          round(hem["ecv", v20], 2) == 0.85, round(hem["acv", v20], 2) == 1.20, round(hem["locf", v20], 2) == 1.02)
HL <- c(`visit mean` = "Visit mean", locf = "LOCF", del = "EVB-auto", ecv = "EVB-CV", acv = "ALS-CV")
for (r in names(HL)) cat(sprintf("%s & %s \\\\\n", HL[[r]], paste(ifelse(is.na(hem[r, ]), "--", sprintf("$%.2f$", hem[r, ])), collapse = " & ")))
