## figures of the article and the online appendices, from the result files
## run from the top folder: Rscript code/figures.R (writes into figures/)

RES <- Sys.getenv("EVBTOT_RESULTS", "results"); OUT <- Sys.getenv("EVBTOT_FIGURES", "figures")
rd <- function(f, ...) read.csv(file.path(RES, f), stringsAsFactors = FALSE, ...)
SNR <- c(0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 5)

# drawing helpers (base graphics, sizes in points and inches)
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"; AQUA <- "#1baf7a"; GRAY <- "#8a8986"
PURPLE <- "#b0459f"; INK <- "#2b2b2b"; MUTED <- "#52514e"; GRID_COL <- "#e6e5e1"
# dash patterns in units of the line width
LTY <- c("-" = "solid", "--" = "42", ":" = "12", "-." = "6212")

lw <- function(points) points / 0.75            # R line widths are in 1/96 inch
# marker sizes as matplotlib counts them, turned into cex
# from the sizes R draws at cex 1 and font size 11
MK_UNIT <- c(`4` = 5.1, `21` = 5.0, `22` = 4.4, `23` = 4.385, `24` = 6.6, `25` = 6.6)
mk <- function(points, pch = 21, ps = par("ps")) points / (MK_UNIT[as.character(pch)] * ps / 11)

# draw() runs twice, for the PDF and for a 200 dpi PNG
save_figure <- function(out, name, w, h, size, draw) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  devs <- list(function() grDevices::cairo_pdf(file.path(out, paste0(name, ".pdf")), w, h, family = "serif", pointsize = size),
               function() grDevices::png(file.path(out, paste0(name, ".png")), w, h, units = "in", res = 200, type = "cairo",
                                         family = "serif", pointsize = size))
  for (open in devs) {
    open()
    par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xpd = NA, lend = "butt", ljoin = "round", mgp = c(0, 0.35, 0))
    plot.new()
    draw()
    grDevices::dev.off()
  }
}

# panel whose plot region starts x0, y0 inches from the bottom left, w by h
panel <- function(x0, y0, w, h, xlim, ylim, log = "") {
  W <- par("din")[1]; H <- par("din")[2]
  par(new = TRUE)
  plot.new()
  par(plt = c(x0 / W, (x0 + w) / W, y0 / H, (y0 + h) / H))
  plot.window(xlim, ylim, log = log, xaxs = "i", yaxs = "i")
}

# limits padded by 5% of the data range, on the log scale for a log axis
pad <- function(v, log = FALSE, f = 0.05) {
  v <- range(v[is.finite(v)])
  if (log) 10^(log10(v) + c(-f, f) * diff(log10(v))) else v + c(-f, f) * diff(v)
}

gridlines <- function(x = NULL, y = NULL, col = GRID_COL, width = 0.6) {
  usr <- par("usr"); xl <- par("xlog"); yl <- par("ylog")
  ux <- if (xl) 10^usr[1:2] else usr[1:2]; uy <- if (yl) 10^usr[3:4] else usr[3:4]
  if (length(x)) segments(x, uy[1], x, uy[2], col = col, lwd = lw(width), xpd = FALSE)
  if (length(y)) segments(ux[1], y, ux[2], y, col = col, lwd = lw(width), xpd = FALSE)
}

spines <- function(sides = c(1, 2), width = 0.7) {
  usr <- par("usr"); xl <- par("xlog"); yl <- par("ylog")
  ux <- if (xl) 10^usr[1:2] else usr[1:2]; uy <- if (yl) 10^usr[3:4] else usr[3:4]
  if (1 %in% sides) segments(ux[1], uy[1], ux[2], uy[1], lwd = lw(width), lend = "square")
  if (2 %in% sides) segments(ux[1], uy[1], ux[1], uy[2], lwd = lw(width), lend = "square")
}

# ticks out, major 3.5 pt and minor 2 pt, labels 3.5 pt beyond
ticks <- function(side, at, labels = TRUE, size = par("ps"), minor = NULL, width = 0.6, length = 3.5) {
  line_pt <- 1.2 * par("ps")
  axis(side, at = at, labels = labels, lwd = 0, lwd.ticks = lw(width), tcl = -length / line_pt,
       cex.axis = size / par("ps"), las = 1, mgp = c(0, (length + 3.5) / line_pt, 0), gap.axis = -1)
  if (length(minor)) axis(side, at = minor, labels = FALSE, lwd = 0, lwd.ticks = lw(width * 0.75), tcl = -2 / line_pt)
}

# fewest decimals that show every tick exactly, and a true minus sign
tick_labels <- function(t) {
  for (dg in 0:6) if (all(abs(round(t, dg) - t) < 1e-9 * pmax(1, abs(t)))) break
  sub("^-", "\u2212", formatC(t, format = "f", digits = dg))
}

minor_log <- function(lim) {
  e <- floor(log10(lim[1])):ceiling(log10(lim[2]))
  v <- as.vector(outer(2:9, 10^e))
  v[v >= lim[1] & v <= lim[2]]
}
decades <- function(lim) {
  e <- ceiling(log10(lim[1]) - 1e-9):floor(log10(lim[2]) + 1e-9)
  list(at = 10^e, labels = as.expression(lapply(e, function(k) bquote(10^.(k)))))
}

# a plotmath title sits about 3 pt higher, so it is lowered
title_left <- function(text, size = par("ps"), pad = 6) {
  if (is.language(text)) pad <- pad - 3
  mtext(text, side = 3, adj = 0, line = pad / (1.2 * par("ps")), cex = size / par("ps"))
}
axis_label <- function(side, text, line, size = par("ps")) mtext(text, side = side, line = line, cex = size / par("ps"))

# legend centred at x (0-1 across the figure) with its top at y;
# spacings as in matplotlib, in font sizes
band_legend <- function(x, y, legend, size, ncol, ..., handle = 2, textpad = 0.8, colsep = 2, rowsep = 0.5) {
  par(new = TRUE); plot.new(); par(plt = c(0, 1, 0, 1)); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  cex <- size / par("ps"); em <- size / 72 / par("din")[1]           # one font size, in figure widths
  xchar <- cex * par("cin")[1] / par("din")[1]
  # entries fill columns top down; each column as wide as its longest entry
  cols <- split(seq_along(legend), ceiling(seq_along(legend) / ceiling(length(legend) / ncol)))
  legend(x, y, legend = legend, xjust = 0.5, yjust = 1, bty = "n", ncol = ncol, cex = cex,
         seg.len = handle * em / xchar, x.intersp = textpad * em / xchar,
         text.width = sapply(cols, function(i) max(strwidth(legend[i], cex = cex))) + colsep * em,
         y.intersp = (1 + rowsep) * size / 72 / (cex * par("cin")[2]), ...)
}


## error against SNR and components kept at rank 6
a <- rd("sim_main.csv", colClasses = c(set = "character"))

# plum, not violet: violet failed the colour-vision check
STY <- list(ALS3 = list(c = ORANGE, m = 22, ls = "-", lab = "ALS3"), RIDGE3 = list(c = AQUA, m = 24, ls = "-", lab = "RIDGE3"),
            EVB3 = list(c = BLUE, m = 21, ls = "-", lab = "EVB3"), ALS6 = list(c = ORANGE, m = 22, ls = "--", lab = "ALS6"),
            RIDGE6 = list(c = AQUA, m = 24, ls = "--", lab = "RIDGE6"), EVB6 = list(c = BLUE, m = 21, ls = "--", lab = "EVB6"),
            AUTO = list(c = INK, m = 23, ls = "-", lab = "EVB-auto"), ORACLE = list(c = GRAY, m = NA, ls = "-.", lab = "EVB3-true"))
# EVB-auto, the method the article recommends, is a thick black line drawn last; the others are a shade
# lighter and thinner
tint <- function(col, f = 0.15) { m <- col2rgb(col) / 255; m <- m + (1 - m) * f; rgb(m[1], m[2], m[3]) }
for (m in c("ALS3", "RIDGE3", "EVB3", "ALS6", "RIDGE6", "EVB6")) STY[[m]]$c <- tint(STY[[m]]$c)
LWD <- function(m) if (m == "AUTO") 2.2 else 1.1
MSZ <- function(m) if (m == "AUTO") 6.2 else 4
SNR_TICKS <- c(0.01, 0.05, 0.25, 1, 5)
fill_of <- function(s) if (s$ls == "--") "white" else s$c

# ratio = TRUE divides by the median error of EVB3-true at the same SNR
summarize <- function(z, ratio = TRUE) {
  g <- aggregate(z["error"], z[c("snr", "method")], median, na.rm = TRUE)
  names(g)[3] <- "center"
  if (ratio) {
    o <- g[g$method == "ORACLE", ]
    g$center <- g$center / o$center[match(g$snr, o$snr)]
  }
  g
}

draw_panel <- function(pos, g, methods, title, ylab, xlab, ylim = NULL, ynum = TRUE, ratio = TRUE) {
  g <- g[g$method %in% methods, ]
  xlim <- pad(SNR, log = TRUE)
  if (is.null(ylim)) ylim <- pad(g$center, log = TRUE)
  panel(pos[1], pos[2], pos[3], pos[4], xlim, ylim, log = "xy")
  dec <- decades(ylim)
  if (ratio) {
    at <- c(0.5, 1, 2, 3, 5, 10, 20, 50, 100)
    at <- at[at >= ylim[1] & at <= ylim[2]]
    dec <- list(at = at, labels = format(at, drop0trailing = TRUE, trim = TRUE))
  }
  gridlines(x = SNR_TICKS, y = dec$at)
  for (m in c(setdiff(methods, "AUTO"), intersect(methods, "AUTO"))) {
    s <- STY[[m]]; x <- g[g$method == m, ]; x <- x[order(x$snr), ]
    # a white edge keeps EVB-auto apart from the lines it crosses
    if (m == "AUTO") lines(x$snr, x$center, col = "white", lwd = lw(LWD(m) + 2), xpd = FALSE)
    lines(x$snr, x$center, col = s$c, lty = LTY[[s$ls]], lwd = lw(LWD(m)), xpd = FALSE)
    if (!is.na(s$m)) points(x$snr, x$center, pch = s$m, col = if (m == "AUTO") "white" else s$c, bg = fill_of(s),
                            cex = mk(MSZ(m), s$m), lwd = lw(if (m == "AUTO") 0.8 else 1), xpd = FALSE)
  }
  up <- g[g$center > ylim[2], ]   # off the top: write the value
  if (nrow(up)) {
    # the arrow is drawn: the arrow character came out in a colour font
    h <- diff(log10(ylim))
    text(up$snr / 1.07, ylim[2], sprintf("%.0f", up$center), adj = c(1, 1.4), cex = 9 / par("ps"), col = INK)
    arrows(up$snr * 1.03, ylim[2] / 10^(0.085 * h), up$snr * 1.03, ylim[2] / 10^(0.02 * h), length = 0.035, lwd = lw(0.7),
           col = INK, xpd = FALSE)
  }
  spines()
  ticks(1, SNR_TICKS, format(SNR_TICKS, drop0trailing = TRUE, trim = TRUE), size = 10, minor = minor_log(xlim))
  ticks(2, dec$at, if (ynum) dec$labels else FALSE, size = 10, minor = setdiff(minor_log(ylim), dec$at))
  title_left(title)
  if (xlab) axis_label(1, "SNR", 1.75)
  if (ylab) axis_label(2, if (ratio) "Error ratio to EVB3-true" else "Relative squared error", 2.75)
}

legend_entries <- function(methods, rename = list()) {
  s <- STY[methods]
  list(legend = sapply(methods, function(m) if (is.null(rename[[m]])) STY[[m]]$lab else rename[[m]]),
       col = sapply(s, `[[`, "c"), lty = sapply(s, function(z) LTY[[z$ls]]), pch = sapply(s, `[[`, "m"),
       pt.bg = sapply(s, fill_of), pt.cex = sapply(methods, function(m) if (is.na(STY[[m]]$m)) 1 else mk(MSZ(m), STY[[m]]$m)),
       lwd = lw(sapply(methods, LWD)), font = ifelse(methods == "AUTO", 2, 1))
}
top_legend <- function(e, ncol) {
  band_legend(0.5, 0.985, e$legend, 10.5, ncol, handle = 2.2, colsep = 1.6, col = e$col, lty = e$lty, pch = e$pch,
              pt.bg = e$pt.bg, pt.cex = e$pt.cex, lwd = e$lwd, pt.lwd = lw(1), text.font = e$font)
}

# regression R1-R3 and factorization F (fig_jcgs_sim)
# ratio to EVB3-true (ratio = FALSE draws the errors themselves)
for (ratio in TRUE) {
reg <- c("ALS3", "RIDGE3", "EVB3", "ALS6", "RIDGE6", "EVB6", "AUTO", "ORACLE")
save_figure(OUT, if (ratio) "fig_jcgs_sim" else "fig_jcgs_sim_rse", 6.5, 6.13, 11, function() {
  X <- c(0.818, 3.875); Y <- c(3.162, 0.609); W <- 2.46; H <- 1.925
  panels <- list(list("R1", "(a) R1: 4\u00d74\u21923\u00d73"), list("R2", "(b) R2: 50\u00d730\u219220"),
                 list("R3", "(c) R3: 20\u219250\u00d730"))
  for (i in 1:3) draw_panel(c(X[(i - 1) %% 2 + 1], Y[(i - 1) %/% 2 + 1], W, H), summarize(a[a$set == panels[[i]][[1]], ], ratio), reg,
                            panels[[i]][[2]], ylab = (i %% 2 == 1), xlab = (i >= 3), ratio = ratio)
  draw_panel(c(X[2], Y[2], W, H), summarize(a[a$set == "F", ], ratio), c("ALS3", "EVB3", "ALS6", "EVB6", "AUTO", "ORACLE"),
             "(d) F: factorization", ylab = FALSE, xlab = TRUE, ratio = ratio)
  top_legend(legend_entries(c("AUTO", "ORACLE", "EVB3", "EVB6", "ALS3", "ALS6", "RIDGE3", "RIDGE6")), 4)
})

# imputation: 20, 50, 80% of cells or 20% of fibers missing
imp <- c("ALS3", "EVB3", "ALS6", "EVB6", "AUTO", "ORACLE")
pan2 <- list(list("M20", "20% of entries"), list("M50", "50% of entries"), list("M80", "80% of entries"), list("MF20", "20% of fibers"))
g2 <- lapply(pan2, function(p) summarize(a[a$set == p[[1]], ], ratio))
centers <- unlist(lapply(g2, function(g) g$center[g$method %in% imp]))
ylim2 <- c(min(centers) / 2.5, max(centers) * 2.5)
# ALS-EM6 with fibers missing at SNR 5 (about 140) is written at the top
if (ratio) ylim2 <- pad(c(centers[centers < 20], 10), log = TRUE)
save_figure(OUT, if (ratio) "fig_jcgs_imputation" else "fig_jcgs_imputation_rse", 6.5, 6.6, 11, function() {
  X <- c(0.818, 3.678); Y <- c(3.336, 0.609); W <- 2.657; H <- 2.108
  for (k in 1:4) draw_panel(c(X[(k - 1) %% 2 + 1], Y[(k - 1) %/% 2 + 1], W, H), g2[[k]], imp,
                            sprintf("(%s) %s missing", letters[k], pan2[[k]][[2]]), ylab = (k %% 2 == 1), xlab = (k >= 3), ylim = ylim2,
                            ynum = (k %% 2 == 1), ratio = ratio)
  top_legend(legend_entries(c("AUTO", "ORACLE", "EVB3", "EVB6", "ALS3", "ALS6"), list(ALS3 = "ALS-EM3", ALS6 = "ALS-EM6")), 3)
})
}

# Figure C1: components kept at working rank 6 and the deletion rank
SETC <- list(list("R1", AQUA, 24, "-"), list("R2", AQUA, 25, "--"), list("R3", AQUA, 23, ":"), list("F", ORANGE, 22, "-"),
             list("M20", BLUE, 21, "-"), list("M50", BLUE, 21, "--"), list("M80", PURPLE, 21, "-"), list("MF20", PURPLE, 21, "--"))
save_figure(OUT, "fig_jcgs_rank", 6.5, 3.9, 11, function() {
  X <- c(0.559, 3.549)
  pc <- list(list("EVB6", "eff_rank", "(a) EVBTOT, R = 6: effective rank"), list("AUTO", "selected_rank", "(b) EVB-auto: selected rank"))
  for (j in 1:2) {
    z <- a[a$method == pc[[j]][[1]], ]
    g <- aggregate(z[pc[[j]][[2]]], z[c("set", "snr")], mean)
    xlim <- pad(SNR, log = TRUE)
    panel(X[j], 0.609, 2.786, 2.527, xlim, c(0, 6.3), log = "x")
    gridlines(x = SNR_TICKS, y = 0:6)
    for (s in SETC) {
      x <- g[g$set == s[[1]], ]; x <- x[order(x$snr), ]
      lines(x$snr, x[[pc[[j]][[2]]]], col = s[[2]], lty = LTY[[s[[4]]]], lwd = lw(1.3))
      points(x$snr, x[[pc[[j]][[2]]]], pch = s[[3]], col = s[[2]], bg = if (s[[4]] != "-") "white" else s[[2]],
             cex = mk(4.5, s[[3]]), lwd = lw(1))
    }
    segments(xlim[1], 3, xlim[2], 3, col = GRAY, lwd = lw(0.8), lty = LTY[[":"]])
    spines()
    ticks(1, SNR_TICKS, format(SNR_TICKS, drop0trailing = TRUE, trim = TRUE), size = 10, minor = minor_log(xlim))
    ticks(2, 0:6, labels = (j == 1), size = 10)
    title_left(if (j == 1) expression("(a) EVBTOT, " * italic(R) == 6 * ": effective rank") else pc[[j]][[3]])
    axis_label(1, "SNR", 1.75)
    if (j == 1) axis_label(2, "Mean number of components", 2.2)
  }
  band_legend(0.5, 0.985, sapply(SETC, function(s) if (s[[1]] == "MF20") "MF" else s[[1]]), 10.5, 8, handle = 1.8, colsep = 0.8,
              col = sapply(SETC, `[[`, 2), lty = sapply(SETC, function(s) LTY[[s[[4]]]]), pch = sapply(SETC, `[[`, 3),
              pt.bg = sapply(SETC, function(s) if (s[[4]] != "-") "white" else s[[2]]),
              pt.cex = sapply(SETC, function(s) mk(4.5, s[[3]])), lwd = lw(1.3), pt.lwd = lw(1))
})
cat("ok", OUT, "\n")


## hematology (fig_jcgs_apps), kinetic (fig_jcgs_kinetic), amino acids (fig_jcgs_amino),
## colours and markers as in the simulation figures
EVB <- list(col = BLUE, pch = 21, ms = 4, lwd = 1.6)
ALS <- list(col = ORANGE, pch = 22, ms = 4, lwd = 1.6)
RID <- list(col = AQUA, pch = 24, ms = 4.5, lwd = 1.6)
REF <- list(col = GRAY, pch = 4, ms = 6, lwd = 1.2, mew = 1.4)
draw_line <- function(x, y, s) {
  lines(x, y, col = s$col, lwd = lw(s$lwd))
  points(x, y, pch = s$pch, col = s$col, bg = s$col, cex = mk(s$ms, s$pch), lwd = lw(if (is.null(s$mew)) 1 else s$mew))
}

# amino (a): smallest |correlation| of matched loadings and concentrations
af <- rd("amino_fixed.csv")
af <- af[af$rank >= 3, ]
af <- af[order(af$rank), ]

# amino (b): amplitudes of the rank-10 fits, largest first
ld <- rd("amino_rank10_loadings.csv", na.strings = character(0))
amps <- lapply(c(REFERENCE = "REFERENCE", EVBTOT = "EVBTOT", `ALS-EM` = "ALS-EM"), function(m) {
  z <- ld[ld$method == m, ]
  nrm <- tapply(z$value, list(z$component, z$mode), function(v) sqrt(sum(v^2)))
  a <- sort(apply(nrm, 1L, prod), decreasing = TRUE)
  a / a[1]
})

# kinetic: components above 1%, median over the folds
fits <- rd("kinetic_fit.csv")
# EVBTOT keeps the start with the highest ELBO, the others the lowest loss
first_of <- function(z, g, v) { z <- z[do.call(order, c(unname(as.list(z[g])), list(v), method = "radix")), ]; z[!duplicated(z[g]), ] }
fe <- fits[fits$method == "EVBTOT", ]; fo <- fits[fits$method != "EVBTOT", ]
best <- rbind(first_of(fe, c("fold", "rank"), -fe$score), first_of(fo, c("fold", "rank", "method"), fo$train_smse))
effr <- tapply(best$eff_rank, list(best$rank, best$method), median)
rk <- as.numeric(rownames(effr))

# hematology: RSE by working rank pooled over the ten fits, deletion from 20, visit mean and LOCF
ir <- rd("hematology.csv")
pool <- function(z) sum(z$sse) / sum(z$sst)

# drawn on its own devices, since the panels are set by par(mfrow)
draw_apps <- function() {
  ink <- "#252729"; cols <- c("#216CC2", "#D45827", "#123F73", "#999997", "#575957"); styles <- c("solid", "solid", "12", "solid", "43")
  pats <- list(list("visits", 2, "(a) Whole visits, 20%"), list("cells", 2, "(b) Single entries, 20%"),
               list("cells", 5, "(c) Single entries, 50%"), list("cells", 8, "(d) Single entries, 80%"))
  xt <- c(1, 5, 10, 15, 20); yt <- c(0.3, 1, 3, 10)
  par(mfrow = c(2, 2), oma = c(3.9, 0.1, 0.2, 0.3), mar = c(2, 3.3, 1.7, 0.6), cex = 1, col.axis = ink, col.lab = ink, fg = ink,
      mgp = c(1.8, 0.45, 0), tcl = -0.22, lend = "butt", ljoin = "round")
  for (i in 1:4) {
    z <- ir[ir$pattern == pats[[i]][[1]] & ir$h == pats[[i]][[2]], ]
    plot(NA, xlim = c(0.45, 20.55), ylim = c(0.225, 13), log = "y", axes = FALSE, xaxs = "i", yaxs = "i", xlab = "", ylab = "")
    abline(v = xt, h = yt, col = "#E5E5E2", lwd = 0.8)
    for (k in c(4, 5, 3)) abline(h = pool(z[z$method == c(NA, NA, "EVB_AUTO", "visit mean", "LOCF")[k], ]), col = cols[k], lty = styles[k], lwd = 1.5)
    for (j in 1:2) {
      v <- z[z$method == c("EVBTOT", "ALS-EM")[j], ]
      lines(1:20, sapply(split(v, v$rank), pool), type = "o", col = cols[j], bg = cols[j], pch = 20 + j, lwd = 1.45, cex = 0.56)
    }
    box(bty = "l", lwd = 0.85)
    axis(1, at = xt, cex.axis = 0.94, lwd = 0, lwd.ticks = 0.85)
    axis(1, at = setdiff(1:20, xt), labels = FALSE, tcl = -0.12, lwd = 0, lwd.ticks = 0.65)
    axis(2, at = yt, labels = yt, las = 1, cex.axis = 0.94, lwd = 0, lwd.ticks = 0.85)
    mtext(pats[[i]][[3]], 3, adj = 0, line = 0.46, cex = 1.04)
    if (i %% 2 == 1) mtext("RSE, hidden entries", 2, line = 2.05, cex = 0.96)
    if (i > 2) mtext("Working rank", 1, line = 1.85, cex = 0.96)
  }
  par(fig = c(0, 1, 0, 0.096), oma = rep(0, 4), mar = rep(0, 4), new = TRUE, cex = 1)
  plot.new()
  legend("center", legend = c("EVBTOT", "ALS-EM", "EVB-auto", "Visit mean", "LOCF"), col = cols, lty = styles, pch = c(21, 22, NA, NA, NA),
         pt.bg = cols, pt.cex = 0.66, lwd = 1.5, bty = "n", horiz = TRUE, cex = 0.95, x.intersp = 0.65)
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
grDevices::cairo_pdf(file.path(OUT, "fig_jcgs_apps.pdf"), 6.5, 4.94, family = "serif", pointsize = 10)
draw_apps(); invisible(dev.off())
grDevices::png(file.path(OUT, "fig_jcgs_apps.png"), 6.5, 4.94, units = "in", res = 200, type = "cairo", family = "serif", pointsize = 10)
draw_apps(); invisible(dev.off())

X2 <- c(0.62, 3.84); W2 <- 2.42

# kinetic regression: components above 1% against the working rank, median over the folds
save_figure(OUT, "fig_jcgs_kinetic", 3.8, 2.5, 10, function() {
  panel(0.62, 0.86, 2.9, 1.52, c(0.55, 10.45), c(0, 10.45))
  gridlines(x = c(1, 4, 7, 10), y = seq(0, 10, 2), width = 0.5)
  draw_line(rk, effr[, "RIDGE"], RID); draw_line(rk, effr[, "ALS"], ALS); draw_line(rk, effr[, "EVBTOT"], EVB)
  segments(0.55, 2, 10.45, 2, col = GRAY, lty = LTY[[":"]], lwd = lw(1))
  text(10, 1.2, "expected rank 2", adj = c(1, 0), cex = 8.5 / 10, col = MUTED)
  spines(); ticks(1, c(1, 4, 7, 10), size = 9); ticks(2, seq(0, 10, 2), size = 9)
  axis_label(1, "Working rank", 1.6); axis_label(2, "Components above 1%", 1.9)
  band_legend(0.5, 0.125, c("EVBTOT", "ALS", "RIDGE"), 9.5, 3, colsep = 1.2, col = c(BLUE, ORANGE, AQUA), lty = "solid",
              lwd = lw(1.6), pch = c(21, 22, 24), pt.bg = c(BLUE, ORANGE, AQUA),
              pt.cex = c(mk(4, 21), mk(4, 22), mk(4.5, 24)), pt.lwd = lw(1))
})

save_figure(OUT, "fig_jcgs_amino", 6.5, 2.75, 10, function() {
  panel(X2[1], 0.86, W2, 1.52, c(2.55, 10.45), c(-0.04, 1.05))
  gridlines(x = 3:10, y = seq(0, 1, 0.2), width = 0.5)
  for (m in c("ALS-EM", "EVBTOT")) draw_line(af$rank[af$method == m], af$min_conc_cor[af$method == m], if (m == "EVBTOT") EVB else ALS)
  spines(); ticks(1, 3:10, size = 9); ticks(2, seq(0, 1, 0.2), sprintf("%.1f", seq(0, 1, 0.2)), size = 9)
  title_left("(a) Fixed working ranks")
  axis_label(1, "Working rank", 1.6); axis_label(2, expression("Smallest |" * italic(r) * "|"), 1.9)

  panel(X2[2], 0.86, W2, 1.52, c(0.55, 10.45), c(-0.04, 1.05))
  gridlines(x = c(1, 4, 7, 10), y = seq(0, 1, 0.2), width = 0.5)
  for (m in names(amps)) draw_line(seq_along(amps[[m]]), amps[[m]], list(REFERENCE = REF, EVBTOT = EVB, `ALS-EM` = ALS)[[m]])
  spines(); ticks(1, c(1, 4, 7, 10), size = 9); ticks(2, seq(0, 1, 0.2), sprintf("%.1f", seq(0, 1, 0.2)), size = 9)
  title_left("(b) Working rank 10")
  axis_label(1, "Component", 1.6); axis_label(2, "Amplitude / largest", 2.5)

  band_legend(0.5, 0.11, c("EVBTOT", "ALS-EM", "reference fit"), 9.5, 3, col = c(BLUE, ORANGE, GRAY),
              lty = "solid", lwd = lw(c(1.6, 1.6, 1.2)), pch = c(21, 22, 4), pt.bg = c(BLUE, ORANGE, NA),
              pt.cex = c(mk(4, 21), mk(4, 22), mk(6, 4)), pt.lwd = lw(c(1, 1, 1.4)))
})
cat("ok", OUT, "\n")


## response loadings of the kinetic components (fig_jcgs_components)
d <- rd("kinetic_components_loadings.csv"); cs <- rd("kinetic_comp.csv")
fits <- list(c("EVB_AUTO", "EVB-auto"), c("RIDGE", "RIDGE"), c("ALS", "ALS"))
unit <- function(g) { g <- g / sqrt(sum(g^2)); g * sign(g[which.max(abs(g))]) }

# response loadings of the nonzero components, largest first
resp <- lapply(fits, function(fm) {
  f <- d[d$method == fm[1] & d$mode == "response", ]
  live <- cs[cs$method == fm[1] & cs$amplitude > 0, ]
  live <- live[order(-live$amplitude), ]
  m <- sapply(live$component, function(cc) { z <- f[f$component == cc, ]; unit(z$value[order(z$index)]) })
  stopifnot(nrow(m) == 2)
  list(label = fm[2], m = m)
})

save_figure(OUT, "fig_jcgs_components", 6.5, 2.35, 10, function() {
  X <- c(0.62, 2.68, 4.74); W <- 1.62; H <- 1.12; Y0 <- 0.86
  for (i in seq_along(resp)) {
    m <- resp[[i]]$m; K <- ncol(m)
    xl <- c(0.4, max(K, 3) + 0.6)
    panel(X[i], Y0, W, H, xl, c(-1.08, 1.08))
    gridlines(y = c(-1, -0.5, 0.5, 1), width = 0.5)
    segments(xl[1], 0, xl[2], 0, col = GRAY, lwd = lw(0.6))
    for (k in seq_len(K)) {
      rect(k - 0.36, pmin(0, m[1, k]), k, pmax(0, m[1, k]), col = BLUE, border = NA)
      rect(k, pmin(0, m[2, k]), k + 0.36, pmax(0, m[2, k]), col = ORANGE, border = NA)
    }
    spines()
    ticks(1, seq_len(K), if (K > 5) ifelse(seq_len(K) %% 2 == 1, seq_len(K), "") else seq_len(K), size = 9)
    ticks(2, c(-1, 0, 1), if (i == 1) tick_labels(c(-1, 0, 1)) else FALSE, size = 9)
    title_left(sprintf("(%s) %s, %d components", letters[i], resp[[i]]$label, K))
    axis_label(1, "Component, largest first", 1.55)
    if (i == 1) axis_label(2, "Response loading", 1.6)
  }
  band_legend(0.5, 0.115, c("adrenaline", "noradrenaline"), 9.5, 2, col = c(BLUE, ORANGE), pch = 15,
              pt.cex = mk(6, 22), lty = NA, lwd = NA)
})
cat("ok", OUT, "\n")
