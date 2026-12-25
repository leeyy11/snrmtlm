## ============================================================================
## make_figures.R -- draws Figures 1-3 of the main text with base R graphics.
##   fig_bias()        Figure 1: bias in the binary layers G2 and G3
##   fig_coverage()    Figure 2: coverage in the same cells and layers
##   fig_application() Figure 3: application, flare-free months gained
## The plotted numbers are typed in below from the paper's tables (the Web
## Tables of full per-cell results for the simulations; the application
## table of the main text and the three-level Web Table for the
## application), so the script needs no package and no data file.
##   Usage: source("make_figures.R")   or   Rscript make_figures.R
##   Output: one file per figure in out_dir (EPS, or PDF if the file name
##   ends in .pdf).
## ============================================================================
out_dir <- "."

sim <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
layer cell param    bias    mcse  cover cover_mcse ipcw_bias ipcw_mcse
G2    V1   psi1    0.0027  0.0019  0.946      0.010    0.0026    0.0020
G2    V2   psi1    0.0034  0.0020  0.946      0.010    0.1270    0.0019
G2    V3   psi1    0.0026  0.0019  0.946      0.010    0.0026    0.0020
G2    V4   psi1    0.1271  0.0019  0.140      0.016    0.1270    0.0019
G2    V5   psi1    0.0026  0.0019  0.942      0.010   -0.0123    0.0019
G2    V6   psi1    0.0032  0.0020  0.946      0.010    0.0026    0.0020
G2    V7   psi1   -0.0400  0.0020  0.882      0.014   -0.0123    0.0019
G2    V8   psi1    0.0036  0.0019  0.944      0.010    0.1179    0.0018
G2    V1   psi2   -0.0016  0.0042  0.930      0.011   -0.0015    0.0042
G2    V2   psi2   -0.0008  0.0042  0.924      0.012    0.0601    0.0041
G2    V3   psi2   -0.0014  0.0042  0.928      0.012   -0.0015    0.0042
G2    V4   psi2    0.0600  0.0040  0.892      0.014    0.0601    0.0041
G2    V5   psi2   -0.0013  0.0041  0.932      0.011    0.0799    0.0040
G2    V6   psi2   -0.0027  0.0045  0.930      0.011   -0.0015    0.0042
G2    V7   psi2    0.0101  0.0043  0.942      0.010    0.0799    0.0040
G2    V8   psi2   -0.0022  0.0041  0.926      0.012    0.1044    0.0040
G2    V1   psi3   -0.0010  0.0017  0.936      0.011   -0.0007    0.0018
G2    V2   psi3    0.0016  0.0018  0.950      0.010    0.0170    0.0017
G2    V3   psi3   -0.0008  0.0018  0.948      0.010   -0.0007    0.0018
G2    V4   psi3    0.0170  0.0017  0.912      0.013    0.0170    0.0017
G2    V5   psi3   -0.0011  0.0017  0.928      0.012    0.0067    0.0017
G2    V6   psi3   -0.0012  0.0019  0.928      0.012   -0.0007    0.0018
G2    V7   psi3   -0.0135  0.0018  0.928      0.012    0.0067    0.0017
G2    V8   psi3    0.0015  0.0017  0.948      0.010    0.0234    0.0016
G2    V1   tau     0.0027  0.0030  0.920      0.012        NA        NA
G2    V2   tau     0.0047  0.0030  0.924      0.012        NA        NA
G2    V3   tau     0.0024  0.0030  0.924      0.012        NA        NA
G2    V4   tau     0.2870  0.0029  0.006      0.003        NA        NA
G2    V5   tau     0.0029  0.0030  0.924      0.012        NA        NA
G2    V6   tau     0.0024  0.0031  0.934      0.011        NA        NA
G2    V7   tau    -0.0597  0.0030  0.850      0.016        NA        NA
G2    V8   tau     0.0036  0.0030  0.926      0.012        NA        NA
G3    V1   psi1    0.0019  0.0019  0.932      0.011    0.0018    0.0019
G3    V2   psi1    0.0016  0.0019  0.928      0.012    0.1118    0.0018
G3    V3   psi1    0.0018  0.0019  0.936      0.011    0.0018    0.0019
G3    V4   psi1    0.1118  0.0018  0.164      0.017    0.1118    0.0018
G3    V5   psi1    0.0019  0.0019  0.928      0.012    0.0039    0.0019
G3    V6   psi1    0.0016  0.0020  0.934      0.011    0.0018    0.0019
G3    V7   psi1   -0.0315  0.0020  0.868      0.015    0.0039    0.0019
G3    V8   psi1    0.0017  0.0019  0.932      0.011    0.1138    0.0018
G3    V1   psi2   -0.0007  0.0037  0.932      0.011    0.0001    0.0039
G3    V2   psi2    0.0027  0.0037  0.930      0.011    0.0234    0.0037
G3    V3   psi2   -0.0005  0.0038  0.938      0.011    0.0001    0.0039
G3    V4   psi2    0.0231  0.0036  0.912      0.013    0.0234    0.0037
G3    V5   psi2   -0.0014  0.0037  0.936      0.011    0.0442    0.0038
G3    V6   psi2   -0.0015  0.0040  0.934      0.011    0.0001    0.0039
G3    V7   psi2    0.0431  0.0038  0.904      0.013    0.0442    0.0038
G3    V8   psi2    0.0011  0.0037  0.934      0.011    0.0344    0.0037
G3    V1   psi3   -0.0006  0.0014  0.952      0.010   -0.0001    0.0014
G3    V2   psi3   -0.0029  0.0014  0.950      0.010   -0.0007    0.0013
G3    V3   psi3   -0.0004  0.0014  0.948      0.010   -0.0001    0.0014
G3    V4   psi3   -0.0009  0.0013  0.950      0.010   -0.0007    0.0013
G3    V5   psi3   -0.0004  0.0013  0.958      0.009    0.0023    0.0014
G3    V6   psi3   -0.0012  0.0015  0.938      0.011   -0.0001    0.0014
G3    V7   psi3   -0.0109  0.0014  0.942      0.010    0.0023    0.0014
G3    V8   psi3   -0.0027  0.0014  0.946      0.010   -0.0045    0.0014
G3    V1   tau     0.0033  0.0026  0.944      0.010        NA        NA
G3    V2   tau     0.0066  0.0026  0.944      0.010        NA        NA
G3    V3   tau    -0.0028  0.0026  0.940      0.011        NA        NA
G3    V4   tau     0.2330  0.0026  0.014      0.005        NA        NA
G3    V5   tau     0.0025  0.0026  0.944      0.010        NA        NA
G3    V6   tau     0.0018  0.0027  0.954      0.009        NA        NA
G3    V7   tau    -0.0093  0.0027  0.948      0.010        NA        NA
G3    V8   tau     0.0050  0.0026  0.946      0.010        NA        NA
")

app <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
analysis      x    tau     lo     hi
binary        12  -0.93  -1.27  -0.60
binary        18  -2.48  -3.34  -1.78
binary        24  -4.36  -5.72  -3.12
binary        30  -6.27  -8.54  -4.11
continue      12  -0.88  -1.19  -0.55
continue      18  -2.41  -3.16  -1.66
continue      24  -4.35  -5.68  -3.05
continue      30  -6.45  -8.72  -4.33
taper         12  -0.84  -1.20  -0.41
taper         18  -2.21  -3.17  -1.06
taper         24  -3.74  -5.46  -1.59
taper         30  -5.13  -8.47  -1.54
duration    13.8  -7.26 -10.26  -4.58
duration    34.4  -6.71  -9.26  -4.55
duration   116.9  -4.62  -8.51  -0.86
")

stopifnot(nrow(sim) == 64, nrow(app) == 15)

## ---------------------------------------------------------------- shared settings
cells <- paste0("V", 1:8)
cell_lab <- expression(
  "V1  all correct",
  "V2  " * italic(e) * " wrong",
  "V3  " * mu * " wrong",
  "V4  " * italic(e) * " and " * mu * " wrong",
  "V5  " * italic(K) * " wrong",
  "V6  no augmentation",
  "V7  " * italic(K) * " wrong, no augm.",
  "V8  " * italic(e) * " and " * italic(K) * " wrong")
layers    <- c("G2", "G3")
layer_lab <- c("Null layer (G2)", "Non-null layer (G3)")
params    <- c("psi1", "psi2", "psi3", "tau")
failures  <- c(4, 7)                    # designed double failures (shaded rows)

col_main <- "black";  col_comp <- "grey40"
col_rule <- "grey35"; col_grid <- "grey88"; col_shade <- "grey93"

W <- 6.5                                # figure width, inches (letter page, 1 in margins)
LEFT <- 1.85; GAP <- 0.11               # left margin of column 1 and side margin, inches
PW <- (W - LEFT - 7 * GAP) / 4          # width of each plotting region, inches

get_rows <- function(layer, param) {
  d <- sim[sim$layer == layer & sim$param == param, ]
  d[match(cells, d$cell), ]
}

## opens the output file: EPS unless the file name ends in .pdf
open_dev <- function(file, width, height) {
  path <- file.path(out_dir, file)
  if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
    pdf(path, width = width, height = height, pointsize = 10, family = "Times")
  } else {
    postscript(path, width = width, height = height, horizontal = FALSE, onefile = FALSE,
               paper = "special", pointsize = 10, family = "Times")
  }
}

## opens the file and sets up the 2 x 4 grid of panels
open_grid <- function(file, height) {
  open_dev(file, W, height)
  par(omi = c(0.60, 0, 0, 0))             # room at the bottom for the axis title and legend
  layout(matrix(1:8, nrow = 2, byrow = TRUE),
         widths = c(LEFT + PW + GAP, rep(PW + 2 * GAP, 3)))
  par(cex = 1)                            # layout() shrinks text; set it back
}

## draws one empty panel: shaded rows, axis, cell labels (column 1), title (row 1)
start_panel <- function(i, j, xlim, at, title, hadj = rep(0.5, length(at))) {
  par(mai = c(0.26, if (j == 1) LEFT else GAP, 0.30, GAP))
  plot(NA, xlim = xlim, ylim = c(8.6, 0.4), axes = FALSE, xlab = "", ylab = "",
       xaxs = "i", yaxs = "i")
  usr <- par("usr")
  rect(usr[1], failures - 0.5, usr[2], failures + 0.5, col = col_shade, border = NA)
  lab <- format(at, nsmall = 2)
  for (t in seq_along(at))                 # hadj: 0 = label starts at the tick, 1 = ends at it
    axis(1, at = at[t], labels = if (i == 2) lab[t] else FALSE, hadj = hadj[t], tcl = -0.2,
         mgp = c(1.5, 0.35, 0), lwd = 0, lwd.ticks = 0.6, col.axis = "grey30", cex.axis = 0.9)
  box(bty = "l", col = col_rule, lwd = 0.6)
  if (j == 1) {
    text(usr[1] - xinch(0.07), 1:8, cell_lab, adj = c(1, 0.5), xpd = NA, cex = 0.95)
    text(usr[1] - xinch(LEFT - 0.13), 4.5, layer_lab[i], srt = 90, xpd = NA)
  }
  if (i == 1) text(mean(usr[1:2]), usr[4] + yinch(0.14), title, xpd = NA, cex = 1.15)
}

## point with a horizontal bar of +/- 2 Monte Carlo SE
bar_point <- function(x, se, y, pch, col, bg) {
  segments(x - 2 * se, y, x + 2 * se, y, col = col, lwd = 1)
  points(x, y, pch = pch, col = col, bg = bg, cex = 0.95)
}

## text centred under the plotting area, 'up' inches above the bottom edge of the page
X_MID <- LEFT + (W - LEFT) / 2
bottom_text <- function(label, up) {
  text(grconvertX(X_MID, "inches", "user"), grconvertY(up, "inches", "user"), label, xpd = NA)
}

## ---------------------------------------------------------------- Figure 1: bias
## all eight panels share one x-axis, so distances from zero can be compared across panels
fig_bias <- function(file = "fig_sim_bias.pdf", height = 5.2) {
  titles <- expression(hat(psi)[1], hat(psi)[2], hat(psi)[3],
                       hat(tau) * "(" * italic(M) * ")")
  r <- range(c(sim$bias - 2 * sim$mcse, sim$bias + 2 * sim$mcse,
               sim$ipcw_bias - 2 * sim$ipcw_mcse, sim$ipcw_bias + 2 * sim$ipcw_mcse, 0),
             na.rm = TRUE)
  xlim <- r + c(-1, 1) * 0.05 * diff(r)
  at <- pretty(xlim, n = 3); at <- at[at >= xlim[1] & at <= xlim[2]]
  open_grid(file, height)
  on.exit(dev.off())
  for (i in 1:2) for (j in 1:4) {
    start_panel(i, j, xlim, at, titles[j])
    abline(v = at, col = col_grid, lwd = 0.6)
    abline(v = 0, col = col_rule, lwd = 0.8)
    d <- get_rows(layers[i], params[j])
    if (j <= 3) {
      bar_point(d$ipcw_bias, d$ipcw_mcse, 1:8 + 0.17, 24, col_comp, "white")
      bar_point(d$bias, d$mcse, 1:8 - 0.17, 16, col_main, col_main)
    } else {
      bar_point(d$bias, d$mcse, 1:8, 16, col_main, col_main)
    }
  }
  bottom_text(expression("Bias (bars: " %+-% "2 Monte Carlo SE)"), 0.46)
  legend(grconvertX(X_MID, "inches", "user"), grconvertY(0.03, "inches", "user"),
         legend = c("Proposed", expression("IPCW g-estimator (" * psi * " only)")),
         pch = c(16, 24), col = c(col_main, col_comp), pt.bg = c(col_main, "white"),
         horiz = TRUE, bty = "n", xjust = 0.5, yjust = 0, xpd = NA)
  invisible(NULL)
}

## ---------------------------------------------------------------- Figure 2: coverage
fig_coverage <- function(file = "fig_sim_coverage.pdf", height = 5.0, lo = 0.80) {
  titles <- expression(psi[1], psi[2], psi[3], tau * "(" * italic(M) * ")")
  open_grid(file, height)
  on.exit(dev.off())
  for (i in 1:2) for (j in 1:4) {
    start_panel(i, j, c(lo, 1), c(lo, (lo + 1) / 2, 1), titles[j], hadj = c(0, 0.5, 1))
    abline(v = c(0.93, 0.97), col = col_rule, lwd = 0.8, lty = 2)   # prespecified range
    abline(v = 0.95, col = col_rule, lwd = 0.8)
    d <- get_rows(layers[i], params[j])
    y <- 1:8
    ok <- d$cover >= lo
    bar_point(d$cover[ok], d$cover_mcse[ok], y[ok], 16, col_main, col_main)
    if (any(!ok)) {                               # off the scale: arrow and printed value
      arrows(lo + 0.026, y[!ok], lo + 0.006, y[!ok], length = 0.05, lwd = 1)
      text(lo + 0.035, y[!ok], sprintf("%.3f", d$cover[!ok]), adj = c(0, 0.5), cex = 0.9)
    }
  }
  bottom_text(expression("Coverage of the 95% percentile interval (bars: " %+-%
                           "2 Monte Carlo SE)"), 0.30)
  invisible(NULL)
}

## ---------------------------------------------------------------- Figure 3: application
## plotted as gains in flare-free months = -tau-hat, so the interval ends swap.
## panels: any of "a" (binary analysis: continue vs. stop),
##                "b" (three-level analysis: continue and taper vs. stop),
##                "c" (binary analysis at 30 months by disease duration)
fig_application <- function(file = "fig_application.pdf", panels = c("a", "b"), height = 3.0) {
  panels <- match.arg(panels, c("a", "b", "c"), several.ok = TRUE)
  n <- length(panels)
  app$gain <- -app$tau; app$lower <- -app$hi; app$upper <- -app$lo
  width <- if (n == 1) 3.4 else W
  l1 <- 0.78; l2 <- 0.22; rgt <- 0.10
  pw <- (width - l1 - (n - 1) * l2 - n * rgt) / n
  open_dev(file, width, height)
  on.exit(dev.off())
  if (n > 1) {
    layout(matrix(1:n, nrow = 1), widths = c(l1 + pw + rgt, rep(l2 + pw + rgt, n - 1)))
    par(cex = 1)
  }
  months <- c(12, 18, 24, 30)
  heading <- c(a = "Continue vs. stop", b = "Three treatment levels",
               c = "At 30 months, by duration")

  ## top of the vertical axis: the next whole month above the largest upper limit drawn
  drawn <- unlist(list(a = "binary", b = c("continue", "taper"), c = "duration")[panels])
  ytop <- ceiling(max(app$upper[app$analysis %in% drawn]))

  panel <- function(k, xlim, at, labels, title, xlab) {
    par(mai = c(0.58, if (k == 1) l1 else l2, 0.36, rgt))
    plot(NA, xlim = xlim, ylim = c(-0.3, ytop + 0.2), axes = FALSE, xlab = "", ylab = "", yaxs = "i")
    abline(h = seq_len(ytop), col = col_grid, lwd = 0.6)
    abline(h = 0, col = col_rule, lwd = 0.8)
    axis(1, at = at, labels = labels, tcl = -0.2, mgp = c(1.5, 0.4, 0), lwd = 0,
         lwd.ticks = 0.6, col.axis = "grey30")
    axis(2, at = 0:ytop, labels = (k == 1), las = 1, tcl = -0.2, mgp = c(1.5, 0.5, 0), lwd = 0,
         lwd.ticks = 0.6, col.axis = "grey30")
    box(bty = "l", col = col_rule, lwd = 0.6)
    mtext(title, side = 3, line = 0.5, adj = 0, cex = 1.05)
    mtext(xlab, side = 1, line = 2.1)
    if (k == 1) {
      mtext("Flare-free months gained", side = 2, line = 3.2)
      mtext("relative to stopping", side = 2, line = 2.1)
    }
  }
  series <- function(d, x, col, pch, bg, lty) {
    if (!is.na(lty)) lines(x, d$gain, col = col, lty = lty, lwd = 1.2)
    arrows(x, d$lower, x, d$upper, angle = 90, code = 3, length = 0.025, col = col, lwd = 1)
    points(x, d$gain, pch = pch, col = col, bg = bg, cex = 1.2)
  }
  pick <- function(name) app[app$analysis == name, ]

  for (k in seq_len(n)) {
    what <- panels[k]
    title <- paste0(if (n > 1) paste0("(", letters[k], ") ") else "", heading[[what]])
    if (what == "a") {
      panel(k, c(9.5, 32.5), months, months, title, "Months since index visit")
      series(pick("binary"), months, col_main, 16, col_main, 1)
    }
    if (what == "b") {
      panel(k, c(9.5, 32.5), months, months, title, "Months since index visit")
      series(pick("continue"), months - 0.5, col_main, 16, col_main, 1)
      series(pick("taper"),    months + 0.5, col_comp, 24, "white",  2)
      legend("topleft", legend = c("Continue", "Taper"), pch = c(16, 24), lty = c(1, 2),
             col = c(col_main, col_comp), pt.bg = c(col_main, "white"), bty = "n", inset = 0.01)
    }
    if (what == "c") {
      dur <- pick("duration")
      panel(k, c(0.4, 3.6), 1:3, sprintf("%.1f", dur$x), title, "Disease duration (months)")
      series(dur, 1:3, col_main, 16, col_main, NA)
    }
  }
  invisible(NULL)
}

## ---------------------------------------------------------------- draw all three
fig_bias()
fig_coverage()
fig_application()                      # panels (a) and (b); see the comment above the function

