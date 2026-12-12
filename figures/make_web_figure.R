## ============================================================================
## make_web_figure.R -- draws Web Figure 1 (summary of the nineteen
## configuration-cells of the categorical layer G4) with base R graphics.
## The plotted numbers are typed in below from the Web Table of full
## per-cell results of that layer, so the script needs no package and no
## data file.
##   Usage: source("make_web_figure.R")   or   Rscript make_web_figure.R
##   Output: web_fig_g4.eps in out_dir.
## ============================================================================
out_dir <- "."

g4 <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
config cell coord    bias   mcse cover
G4null K1   psi1  -0.0008 0.0022 0.952
G4null K1   psi2   0.0036 0.0044 0.966
G4null K1   psi3  -0.0001 0.0019 0.950
G4null K1   psi4   0.0002 0.0020 0.962
G4null K1   psi5  -0.0001 0.0043 0.936
G4null K1   psi6   0.0019 0.0018 0.944
G4null K2   psi1  -0.0067 0.0022 0.948
G4null K2   psi2   0.0088 0.0044 0.972
G4null K2   psi3   0.0017 0.0019 0.964
G4null K2   psi4  -0.0023 0.0021 0.962
G4null K2   psi5   0.0050 0.0043 0.940
G4null K2   psi6   0.0047 0.0019 0.944
G4null K3   psi1  -0.0025 0.0022 0.956
G4null K3   psi2   0.0039 0.0044 0.964
G4null K3   psi3   0.0011 0.0019 0.956
G4null K3   psi4   0.0025 0.0020 0.966
G4null K3   psi5  -0.0007 0.0042 0.938
G4null K3   psi6   0.0005 0.0018 0.940
G4null K4   psi1   0.0782 0.0022 0.662
G4null K4   psi2   0.0485 0.0045 0.922
G4null K4   psi3   0.0139 0.0019 0.946
G4null K4   psi4   0.1259 0.0020 0.216
G4null K4   psi5   0.0583 0.0042 0.912
G4null K4   psi6   0.0228 0.0018 0.910
G4null K5   psi1  -0.0009 0.0022 0.954
G4null K5   psi2   0.0033 0.0043 0.958
G4null K5   psi3  -0.0004 0.0019 0.952
G4null K5   psi4   0.0000 0.0020 0.964
G4null K5   psi5   0.0001 0.0042 0.940
G4null K5   psi6   0.0015 0.0018 0.944
G4null K6   psi1  -0.0305 0.0022 0.918
G4null K6   psi2   0.0096 0.0046 0.962
G4null K6   psi3  -0.0077 0.0019 0.942
G4null K6   psi4  -0.0507 0.0021 0.808
G4null K6   psi5   0.0137 0.0045 0.930
G4null K6   psi6  -0.0125 0.0019 0.932
G4null K7   psi1  -0.0018 0.0020 0.956
G4null K7   psi2   0.0038 0.0042 0.942
G4null K7   psi3  -0.0009 0.0018 0.940
G4P    K1   psi1   0.0024 0.0022 0.942
G4P    K1   psi2  -0.0014 0.0043 0.946
G4P    K1   psi3   0.0017 0.0018 0.942
G4P    K1   psi4  -0.0005 0.0020 0.952
G4P    K1   psi5   0.0032 0.0041 0.946
G4P    K1   psi6   0.0033 0.0017 0.934
G4P    K2   psi1  -0.0024 0.0022 0.944
G4P    K2   psi2   0.0051 0.0043 0.948
G4P    K2   psi3   0.0014 0.0018 0.950
G4P    K2   psi4  -0.0020 0.0020 0.950
G4P    K2   psi5   0.0088 0.0041 0.942
G4P    K2   psi6   0.0013 0.0017 0.936
G4P    K3   psi1   0.0009 0.0021 0.944
G4P    K3   psi2  -0.0010 0.0043 0.944
G4P    K3   psi3   0.0022 0.0018 0.946
G4P    K3   psi4   0.0015 0.0020 0.954
G4P    K3   psi5   0.0024 0.0041 0.948
G4P    K3   psi6   0.0024 0.0017 0.934
G4P    K4   psi1   0.0852 0.0022 0.594
G4P    K4   psi2   0.0214 0.0044 0.948
G4P    K4   psi3   0.0034 0.0018 0.954
G4P    K4   psi4   0.1314 0.0020 0.156
G4P    K4   psi5   0.0205 0.0041 0.926
G4P    K4   psi6   0.0038 0.0017 0.932
G4P    K5   psi1   0.0022 0.0021 0.950
G4P    K5   psi2  -0.0012 0.0043 0.948
G4P    K5   psi3   0.0019 0.0018 0.940
G4P    K5   psi4  -0.0006 0.0020 0.956
G4P    K5   psi5   0.0030 0.0041 0.944
G4P    K5   psi6   0.0036 0.0017 0.926
G4P    K6   psi1  -0.0216 0.0022 0.930
G4P    K6   psi2   0.0246 0.0045 0.948
G4P    K6   psi3  -0.0041 0.0019 0.940
G4P    K6   psi4  -0.0410 0.0021 0.874
G4P    K6   psi5   0.0560 0.0044 0.918
G4P    K6   psi6  -0.0074 0.0017 0.932
G4P    K7   psi1  -0.0012 0.0020 0.952
G4P    K7   psi2   0.0071 0.0040 0.952
G4P    K7   psi3   0.0004 0.0017 0.926
G4N    K1   psi1  -0.0004 0.0023 0.936
G4N    K1   psi2  -0.0002 0.0045 0.942
G4N    K1   psi3  -0.0014 0.0017 0.942
G4N    K1   psi4   0.0004 0.0022 0.942
G4N    K1   psi5   0.0011 0.0041 0.954
G4N    K1   psi6   0.0016 0.0016 0.964
G4N    K7   psi1  -0.0003 0.0022 0.944
G4N    K7   psi2   0.0050 0.0041 0.954
G4N    K7   psi3  -0.0008 0.0016 0.960
G4R    K8   psi1   0.0010 0.0052 0.944
G4R    K8   psi2   0.0024 0.0097 0.952
G4R    K8   psi3  -0.0050 0.0041 0.946
G4R    K8   psi4  -0.0008 0.0020 0.936
G4R    K8   psi5   0.0043 0.0037 0.936
G4R    K8   psi6  -0.0002 0.0015 0.934
G4R    K8c  psi1  -0.0009 0.0019 0.932
G4R    K8c  psi2   0.0046 0.0036 0.938
G4R    K8c  psi3  -0.0006 0.0015 0.934
G4R    K8d  psi1  -0.0035 0.0020 0.942
G4R    K8d  psi2   0.0110 0.0037 0.936
G4R    K8d  psi3  -0.0030 0.0015 0.938
G4null K1   tau1   0.0023 0.0029 0.944
G4null K1   tau2   0.0003 0.0029 0.936
G4null K2   tau1  -0.0022 0.0029 0.942
G4null K2   tau2   0.0011 0.0029 0.936
G4null K3   tau1  -0.0002 0.0030 0.942
G4null K3   tau2   0.0033 0.0029 0.934
G4null K4   tau1   0.1753 0.0030 0.262
G4null K4   tau2   0.2599 0.0028 0.016
G4null K5   tau1   0.0018 0.0029 0.948
G4null K5   tau2   0.0002 0.0029 0.934
G4null K6   tau1  -0.0385 0.0031 0.900
G4null K6   tau2  -0.0662 0.0030 0.838
G4null K7   tau1   0.0007 0.0014 0.936
G4null K7   tau2   0.0011 0.0028 0.936
G4P    K1   tau1   0.0012 0.0027 0.958
G4P    K1   tau2   0.0005 0.0025 0.970
G4P    K2   tau1   0.0000 0.0027 0.956
G4P    K2   tau2   0.0040 0.0025 0.960
G4P    K3   tau1  -0.0009 0.0027 0.958
G4P    K3   tau2   0.0030 0.0025 0.968
G4P    K4   tau1   0.1480 0.0028 0.334
G4P    K4   tau2   0.2184 0.0025 0.020
G4P    K5   tau1   0.0010 0.0027 0.960
G4P    K5   tau2   0.0001 0.0025 0.970
G4P    K6   tau1  -0.0099 0.0028 0.956
G4P    K6   tau2  -0.0094 0.0027 0.946
G4P    K7   tau1   0.0015 0.0012 0.960
G4P    K7   tau2   0.0030 0.0025 0.958
G4N    K1   tau1  -0.0034 0.0026 0.952
G4N    K1   tau2  -0.0008 0.0024 0.966
G4N    K7   tau1  -0.0021 0.0012 0.964
G4N    K7   tau2  -0.0042 0.0024 0.962
G4R    K8   tau1   0.0002 0.0061 0.962
G4R    K8   tau2   0.0006 0.0023 0.928
G4R    K8c  tau1   0.0009 0.0022 0.926
G4R    K8d  tau1   0.0016 0.0011 0.934
G4R    K8d  tau2   0.0031 0.0023 0.930
")

stopifnot(nrow(g4) == 136)
g4$z <- g4$bias / g4$mcse

## ---------------------------------------------------------------- rows of the figure
rows <- data.frame(
  config = c(rep("G4null", 7), rep("G4P", 7), rep("G4N", 2), rep("G4R", 3)),
  cell   = c(paste0("K", 1:7), paste0("K", 1:7), "K1", "K7", "K8", "K8c", "K8d"),
  stringsAsFactors = FALSE)
gap <- 0.7                                           # extra space between configurations
rows$y <- seq_len(nrow(rows)) + gap * (as.integer(factor(rows$config, levels = unique(rows$config))) - 1)
config_lab <- c(G4null = "G4-null", G4P = "G4-P", G4N = "G4-N", G4R = "G4-R")
cell_lab <- list(
  K1  = "K1  all correct",
  K2  = quote("K2  " * italic(e) * " wrong"),
  K3  = quote("K3  " * italic(e) * " collapsed"),
  K4  = quote("K4  " * italic(e) * " and " * mu * " wrong"),
  K5  = quote("K5  " * italic(K) * " wrong"),
  K6  = quote("K6  " * italic(K) * " wrong, no augm."),
  K7  = "K7  score-based blip",
  K8  = "K8  level-specific blip",
  K8c = "K8c  taper level merged",
  K8d = "K8d  score-based blip")

col_main <- "black"; col_comp <- "grey40"; col_rule <- "grey35"
W <- 6.5; LEFT <- 2.05; GAP <- 0.10
PW <- (W - LEFT - 7 * GAP) / 4
ZCAP <- 6                                            # |bias / MCSE| above this is shown as an arrow
YLIM <- c(max(rows$y) + 0.7, 0.3)

open_dev <- function(file, width, height) {
  path <- file.path(out_dir, file)
  if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
    pdf(path, width = width, height = height, pointsize = 10, family = "Times")
  } else {
    postscript(path, width = width, height = height, horizontal = FALSE, onefile = FALSE,
               paper = "special", pointsize = 10, family = "Times")
  }
}

## empty panel; j = column 1..4
start_panel <- function(j, xlim, at, labels, hadj, title, subtitle) {
  par(mai = c(0.30, if (j == 1) LEFT else GAP, 0.48, GAP))
  plot(NA, xlim = xlim, ylim = YLIM, axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  usr <- par("usr")
  for (t in seq_along(at))
    axis(1, at = at[t], labels = labels[t], hadj = hadj[t], tcl = -0.2, mgp = c(1.5, 0.35, 0),
         lwd = 0, lwd.ticks = 0.6, col.axis = "grey30", cex.axis = 0.9)
  box(bty = "l", col = col_rule, lwd = 0.6)
  text(mean(usr[1:2]), usr[4] + yinch(0.31), title, xpd = NA, cex = 1.1)
  text(mean(usr[1:2]), usr[4] + yinch(0.13), subtitle, xpd = NA, cex = 0.95)
  if (j == 1) {
    text(usr[1] - xinch(0.07), rows$y, as.expression(cell_lab[rows$cell]), adj = c(1, 0.5),
         xpd = NA, cex = 0.92)
    for (cf in unique(rows$config))
      text(usr[1] - xinch(LEFT - 0.13), mean(rows$y[rows$config == cf]), config_lab[[cf]],
           srt = 90, xpd = NA)
  }
}

## values of one kind of coordinate for every row of the figure, with the row's y position
pick <- function(pattern) {
  d <- g4[grepl(pattern, g4$coord), ]
  d$y <- rows$y[match(paste(d$config, d$cell), paste(rows$config, rows$cell))]
  d
}

## bias / MCSE: points inside +/- ZCAP, one arrow per row and side for anything beyond
z_panel <- function(d, pch, col, bg, cex, dy = 0) {
  abline(v = c(-2, 2), col = col_rule, lwd = 0.8, lty = 2)
  abline(v = 0, col = col_rule, lwd = 0.8)
  inside <- abs(d$z) <= ZCAP
  points(d$z[inside], d$y[inside] + dy[inside], pch = pch[inside], col = col[inside],
         bg = bg[inside], cex = cex)
  hi <- unique(d$y[d$z >  ZCAP]); lo <- unique(d$y[d$z < -ZCAP])
  if (length(hi)) arrows( ZCAP + 0.7, hi,  ZCAP + 2.7, hi, length = 0.04, lwd = 1)
  if (length(lo)) arrows(-ZCAP - 0.7, lo, -ZCAP - 2.7, lo, length = 0.04, lwd = 1)
}

## coverage: points at or above 0.80; below it, an arrow and the lowest value of that row
cover_panel <- function(d, pch, col, bg, cex, dy = 0) {
  abline(v = c(0.93, 0.97), col = col_rule, lwd = 0.8, lty = 2)
  abline(v = 0.95, col = col_rule, lwd = 0.8)
  ok <- d$cover >= 0.80
  points(d$cover[ok], d$y[ok] + dy[ok], pch = pch[ok], col = col[ok], bg = bg[ok], cex = cex)
  if (any(!ok)) {
    low <- tapply(d$cover[!ok], d$y[!ok], min)
    yy <- as.numeric(names(low))
    arrows(0.826, yy, 0.806, yy, length = 0.04, lwd = 1)
    text(0.835, yy, sprintf("%.3f", low), adj = c(0, 0.5), cex = 0.85)
  }
}

web_fig_g4 <- function(file = "web_fig_g4.eps", height = 6.5) {
  open_dev(file, W, height)
  on.exit(dev.off())
  par(omi = c(0.55, 0, 0, 0))
  layout(matrix(1:4, nrow = 1), widths = c(LEFT + PW + GAP, rep(PW + 2 * GAP, 3)))
  par(cex = 1)
  zlim <- c(-ZCAP - 3, ZCAP + 3)
  psi <- pick("^psi"); tau <- pick("^tau")
  n <- nrow(psi)
  is2 <- tau$coord == "tau2"                         # tau_2 = continue vs. stop
  t_pch <- ifelse(is2, 16, 24); t_col <- ifelse(is2, col_main, col_comp)
  t_bg  <- ifelse(is2, col_main, "white"); t_dy <- ifelse(is2, -0.17, 0.17)

  start_panel(1, zlim, c(-ZCAP, 0, ZCAP), c(-ZCAP, 0, ZCAP), rep(0.5, 3),
              expression(hat(psi)), "bias / MCSE")
  z_panel(psi, rep(1, n), rep(col_main, n), rep(NA, n), 0.75, rep(0, n))

  start_panel(2, c(0.80, 1), c(0.80, 0.90, 1.00), c("0.80", "0.90", "1.00"), c(0, 0.5, 1),
              expression(psi), "coverage")
  cover_panel(psi, rep(1, n), rep(col_main, n), rep(NA, n), 0.75, rep(0, n))

  start_panel(3, zlim, c(-ZCAP, 0, ZCAP), c(-ZCAP, 0, ZCAP), rep(0.5, 3),
              expression(hat(tau) * "(" * italic(M) * ")"), "bias / MCSE")
  z_panel(tau, t_pch, t_col, t_bg, 0.9, t_dy)

  start_panel(4, c(0.80, 1), c(0.80, 0.90, 1.00), c("0.80", "0.90", "1.00"), c(0, 0.5, 1),
              expression(tau * "(" * italic(M) * ")"), "coverage")
  cover_panel(tau, t_pch, t_col, t_bg, 0.9, t_dy)

  legend(grconvertX(W / 2, "inches", "user"), grconvertY(0.03, "inches", "user"),   # centred on the page
         legend = c(expression(psi * " coordinate"),
                    expression(tau[2] * "(" * italic(M) * "): continue vs. stop"),
                    expression(tau[1] * "(" * italic(M) * "): taper vs. stop")),
         pch = c(1, 16, 24), col = c(col_main, col_main, col_comp), pt.bg = c(NA, col_main, "white"),
         horiz = TRUE, bty = "n", xjust = 0.5, yjust = 0, xpd = NA, cex = 0.95)
  invisible(NULL)
}

web_fig_g4()
