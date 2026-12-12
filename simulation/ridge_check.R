## ============================================================================
## ridge_check.R -- DIAGNOSTIC 
## This check motivated replacing the ridge Sigma_psi = 100 I by the
## negligible Sigma_psi^-1 = RIDGE_EPS I and it now quantifies RIDGE_EPS.
##
##   solve_psi():  psi_ridge = (n M'M + Sigma^-1)^-1 n M' b,   Sigma^-1 = RIDGE_EPS I
##   no ridge:     psi_ols   = M^-1 b                     (= the psi_proj convention)
##   first order:  psi_ridge - psi_ols  ~  -(1/n) (M'M)^-1 Sigma^-1 psi_ols
##
## The check re-solves the SAME assembled (M, b) of the production point
## estimate (same seeds 70000+rep, same n, same cell) with and without the
## ridge, so the difference is the ridge effect. 
##   Usage:  Rscript ridge_check.R <layer> [cell=1] [nrep=20] [n=6000]
##   Expected under the hypothesis (former ridge 100 I): G3 mean(psi_ridge - psi_ols) ~ (+0.005,
##   -0.006, small) with the first-order formula agreeing; G2 ~ (0, 0, 0).
## ============================================================================
args  <- commandArgs(trailingOnly = TRUE)
layer <- args[1]; stopifnot(layer %in% c("G2", "G3"))
cellid <- if (length(args) >= 2) as.integer(args[2]) else 1L
nrep   <- if (length(args) >= 3) as.integer(args[3]) else 20L
n      <- if (length(args) >= 4) as.integer(args[4]) else 6000L
source("obs_pipeline.R"); source("truths.R")
stopifnot(PIPE_VERSION == "2026-10-08")
cell <- CELLS[[cellid]]
cat(sprintf(">>> RIDGE CHECK | %s | cell %d (e=%s mu=%s K=%s aug=%s) | %d reps | n=%d | PIPE %s | %s\n",
            layer, cellid, cell$e, cell$mu, cell$K, cell$aug, nrep, n, PIPE_VERSION, format(Sys.time())))
cat(sprintf("    Sigma^-1 in production solve_psi(): diag(RB) * RIDGE_EPS, RIDGE_EPS = %.0e (formerly 0.01)\n\n", RIDGE_EPS))

Sinv <- diag(RB) * RIDGE_EPS; Zero <- matrix(0, RB, RB)
out <- matrix(NA_real_, nrep, 3 * RB + 1); t0 <- Sys.time()
for (r in seq_len(nrep)) {
  d  <- gen_obs(n, layer, seed = 70000 + r)                 # production replicate r
  pt <- analyze(d, rep(1, n), cell)                          # production point estimate (ridge inside)
  as <- pt$as
  p_ridge <- solve_psi(as, n)                                # = pt$psi
  stopifnot(max(abs(p_ridge - pt$psi)) < 1e-12)
  p_ols   <- solve_psi(as, n, Sigma_inv = Zero)              # same (M, b), no ridge
  fo      <- as.numeric(-solve(n * crossprod(as$M), Sinv %*% p_ols))   # first-order prediction
  out[r, ] <- c(p_ridge, p_ols, fo, min(svd(as$M)$d) / max(svd(as$M)$d))
  cat(sprintf("  rep %2d  ridge-ols = (%s)   first-order = (%s)   [%.1f min]\n", r,
              paste(sprintf("%+.5f", p_ridge - p_ols), collapse = ", "),
              paste(sprintf("%+.5f", fo), collapse = ", "),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  flush.console()
}
colnames(out) <- c(paste0("ridge", 1:RB), paste0("ols", 1:RB), paste0("fo", 1:RB), "sv_ratio")
dif <- out[, 1:RB] - out[, RB + 1:RB]

cat("\n================ RIDGE EFFECT (mean over reps, SE in brackets) ================\n")
cat(sprintf("%-28s %12s %12s %12s\n", "", "psi1", "psi2", "psi3"))
line <- function(lab, x) cat(sprintf("%-28s %12s %12s %12s\n", lab,
  sprintf("%+.5f", x[1]), sprintf("%+.5f", x[2]), sprintf("%+.5f", x[3])))
line("mean psi (ridge, production)", colMeans(out[, 1:RB]))
line("mean psi (no ridge)",          colMeans(out[, RB + 1:RB]))
line("ridge - no ridge",             colMeans(dif))
line("  SE of that mean",            apply(dif, 2, sd) / sqrt(nrep))
line("first-order formula",          colMeans(out[, 2*RB + 1:RB]))
cat(sprintf("sv_ratio of M (min/max), mean: %.4f\n", mean(out[, "sv_ratio"])))

## --- compare with the observed array offset ---
rf <- sprintf("array_replevel_%s.rds", layer); tf <- sprintf("array_truths_precise_%s.rds", layer)
if (file.exists(rf) && file.exists(tf)) {
  rows <- readRDS(rf); TR <- readRDS(tf)
  ok <- rows[rows$cell == cellid & rows$fail == 0, ]
  obs <- sapply(1:RB, function(j) mean(ok[[paste0("psi", j)]]) - TR$psi_star[j])
  mcse <- sapply(1:RB, function(j) sd(ok[[paste0("psi", j)]]) / sqrt(nrow(ok)))
  cat(sprintf("\n================ VS OBSERVED ARRAY BIAS (cell %d, %d reps) ================\n", cellid, nrow(ok)))
  line("observed bias vs psi_star",  obs)
  line("  MCSE",                     mcse)
  line("ridge effect (above)",       colMeans(dif))
  line("bias after removing ridge",  obs - colMeans(dif))
  line("  in MCSE units",            (obs - colMeans(dif)) / mcse)
  cat("\nREADING: if 'bias after removing ridge' is within 2 MCSE of zero on every\n",
      "component, the ridge is the mechanism of the surviving offset. If it is not,\n",
      "the ridge explains only the printed share and another mechanism remains.\n")
} else {
  cat(sprintf("\n(%s / %s not found -- skipping the comparison with the array bias;\n", rf, tf),
      " run from the folder holding the scored tables to get it.)\n")
}
saveRDS(list(layer = layer, cell = cellid, n = n, nrep = nrep, out = out, dif = dif,
             pipe = PIPE_VERSION, stamp = Sys.time()), sprintf("ridge_check_%s_cell%d.rds", layer, cellid))
cat(sprintf("\n>>> saved ridge_check_%s_cell%d.rds | %s\n", layer, cellid, format(Sys.time())))
