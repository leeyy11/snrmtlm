## ============================================================================
## recursion_check.R -- checks of the standardization recursion route_c()
## against results that do not come from the recursion.
##   Usage (from simulation/): Rscript recursion_check.R
## Check 1: a hand calculation.
## Check 2: a design in which the structural model holds exactly and the
##          marginal contrast has a closed form. Baseline cells (V, X0) in
##          {-1, 1}^2 with equal probability; P0 = 0.08 + 0.01 V + 0.005 X0;
##          the never-treated curve is R_0(m) = P0 m (m - 1) / 2; the blip is
##          x d(V) + b x (x - 1) / 2 with x = m - k - 1, d(V) = -0.02 + 0.005 V,
##          b = 0.003, that is psi = (-0.1075, 0.0375, 0.025) in the basis
##          s (1, s, V) with s = x / 5. The always-treated survival follows
##          S_{k+1} = (1 - d) S_k - Q_k, Q_{k+1} = Q_k + b S_k, Q_0 = P0, and
##          tau(m) = E{ sum_k S_k * blip(k, m) }.
## The script stops with an error if either check fails.
## ============================================================================
source("obs_pipeline.R")
stopifnot(M == 5L, RB == 3L)

## ---- check 1: hand calculation ---------------------------------------------
got1  <- route_c(matrix(c(0, 0.10, 0.30, 0.60, 1.00), 1), c(-0.15, 0, 0), V0 = 0, W = 1)$tauL0[1, ]
want1 <- c(0, -0.03, -0.0879, -0.171537, -0.27868311)
cat("check 1 (hand calculation)\n  route_c :", sprintf("%.8f", got1), "\n  expected:", sprintf("%.8f", want1), "\n")

## ---- check 2: closed form ---------------------------------------------------
V  <- c(-1, -1, 1, 1); X0 <- c(-1, 1, -1, 1)
P0 <- 0.08 + 0.01 * V + 0.005 * X0
mu0 <- sapply(1:M, function(m) P0 * m * (m - 1) / 2)            # 4 x M
psi <- c(-0.1075, 0.0375, 0.025)
got2 <- route_c(mu0, psi, V0 = V, W = rep(1, 4))$tauhat
closed <- function(m) {
  tot <- 0
  for (i in 1:4) {
    dV <- -0.02 + 0.005 * V[i]; b <- 0.003; S <- 1; Q <- P0[i]
    for (k in 0:(m - 1)) {
      x <- m - k - 1
      tot <- tot + 0.25 * S * (x * dV + b * x * (x - 1) / 2)
      Snew <- (1 - dV) * S - Q; Q <- Q + b * S; S <- Snew
    }
  }
  tot
}
want2 <- sapply(1:M, closed)
cat("check 2 (closed form; tau(5) = -0.159251496875)\n  route_c :", sprintf("%.12f", got2),
    "\n  expected:", sprintf("%.12f", want2), "\n")

ok <- max(abs(got1 - want1)) < 1e-10 && max(abs(got2 - want2)) < 1e-10
if (!ok) stop("recursion_check FAILED")
cat("recursion_check PASSED\n")
