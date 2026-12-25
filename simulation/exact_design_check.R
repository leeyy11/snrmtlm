## ============================================================================
## exact_design_check.R -- the whole estimator on a design in which the
## structural model holds exactly with nonzero parameters and both the blip
## parameters and the marginal contrast are known in closed form.
##   Usage (from simulation/): Rscript exact_design_check.R [n] [replicates]
##   Defaults: n = 100000, 40 replicates.
##
## Design (M = 5). V and X_0, ..., X_4 are independent signs (+1 / -1 with
## probability 1/2). P_0 = 0.08 + 0.01 V + 0.005 X_0, d(V) = -0.02 + 0.005 V,
## b = 0.003. At decision k: treatment with log odds
## -0.4 + 8 (P_k - 0.08) + 0.5 A_{k-1} + 0.3 V (A_{-1} = 0); failure in
## (k, k+1] with probability P_k + d(V) A_k; among survivors, dropout with log
## odds -2.1 - 0.8 A_k + 7 (P_k - 0.08); for survivors,
## P_{k+1} = (P_k + b A_k) / (1 - P_k - d(V) A_k) + 0.005 X_{k+1}.
## The covariate recorded at decision k is L_k = P_k and V_0 = V.
##
## Truth. With x = m - k - 1 the blip is x d(V) + b x (x - 1) / 2, so in the
## basis s (1, s, V_0), s = x / 5, psi = (-0.1075, 0.0375, 0.025). The
## always-treated versus never-treated contrast is
## tau(m) = E{ sum_{k < m} S_k blip(k, m) }, with S_{k+1} = (1 - d) S_k - Q_k,
## Q_{k+1} = Q_k + b S_k, S_0 = 1, Q_0 = 0.08 + 0.01 V; tau(5) = -0.159251496875.
##
## The treatment and censoring models fitted by the estimator are correctly
## specified for this design. The regressions of the centering recursion are
## approximations (the failure probability has a V x A term that their basis
## does not contain).
##
## The script prints the mean of the estimates over the replicates, the bias,
## its Monte Carlo standard error (MCSE) and z = bias / MCSE, and FAILS if any
## |z| exceeds 3.5.
## ============================================================================
source("obs_pipeline.R")
stopifnot(M == 5L, RB == 3L)
args <- commandArgs(trailingOnly = TRUE)
n    <- if (length(args) >= 1) as.integer(args[1]) else 100000L
R    <- if (length(args) >= 2) as.integer(args[2]) else 40L

PSI_TRUE <- c(-0.1075, 0.0375, 0.025)
TAU_TRUE <- sapply(1:M, function(m) {
  tot <- 0
  for (V in c(-1, 1)) {
    dV <- -0.02 + 0.005 * V; b <- 0.003; S <- 1; Q <- 0.08 + 0.01 * V
    for (k in 0:(m - 1)) {
      x <- m - k - 1
      tot <- tot + 0.5 * S * (x * dV + b * x * (x - 1) / 2)
      Snew <- (1 - dV) * S - Q; Q <- Q + b * S; S <- Snew
    }
  }
  tot
})

gen_exact <- function(n, seed) {
  set.seed(seed)
  V0 <- sample(c(-1, 1), n, replace = TRUE)
  X  <- matrix(sample(c(-1, 1), n * M, replace = TRUE), n, M)
  dV <- -0.02 + 0.005 * V0; b <- 0.003
  L <- matrix(NA_real_, n, M); A <- matrix(NA_integer_, n, M)
  Tlat <- rep(Inf, n); Clat <- rep(Inf, n)
  alive <- rep(TRUE, n); followed <- rep(TRUE, n)
  P <- 0.08 + 0.01 * V0 + 0.005 * X[, 1]
  for (u in 1:M) {
    idx <- which(alive); ni <- length(idx)
    L[idx, u] <- P[idx]
    Alag <- if (u > 1) A[idx, u - 1] else 0L
    A[idx, u] <- rbinom(ni, 1, expit(-0.4 + 8 * (P[idx] - 0.08) + 0.5 * Alag + 0.3 * V0[idx]))
    pf   <- P[idx] + dV[idx] * A[idx, u]
    fail <- rbinom(ni, 1, pf) == 1
    drop <- rbinom(ni, 1, expit(-2.1 - 0.8 * A[idx, u] + 7 * (P[idx] - 0.08))) == 1
    Tlat[idx[fail]] <- u; alive[idx[fail]] <- FALSE
    newdrop <- idx[drop & !fail & followed[idx]]
    Clat[newdrop] <- u - 1; followed[newdrop] <- FALSE
    if (u < M) P[idx] <- (P[idx] + b * A[idx, u]) / (1 - pf) + 0.005 * X[idx, u + 1]
  }
  Lobs <- L; Aobs <- A
  for (i in which(is.finite(Clat))) if (Clat[i] + 1 < M) {
    Lobs[i, (Clat[i] + 2):M] <- NA; Aobs[i, (Clat[i] + 2):M] <- NA }
  Tobs <- ifelse(is.finite(Clat) & Tlat > Clat + 1, Inf, Tlat)
  list(n = n, V0 = V0, L = Lobs, A = Aobs, T = Tobs, C = Clat,
       Lat = list(L = L, A = A, T = Tlat), layer = "exact")
}

## the steps of analyze() for the all-correct cell, without the V0 smoother
fit_one <- function(d) {
  W <- rep(1, d$n)
  e <- fit_e(d, W, "correct"); K <- fit_K(d, W, "correct")
  ice <- qfix_ICE(d, W, fit_ICE(d, W, "correct"), "correct")
  as  <- assemble(d, W, e, K, ice, aug = "assembled", centre = "ICE")
  psi <- solve_psi(as, d$n)
  c(psi, route_c(mu0_of(ice, psi), psi, d$V0, W)$tauhat)
}

cat(sprintf(">>> exact design | pipeline %s | n = %d | %d replicates | %s\n",
            PIPE_VERSION, n, R, format(Sys.time())))
est <- matrix(NA_real_, R, RB + M)
for (r in 1:R) {
  d <- gen_exact(n, seed = 91000 + r)
  if (r == 1) cat(sprintf("    first replicate: failures %.3f, dropout %.3f, treated share %.3f\n",
                          mean(is.finite(d$T)), mean(is.finite(d$C)), mean(d$A, na.rm = TRUE)))
  est[r, ] <- fit_one(d)
  cat(sprintf("    replicate %d of %d done (%s)\n", r, R, format(Sys.time(), "%H:%M:%S")))
}
truth <- c(PSI_TRUE, TAU_TRUE)
lab   <- c(paste0("psi_", 1:RB), paste0("tau(", 1:M, ")"))
mn <- colMeans(est); se <- apply(est, 2, sd) / sqrt(R); bias <- mn - truth
z  <- ifelse(se > 0, bias / se, 0)
cat(sprintf("\n%-8s %12s %12s %12s %10s %7s\n", "", "truth", "mean", "bias", "MCSE", "z"))
for (j in seq_along(lab))
  cat(sprintf("%-8s %12.6f %12.6f %+12.6f %10.6f %7.2f\n", lab[j], truth[j], mn[j], bias[j], se[j], z[j]))
if (any(abs(z) > 3.5)) stop("exact_design_check FAILED: a bias exceeds 3.5 MCSE")
cat("\nexact_design_check PASSED (every bias within 3.5 MCSE)\n")
