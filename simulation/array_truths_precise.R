## ============================================================================
## array_truths_precise.R -- precise scoring targets for the binary layers:
## the target's Monte Carlo error is made negligible instead of widening the
## scoring bar.
##
##   Usage: Rscript array_truths_precise.R <layer> [R_psi] [R_tau]
##     psi*_proj : average of R_psi INDEPENDENT reference-cohort solves
##                 (N = 4e5 each; defaults R_psi = 25 => effective 1e7 rows),
##                 with the standard error of the mean reported per component.
##                 REQUIREMENT (Web Appendix C): SE(psi_2) < 0.001.
##     tau*_proj : tau_proj averaged over R_tau independent evaluation cohorts
##                 (N = 2e5 each; default R_tau = 10), SE reported.
##     S1, tau_gform: from truths.R (independent of the psi machinery).
##
##   Writes array_truths_precise_<layer>.rds with n_ref, R, and the SEs
##   Runtime: roughly R_psi x (one psi_proj solve).
## ============================================================================
args  <- commandArgs(trailingOnly = TRUE)
layer <- args[1]; stopifnot(layer %in% c("G2", "G3"))
R_psi <- if (length(args) >= 2) as.integer(args[2]) else 25L
R_tau <- if (length(args) >= 3) as.integer(args[3]) else 10L
source("obs_pipeline.R"); source("truths.R")
stopifnot(PIPE_VERSION == "2026-12-21")
cat(sprintf(">>> PRECISE truths | %s | R_psi=%d x N=4e5, R_tau=%d x N=2e5 | PIPE %s | %s\n",
            layer, R_psi, R_tau, PIPE_VERSION, format(Sys.time())))
tg <- truth_gform(layer); cat(">>> tau_gform:\n"); print(tg)
S1 <- S1_true(layer); stopifnot(is.matrix(S1), ncol(S1) == M)

if (layer == "G2") {
  psi_star <- rep(0, RB); psi_se <- rep(0, RB)
  tau_star <- rep(0, M);  tau_se <- rep(0, M)
  n_ref_psi <- Inf; n_ref_tau <- Inf
} else {
  P <- matrix(NA_real_, R_psi, RB)
  for (r in seq_len(R_psi)) {
    P[r, ] <- psi_proj("G3", N = 4e5, seed = 44000 + r)
    cat(sprintf("  psi cohort %2d/%d: (%s)  [%s]\n", r, R_psi,
                paste(sprintf("%.5f", P[r, ]), collapse = ", "), format(Sys.time(), "%H:%M:%S")))
  }
  psi_star <- colMeans(P); psi_se <- apply(P, 2, sd) / sqrt(R_psi)
  cat(sprintf(">>> psi*_proj = (%s)\n>>> SE(mean)  = (%s)\n",
              paste(sprintf("%.5f", psi_star), collapse = ", "),
              paste(sprintf("%.5f", psi_se), collapse = ", ")))
  if (psi_se[2] >= 0.001)
    cat(sprintf("WARNING: SE(psi_2) = %.5f >= 0.001 -- rerun with a larger R_psi (e.g. %d)\n",
                psi_se[2], ceiling(R_psi * (psi_se[2]/0.001)^2)))
  TT <- matrix(NA_real_, R_tau, M)
  for (r in seq_len(R_tau)) {
    Nev <- 2e5
    d_ev <- gen_obs(Nev, "G3", seed = 66000 + r)
    d_ev$L <- d_ev$Lat$L; d_ev$A <- d_ev$Lat$A; d_ev$T <- d_ev$Lat$T; d_ev$C <- rep(Inf, Nev)
    TT[r, ] <- tau_proj(psi_star, d_ev, rep(1, Nev))
    cat(sprintf("  tau cohort %2d/%d: tau(M) = %.5f\n", r, R_tau, TT[r, M]))
  }
  tau_star <- colMeans(TT); tau_se <- apply(TT, 2, sd) / sqrt(R_tau)
  cat(sprintf(">>> tau*_proj(M) = %.5f  (SE %.5f)\n", tau_star[M], tau_se[M]))
  n_ref_psi <- R_psi * 4e5; n_ref_tau <- R_tau * 2e5
}
saveRDS(list(layer = layer, tau_gform = tg, S1 = S1,
             psi_star = psi_star, psi_se = psi_se,
             tau_star = tau_star, tau_se = tau_se,
             n_ref_psi = n_ref_psi, n_ref_tau = n_ref_tau,
             R_psi = R_psi, R_tau = R_tau, pipe = PIPE_VERSION, stamp = Sys.time()),
        sprintf("array_truths_precise_%s.rds", layer))
cat(sprintf(">>> saved array_truths_precise_%s.rds (record n_ref and SEs in Web Appendix C)\n", layer))
