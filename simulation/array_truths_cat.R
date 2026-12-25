## ============================================================================
## array_truths_cat.R -- compute and cache the G4 scoring targets.
##   Usage: Rscript array_truths_cat.R <config>     (G4null | G4P | G4N | G4R)
##   Needs par_cat.rds (calibrated; run calibrate_cat.R first).
##   Writes array_truths_cat_<config>.rds with
##     tau_gform  : J x M g-formula truths (constant-level regimes vs never-treat)
##     tau_gform_diff : top level vs level 1
##     S          : list by level of oracle S^{bar l}_k(v) (rows v = -1,0,1; cols k)
##     psi_star   : list(unstructured = R^{J*RB}, dose = R^{RB}); 0 in G4null
##     tau_star   : list(unstructured = J x M, dose = J x M); 0 in G4null
##     rep_err    : |tau_proj - tau_gform| per blip model (the representation error)
##     tau_gform_sd : two-seed difference of tau_gform (|.|/2 = its MC error)
##     merged     : (G4R only) the K8c scoring block -- the
##                  STOCHASTIC merged regime's g-formula truth, the collapsed
##                  J=1 projection root psi_star with its seed SE, tau_star,
##                  and the merged representation error
## ============================================================================
config <- commandArgs(trailingOnly = TRUE)[1]; stopifnot(config %in% c("G4null", "G4P", "G4N", "G4R"))
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")
stopifnot(isTRUE(PAR_CAT$calibrated))
J <- PAR_CAT$J
PSI_N     <- as.numeric(Sys.getenv("PSI_N", "2e6"))
PSI_SEEDS <- 44 + seq_len(as.integer(Sys.getenv("PSI_SEEDS", "6"))) - 1
cat(sprintf(">>> G4 truths | %s | M=%d RB=%d J=%d | %s | psi_proj at N=%.0e x %d seeds | %s\n",
            config, M, RB, J, CAT_VERSION, PSI_N, length(PSI_SEEDS), format(Sys.time())))
tg <- truth_gform_cat(config)
cat(">>> tau_gform (rows = levels):\n"); print(round(tg$tau, 5)); cat("two-seed diff:\n"); print(round(tg$seed_diff, 5))
S <- lapply(1:J, function(l) S_true_cat(config, l))
for (l in 1:J) { cat(sprintf(">>> S level %d (rows v=-1,0,1; cols k=0..M-1):\n", l)); print(round(S[[l]], 4)) }
if (config == "G4null") {
  psi_star <- list(unstructured = rep(0, J * RB), dose = rep(0, RB))
  tau_star <- list(unstructured = matrix(0, J, M), dose = matrix(0, J, M))
  rep_err  <- list(unstructured = abs(tg$tau), dose = abs(tg$tau))
  psi_se   <- list(unstructured = rep(0, J * RB), dose = rep(0, RB))          # exact null target
} else {
  Neval <- 2e5; d_eval <- gen_obs_cat(Neval, config, seed = 66)
  d_eval$L <- d_eval$Lat$L; d_eval$A <- d_eval$Lat$A; d_eval$T <- d_eval$Lat$T; d_eval$C <- rep(Inf, Neval)
  psi_star <- list(); tau_star <- list(); rep_err <- list(); psi_se <- list()
  for (bn in c("unstructured", "dose")) {
    pp <- psi_proj_cat(config, bn, N = PSI_N, seeds = PSI_SEEDS)
    psi_se[[bn]] <- as.numeric(attr(pp, "seed_se"))
    cat(sprintf(">>> psi_proj (%s)  [%d-seed avg; half-range %.5f; SE of mean per coordinate: %s]:\n", bn,
                length(PSI_SEEDS), attr(pp, "seed_half"), paste(sprintf("%.5f", psi_se[[bn]]), collapse = " ")))
    psi_star[[bn]] <- as.numeric(pp); print(round(psi_star[[bn]], 5))
    tau_star[[bn]] <- tau_proj_cat(psi_star[[bn]], d_eval, rep(1, Neval), config, bn)
    rep_err[[bn]]  <- abs(tau_star[[bn]] - tg$tau)
    cat(sprintf(">>> tau_proj (%s):\n", bn)); print(round(tau_star[[bn]], 5))
    cat(sprintf(">>> representation error |tau_proj - tau_gform| (%s):\n", bn)); print(round(rep_err[[bn]], 5))
  }
}
merged <- NULL
if (config == "G4R") {
  cat(">>> merged (K8c) targets: STOCHASTIC merged regime, levels {1,2} (Web Appendix C.4)\n")
  tgm <- truth_gform_merged_cat(config)
  cat(">>> tau_gform (merged):\n"); print(round(tgm$tau, 5))
  cat("two-seed diff:\n"); print(round(tgm$seed_diff, 5))
  ppm <- psi_proj_cat(config, "merged", N = PSI_N, seeds = PSI_SEEDS)
  psi_se_m <- as.numeric(attr(ppm, "seed_se"))
  cat(sprintf(">>> psi_proj (merged, J=1)  [%d-seed avg; half-range %.5f; SE per coordinate: %s]:\n",
              length(PSI_SEEDS), attr(ppm, "seed_half"), paste(sprintf("%.5f", psi_se_m), collapse = " ")))
  print(round(as.numeric(ppm), 5))
  d_eval_m <- d_eval; d_eval_m$J <- 1L
  tau_star_m <- tau_proj_cat(as.numeric(ppm), d_eval_m, rep(1, Neval), config, "unstructured")
  rep_err_m <- abs(tau_star_m - tgm$tau)
  cat(">>> tau_proj (merged):\n"); print(round(tau_star_m, 5))
  cat(">>> representation error |tau_proj - tau_gform| (merged):\n"); print(round(rep_err_m, 5))
  merged <- list(tau_gform = tgm$tau, seed_diff = tgm$seed_diff, mcse = tgm$mcse,
                 psi_star = as.numeric(ppm), psi_se = psi_se_m,
                 tau_star = tau_star_m, rep_err = rep_err_m)
}
saveRDS(list(config = config, J = J, tau_gform = tg$tau, tau_gform_diff = tg$tau_diff,
             tau_gform_sd = tg$seed_diff, S = S, merged = merged,
             psi_star = psi_star, tau_star = tau_star, rep_err = rep_err, psi_se = psi_se,
             psi_N = PSI_N, psi_seeds = PSI_SEEDS,
             par = PAR_CAT, CAT_VERSION = CAT_VERSION, pipe = PIPE_VERSION, stamp = Sys.time()),
        sprintf("array_truths_cat_%s.rds", config))
cat(sprintf(">>> saved array_truths_cat_%s.rds\n", config))
