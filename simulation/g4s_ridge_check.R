## ===========================================================================
## g4s_ridge_check.R -- diagnostic for the K1-S marginal psi_1/psi_2 flags
## HYPOTHESIS: the negligible ridge (RIDGE_EPS = 1e-4) is not
## negligible along the weakest direction of n M'M under G4-S's doubled
## condition number, producing a small shared-direction shrinkage bias in psi 
## (order 0.005-0.01 at n = 6000), while tau and coverage are untouched.
##
## TEST: for R paired replicates, fit the K1-S
## nuisances ONCE and solve TWICE (at the production ridge 1e-4 and at 1e-8).
## The paired difference is nearly deterministic per dataset, so R = 100 pins
## the mean shift to well under 0.001.
##
##   Rscript g4s_ridge_check.R [R=100]
## ===========================================================================
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R");
stage <- "none"; arg <- "none"
src <- readLines("g4s_cat.R")
cut <- grep('^if \\(stage %in% c\\("calibrate"', src)[1]
eval(parse(text = paste(src[1:(cut - 1)], collapse = "\n")), envir = globalenv())
stopifnot(isTRUE(PAR_G4S$calibrated_g4s))
R <- as.integer(commandArgs(trailingOnly = TRUE)[1]); if (is.na(R)) R <- 100L
n <- 6000L
TR <- readRDS("array_truths_g4s.rds")
D <- matrix(NA_real_, R, 6); E4 <- matrix(NA_real_, R, 6)
for (r in 1:R) {
  d <- gen_obs_g4s(n, seed = 80000 + r); W1 <- rep(1, n)   
  blip <- set_J(BLIP$unstructured, d$J)
  e <- fit_e_g4s(d, W1, "feas", blip); K <- fit_K_cat(d, W1, "correct")
  ice <- qfix_ICE_cat(d, W1, fit_ICE_cat(d, W1, "correct", blip), "correct", blip)
  as_ <- assemble_cat(d, W1, e, K, ice, blip, aug = "assembled", centre = "ICE")
  p4 <- solve_psi_cat(as_, n)                                   
  p8 <- solve_psi_cat(as_, n, Sigma_inv = diag(as_$p) * 1e-8)   
  D[r, ] <- p4 - p8; E4[r, ] <- p4 - TR$psi_star
  if (r %% 20 == 0) cat(sprintf("  rep %d / %d (%s)\n", r, R, format(Sys.time(), "%H:%M")))
}
cat("\n==== RIDGE CHECK, K1-S (paired, same nuisances, two solves) ====\n")
cat("coord |  mean(psi_1e-4 - psi_1e-8)  (SD, MCSE)  | observed array bias\n")
obs <- c(-0.0056, 0.0098, -0.0018, -0.0040, 0.0084, 0.0016)   
for (j in 1:6) cat(sprintf("  psi_%d:  %+0.5f  (%.5f, %.5f)   | %+0.4f\n",
    j, mean(D[, j]), sd(D[, j]), sd(D[, j])/sqrt(R), obs[j]))
cat(sprintf("\nmean bias at ridge 1e-4 over these %d reps (vs psi_star): %s\n", R,
    paste(sprintf("%+.4f", colMeans(E4)), collapse = " ")))
cat("VERDICT: paired shift ~ observed biases => ridge shrinkage under kappa~330,\n",
    "explained and reported; paired shift ~ 0 => ridge exonerated, escalate.\n")
