## ============================================================================
## gates_cat.R -- launch gates for the categorical layer (run BEFORE any array)
##   Usage: Rscript gates_cat.R reduce | wiring | detect | overlap | all
##   reduce : On a two-level generator (level 1 never assigned,
##            then relabelled 2 to 1) the categorical pipeline with J = 1 must
##            reproduce the BINARY pipeline's psi on
##            the same data. Also checks fit_mlogit against
##            glm.fit at J = 1 and (if nnet is installed) against
##            nnet::multinom at J = 2.
##   wiring : known-target recovery: G4P cell K1 at n = 40k and 160k vs
##            psi_proj_cat (both blocks).
##   detect : K4 and K6 bias detectable at n = 6000 (z >= 5 from an n = 60k fit).
##   overlap: G4R: per-level propensity floor, kappa, singular values at n = 6000.
## Each gate exits nonzero on failure.
## ============================================================================
arg <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(arg)) arg <- "all"
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")
.fail <- function(msg) { cat("\n** GATE FAILED:", msg, "\n"); if (interactive()) invisible(FALSE) else quit(status = 1) }
.pass <- function(msg) { cat("\n** GATE PASSED:", msg, "\n"); invisible(TRUE) }
.ts   <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
do <- function(g) arg == "all" || arg == g

if (do("reduce")) {
  .ts("reduction gate: categorical (J=1) vs binary pipeline on shared data")
  ## two-level data from the categorical generator: force level 1 impossible, relabel 2 to 1
  par2 <- PAR_CAT; par2$b0 <- lapply(par2$b0, function(b) { b[1] <- -50; b })
  d <- gen_obs_cat(3000, "G4P", seed = 70001, par = par2)
  stopifnot(!any(d$Lat$A == 1L, na.rm = TRUE))
  d1 <- collapse_levels(d, from = 2L, into = 2L)          
  stopifnot(d1$J == 1L, all(d1$A %in% c(0L, 1L, NA)))
  W <- rep(1, d$n)
  ## ---- component-level handshake
  blip1 <- set_J(BLIP$unstructured, 1L)
  e_b <- fit_e(d1, W, "correct");            e_c <- fit_e_cat(d1, W, "multinomial", blip1)
  de  <- max(abs(NZ(e_b$ehat) - do.call(cbind, lapply(e_c$ehat, function(x) NZ(x[, 1])))))
  K_b <- fit_K(d1, W, "correct");            K_c <- fit_K_cat(d1, W, "correct")
  dKl <- max(abs(NZ(K_b$lam) - NZ(K_c$lam)))
  i_b <- qfix_ICE(d1, W, fit_ICE(d1, W, "correct"), "correct")
  i_c <- qfix_ICE_cat(d1, W, fit_ICE_cat(d1, W, "correct", blip1), "correct", blip1)
  dGb <- max(sapply(1:M, function(m) max(abs(NZ(i_b[[m]]$Gb) - NZ(i_c[[m]]$Gb)))))
  dFb <- max(sapply(1:M, function(m) max(sapply(1:m, function(u)
           max(abs(NZ(i_b[[m]]$Fb[[u]]) - NZ(i_c[[m]]$Fb[[u]])))))))
  dG1 <- max(sapply(1:M, function(m) max(abs(NZ(i_b[[m]]$G1) - NZ(i_c[[m]]$G1)))))
  dF1 <- max(sapply(1:M, function(m) max(sapply(1:m, function(u)
           max(abs(NZ(i_b[[m]]$F1[[u]]) - NZ(i_c[[m]]$F1[[u]])))))))
  as_b <- assemble(d1, W, e_b, K_b, i_b, aug = "assembled", centre = "ICE")
  as_c <- assemble_cat(d1, W, e_c, K_c, i_c, blip1, aug = "assembled", centre = "ICE")
  dbb <- max(abs(as_b$b - as_c$b)); dMM <- max(abs(as_b$M - as_c$M))
  p_b <- solve_psi(as_b, d1$n); p_c <- solve_psi_cat(as_c, d1$n)
  cat(sprintf("  component diffs: e %.2e | K lam %.2e | ICE Gb %.2e Fb %.2e | q G1 %.2e F1 %.2e | b %.2e M %.2e\n",
              de, dKl, dGb, dFb, dG1, dF1, dbb, dMM))
 
  tryCatch({
    dump_lines <- c("## canonical fit_ICE (deparsed from the loaded obs_pipeline.R)", deparse(fit_ICE),
                    "", "## canonical qfix_ICE", deparse(qfix_ICE),
                    "", "## canonical df_H", deparse(df_H),
                    "", "## canonical stage bases",
                    if (exists("ICE_BASIS")) c("ICE_BASIS <-", deparse(ICE_BASIS)) else character(0),
                    if (exists("BASIS")) c("BASIS <-", deparse(BASIS)) else character(0))
    writeLines(dump_lines, "canonical_ice_dump.txt")
    cat("  (canonical fit_ICE / qfix_ICE / df_H / bases written to canonical_ice_dump.txt)\n")
  }, error = function(e) cat("  (source dump failed:", conditionMessage(e), ")\n"))
  comp <- c(e = de, Klam = dKl, Gb = dGb, Fb = dFb, G1 = dG1, F1 = dF1, b = dbb, M = dMM)
  if (any(comp > 1e-8)) .fail(sprintf("reduction: first divergent component(s): %s -- see canonical_ice_dump.txt for exact alignment",
       paste(names(comp)[comp > 1e-8], collapse = ", ")))

  a_bin <- analyze(d1, W, CELLS[[1]])                     
  a_cat <- analyze_cat(d1, W, CELLS_CAT[[1]])             
  dpsi <- max(abs(a_bin$psi - a_cat$psi)); dtau <- max(abs(a_bin$tau - as.vector(a_cat$tau)))
  cat(sprintf("  psi binary: %s\n  psi cat   : %s\n  solve-path check max|dpsi(components)| = %.2e\n  max|dpsi| = %.2e   max|dtau| = %.2e\n",
              paste(sprintf("%.8f", a_bin$psi), collapse = " "), paste(sprintf("%.8f", a_cat$psi), collapse = " "),
              max(abs(p_b - p_c)), dpsi, dtau))
  if (dpsi > 1e-8 || dtau > 1e-8) .fail("reduction: components agree but analyze paths differ -- suspect route_c/vsmooth wiring or cell spec")
  ## multinomial fitter checks
  df <- df_e_cat(d1, 1); rs <- which(obsK(d1, 1)); y <- d1$A[rs, 2]
  fm <- fit_mlogit(ebasis_cat(1), df[rs, ], y, W[rs], 1); fg <- fit_glm(ebasis_cat(1), df[rs, ], y, W[rs])
  cat(sprintf("  fit_mlogit(J=1) vs glm.fit: max|coef diff| = %.2e\n", max(abs(as.numeric(fm$coef) - fg$coef))))
  if (max(abs(as.numeric(fm$coef) - fg$coef)) > 1e-6) .fail("fit_mlogit at J=1 disagrees with glm.fit")
  if (requireNamespace("nnet", quietly = TRUE)) {
    d2 <- gen_obs_cat(3000, "G4P", seed = 70002); df <- df_e_cat(d2, 1); rs <- which(obsK(d2, 1)); y <- d2$A[rs, 2]
    fm <- fit_mlogit(ebasis_cat(2), df[rs, ], y, W[rs], 2)
    nn <- nnet::multinom(as.formula(paste("factor(y) ~", ebasis_cat(2))), data = cbind(df[rs, ], y = y), trace = FALSE, maxit = 500)
    dd <- max(abs(as.numeric(fm$coef) - as.numeric(t(coef(nn)))))
    cat(sprintf("  fit_mlogit(J=2) vs nnet::multinom: max|coef diff| = %.2e (nnet converges loosely; 1e-3 is fine)\n", dd))
    if (dd > 1e-2) .fail("fit_mlogit at J=2 disagrees with nnet::multinom")
  } else cat("  (nnet not installed: multinom cross-check skipped)\n")
  .pass("reduction gate")
}

if (do("wiring")) {
  stopifnot(isTRUE(PAR_CAT$calibrated))
  .ts("wiring gate: G4P K1 at n = 40k and 160k vs psi_proj_cat (z-scored)")
  ps <- psi_proj_cat("G4P", "unstructured")
  cat(sprintf("  psi_proj (2-seed avg): %s | target seed half-range %.4f\n",
              paste(round(ps, 5), collapse = " "), attr(ps, "seed_half")))
  if (attr(ps, "seed_half") > 0.01)
    cat("  WARNING: target half-range > 0.01 -- raise N or add seeds before trusting the z's\n")
  e40 <- NULL; e160 <- NULL; se160 <- NULL
  for (n in c(40000, 160000)) {
    d <- gen_obs_cat(n, "G4P", seed = 500 + n)
    a <- analyze_cat(d, rep(1, n), CELLS_CAT[[1]])
    cat(sprintf("  n=%d psi: %s\n", n, paste(round(a$psi, 5), collapse = " ")))
    if (n == 40000) e40 <- a$psi - as.numeric(ps)
    else { e160 <- a$psi - as.numeric(ps); se160 <- sqrt(diag(sandwich_fixed_cat(a$as, a$psi, n))) }
  }
  z <- abs(e160) / se160
  cat(sprintf("  err160: %s\n  SE160 : %s\n  z     : %s\n",
              paste(sprintf("%+.4f", e160), collapse = " "),
              paste(sprintf("%.4f", se160), collapse = " "),
              paste(sprintf("%.2f", z), collapse = " ")))
  nr <- sqrt(sum(e160^2)) / sqrt(sum(e40^2))
  cat(sprintf("  max|z| = %.2f (bar 4) | ||err|| ratio 160k/40k = %.2f (bar 0.85) | max|err160| = %.4f (cap 0.08)\n",
              max(z), nr, max(abs(e160))))
  if (max(z) > 4) .fail(sprintf("wiring: max|z| %.2f > 4 at n=160k", max(z)))
  if (nr > 0.85) .fail(sprintf("wiring: error norm not shrinking (ratio %.2f > 0.85)", nr))
  if (max(abs(e160)) > 0.08) .fail(sprintf("wiring: absolute error %.4f above sanity cap 0.08", max(abs(e160))))
  .pass("wiring gate (both blocks, z-scored)")
}

if (do("detect")) {
  stopifnot(isTRUE(PAR_CAT$calibrated))
  .ts("detectability gate: K4 and K6 in G4null -- prespecified MCSE bar (binary gate-2 form)")
  ## Two-part criterion, as in the binary gate 2
  R <- 3L; ncert <- 60000L; NREP <- 500L; nprod <- 6000L
  for (cid in c(4L, 6L)) {
    lab <- CELLS_CAT[[cid]]$label
    P <- matrix(NA_real_, R, 0); S <- NULL
    for (r in seq_len(R)) {
      d <- gen_obs_cat(ncert, "G4null", seed = 700 + 10 * cid + r)
      a <- analyze_cat(d, rep(1, d$n), CELLS_CAT[[cid]])
      if (r == 1) { P <- matrix(NA_real_, R, length(a$psi)); S <- sqrt(diag(sandwich_fixed_cat(a$as, a$psi, d$n))) }
      P[r, ] <- a$psi
    }
    psi_m <- colMeans(P)
    z_cert <- abs(psi_m) / (S / sqrt(R))
    z_arr  <- abs(psi_m) / (S * sqrt(ncert / nprod) / sqrt(NREP))
    cat(sprintf("  %s (%dx n=%dk): mean psi = %s\n      z_cert = %s\n      z_arr  = %s\n", lab, R, ncert / 1000,
                paste(sprintf("%+.4f", psi_m), collapse = " "),
                paste(sprintf("%.1f", z_cert), collapse = " "),
                paste(sprintf("%.0f", z_arr), collapse = " ")))
    if (max(z_cert) < 5) .fail(sprintf("%s bias not distinguishable from noise at n=%d (max z_cert %.1f < 5)", lab, ncert, max(z_cert)))
    if (max(z_arr)  < 5) .fail(sprintf("%s bias below the array bar (max z_arr %.1f < 5 MCSE)", lab, max(z_arr)))
  }
  .pass("detectability gate (both cells, prespecified MCSE bar)")
}

if (do("overlap")) {
  stopifnot(isTRUE(PAR_CAT$calibrated))
  .ts("overlap gate: G4R vs G4P at n = 6000 (K1 spec)")
  for (cfg in c("G4P", "G4R")) { d <- gen_obs_cat(6000, cfg, seed = 70001); a <- analyze_cat(d, rep(1, d$n), CELLS_CAT[[1]])
    cat(sprintf("  %s: realized freq %s | min e by level (over k) %s | sv %s | kappa %.1f\n", cfg,
        paste(sprintf("%.3f", realized_cat(d)[1:3]), collapse = "/"),
        paste(sprintf("%.4f", apply(a$overlap$min, 1, min)), collapse = "/"),
        paste(sprintf("%.2e", a$sv), collapse = " "), max(a$sv) / min(a$sv))) }
  .pass("overlap gate (report-only; the K8 bars are scored in the array)")
}
