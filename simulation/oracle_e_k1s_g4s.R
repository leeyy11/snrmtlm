## ===========================================================================
## oracle_e_k1s_g4s.R -- the ORACLE-e duplicate of cell K1-S in G4-S: the
## second diagnostic for the two marginal curvature flags, after the oracle-mu duplicate EXCLUDED the
## fitted-ICE centering.
## ===========================================================================
args <- commandArgs(trailingOnly = TRUE)
SCORE_ONLY <- length(args) >= 1 && args[1] == "score"
NREP   <- if (!SCORE_ONLY && length(args) >= 1) as.integer(args[1]) else 500L
OFFSET <- if (length(args) >= 2) as.integer(args[2]) else 0L
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")

src <- readLines("g4s_cat.R")
cutl <- grep('^if \\(stage %in% c\\("calibrate"', src)[1]
stage <- "none"; eval(parse(text = paste(src[1:(cutl - 1)], collapse = "\n")), envir = globalenv())
stopifnot(isTRUE(PAR_G4S$calibrated_g4s), file.exists("array_truths_g4s.rds"))
b0G <- PAR_G4S$b0$G4S; J <- PAR_G4S$J; p <- J * RB

## ---- the TRUE restricted propensity (exact structural zeros) ---------------
e_true_g4s <- function(d) {
  ehat <- vector("list", M)
  for (k in 0:(M - 1)) {
    E <- matrix(0, d$n, J)
    Alag <- if (k > 0) NZ(Aat(d, k - 1)) else rep(2L, d$n)
    act <- which(obsK(d, k) & Alag > 0)
    if (length(act))
      E[act, ] <- mlogit_probs_g4s(Lat(d, k)[act], Alag[act], d$V0[act], b0G, PAR_G4S)
    ehat[[k + 1]] <- E
  }
  list(ehat = ehat, route = "true_e") }

## ---- one replicate: K1-S routes with the true e -----------------------------
analyze_oracle_e <- function(rep, n = 6000) {
  d <- gen_obs_g4s(n, seed = 80000 + rep)             
  W1 <- rep(1, n); blip <- set_J(BLIP$unstructured, d$J)
  e <- e_true_g4s(d)                                  
  K <- fit_K_cat(d, W1, "correct")
  ice <- qfix_ICE_cat(d, W1, fit_ICE_cat(d, W1, "correct", blip), "correct", blip)
  as_ <- assemble_cat(d, W1, e, K, ice, blip, aug = "assembled", centre = "ICE")
  psi <- solve_psi_cat(as_, n)
  rc <- route_c_cat(mu0_of(ice, psi), psi, d$V0, W1, blip)
  c(psi, tau1 = rc$tau[1, M], tau2 = rc$tau[2, M]) }

outfile <- sprintf("oracle_e_k1s_g4s_%03d.rds", OFFSET)
if (!SCORE_ONLY) {
  cat(sprintf(">>> oracle-e duplicate of K1-S | G4S | reps %d..%d | %s on %s | %s\n",
              OFFSET + 1, OFFSET + NREP, CAT_VERSION, PIPE_VERSION, format(Sys.time())))
  res <- matrix(NA_real_, NREP, p + 2)
  for (i in 1:NREP) { res[i, ] <- analyze_oracle_e(OFFSET + i)
    if (i %% 25 == 0) cat(sprintf("  rep %d / %d (%s)\n", i, NREP, format(Sys.time(), "%H:%M"))) }
  colnames(res) <- c(paste0("psi", 1:p), "tau1", "tau2")
  saveRDS(list(reps = OFFSET + 1:NREP, res = res, stamp = Sys.time()), outfile)
  cat(">>> saved", outfile, "\n")
}


fs <- list.files(".", pattern = "^oracle_e_k1s_g4s_\\d+\\.rds$")
if (length(fs)) {
  TR <- readRDS("array_truths_g4s.rds")
  pool <- lapply(fs, readRDS)
  reps <- unlist(lapply(pool, `[[`, "reps")); res <- do.call(rbind, lapply(pool, `[[`, "res"))
  o <- order(reps); reps <- reps[o]; res <- res[o, , drop = FALSE]
  cat(sprintf("\n==== ORACLE-e DUPLICATE OF K1-S, G4S: %d reps pooled ====\n", length(reps)))
  cat("psi-hat vs psi_star (bar = 2*sqrt(MCSE^2 + SE_target^2)):\n")
  for (j in 1:p) { e <- res[, j] - TR$psi_star[j]
    mcse <- sd(res[, j]) / sqrt(nrow(res)); bar <- 2 * sqrt(mcse^2 + TR$psi_se[j]^2)
    cat(sprintf("  psi_%d: bias %+0.4f (bar %.4f)  ESE %.4f  (|bias|/bar = %.2f)\n",
        j, mean(e), bar, sd(res[, j]), abs(mean(e)) / bar)) }
  for (l in 1:2) { e <- res[, paste0("tau", l)] - TR$tau_star[l, M]
    cat(sprintf("  tau_%d(M): bias %+0.4f  ESE %.4f  MCSE %.4f\n",
        l, mean(e), sd(res[, paste0("tau", l)]), sd(res[, paste0("tau", l)])/sqrt(nrow(res)))) }
  fs2 <- list.files("shards_g4s", pattern = "^cell1_task\\d+\\.rds$", full.names = TRUE)
  if (length(fs2)) {
    rows <- do.call(rbind, lapply(lapply(fs2, readRDS), `[[`, "rows"))
    mm <- match(reps, rows$rep); okm <- !is.na(mm)
    if (any(okm)) {
      cat(sprintf("\npaired K1-S (fitted e) minus oracle-e (same seeds; %d reps matched):\n", sum(okm)))
      for (j in 1:p) { dlt <- rows[[paste0("psi", j)]][mm[okm]] - res[okm, j]
        cat(sprintf("  psi_%d: mean %+0.4f  SD %.4f  MCSE %.4f\n",
            j, mean(dlt), sd(dlt), sd(dlt)/sqrt(sum(okm)))) }
      cat("\nVERDICT GUIDE: oracle-e within bars on psi_1/psi_2/psi_5 AND the paired\n",
          "K1-S-minus-oracle-e means carrying the observed offsets (~ -0.006, +0.010, +0.008)\n",
          "=> the residual is the propensity-ESTIMATION term: mechanism named, C.6 updated.\n",
          "Oracle-e ALSO over the bars there => the solve/assembly nonlinearity under\n",
          "kappa ~ 329: record, and the n-scaling replicate is the next prespecified step.\n")
    }
  } else cat("\n(no shards_g4s cell-1 shards found here -- paired section skipped)\n")
}
