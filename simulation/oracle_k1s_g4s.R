## ===========================================================================
## oracle_k1s_g4s.R -- the oracle-mu duplicate of cell K1-S in G4-S: the
## decisive adjudication of K1-S's two marginal curvature coordinates
## (psi_2 +0.0071, psi_5 +0.0064 at 1.05-1.08x their bars.
##
## ORACLE UNDER G4-S (vs the G4-null duplicate): treatment now enters both
## the covariate process (phi = (0.2, 0.4)) and the hazard (betaA), and the
## transition law is restricted (entry = continue, stop absorbing).
## Centering slots (Gb, Fb) are replaced by the oracle, and the augmentation
## slots (G1, F1) stay fitted, as in the binary G2/G3 and the K2-G4null
## duplicates.
## ===========================================================================
args <- commandArgs(trailingOnly = TRUE)
SCORE_ONLY <- length(args) >= 1 && args[1] == "score"
NREP   <- if (!SCORE_ONLY && length(args) >= 1) as.integer(args[1]) else 500L
NSIM   <- if (length(args) >= 2) as.integer(args[2]) else 300L
OFFSET <- if (length(args) >= 3) as.integer(args[3]) else 0L
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")

src <- readLines("g4s_cat.R")
cutl <- grep('^if \\(stage %in% c\\("calibrate"', src)[1]
stage <- "none"; eval(parse(text = paste(src[1:(cutl - 1)], collapse = "\n")), envir = globalenv())
stopifnot(isTRUE(PAR_G4S$calibrated_g4s), file.exists("array_truths_g4s.rds"))
cf <- LAYER_CAT$G4S; b0G <- PAR_G4S$b0$G4S; aYG <- PAR_G4S$alpha_Y$G4S
J <- PAR_G4S$J; p <- J * RB

## ---- oracle centering under G4-S: overwrite Gb[, k+1], Fb[[k+1]] -----------
patch_oracle_g4s <- function(ice, d, nsim, seed) {
  set.seed(seed); n <- d$n
  for (k in 0:(M - 1)) {
    okv <- obsK(d, k); ids <- which(okv); nid <- length(ids); if (!nid) next
    L <- d$L[ids, 1:(k + 1), drop = FALSE]; V0 <- d$V0[ids]
    ## (i) Gaussian W-posterior with the observed phi offsets removed
    num <- 2 * (L[, 1] - 0.6 * V0)
    if (k >= 1) for (j in 1:k) {
      Aprev <- NZ(d$A[ids, j])                      
      num <- num + 1.2 * (L[, j + 1] - 0.5 * L[, j] - lvl_of(Aprev, cf$phi))
    }
    prec <- 2 + 0.36 * k; muW <- num / prec; sdW <- sqrt(1 / prec)
    N <- nid * nsim
    Wd  <- rnorm(N, rep(muW, each = nsim), sdW)
    V0r <- rep(V0, each = nsim)
    Lcur <- rep(L[, k + 1], each = nsim)            
    Alag <- rep(if (k > 0) NZ(d$A[ids, k]) else rep(2L, nid), each = nsim) 
    alive <- rep(TRUE, N); Tsim <- rep(Inf, N)
    Asim <- matrix(0L, N, M - k)                    
    ## (ii) forward simulation under the restricted law, censoring off
    for (u in (k + 1):M) {
      if (u > k + 1)
        Lcur <- 0.5 * Lcur + lvl_of(Alag, cf$phi) + 0.3 * Wd + rnorm(N, 0, 0.5)
      Au <- draw_level(mlogit_probs_g4s(Lcur, Alag, V0r, b0G, PAR_G4S))
      Au[!alive] <- 0L
      Asim[, u - k] <- Au
      lam <- expit(aYG + 0.6 * Lcur - (1 + 0.3 * V0r) * lvl_of(Au, cf$betaA))
      fail <- alive & (runif(N) < lam)
      Tsim[fail] <- u; alive <- alive & !fail
      Alag <- Au
    }
    for (m in (k + 1):M) {
      cm <- m - pmin(Tsim, m)
      ice[[m]]$Gb[ids, k + 1] <- colMeans(matrix(cm, nsim, nid))
      Cm <- matrix(0, N, p)
      for (j in k:(m - 1)) {
        atr <- Tsim > j
        Bj <- Bfun(j, m, V0r)
        Aj <- Asim[, j - k + 1]
        for (l in 1:J) { w <- as.numeric(Aj == l & atr)
          Cm[, (l - 1) * RB + 1:RB] <- Cm[, (l - 1) * RB + 1:RB] + w * Bj }
      }
      Fb <- ice[[m]]$Fb[[k + 1]]
      for (r in 1:p) Fb[ids, r] <- colMeans(matrix(Cm[, r], nsim, nid))
      ice[[m]]$Fb[[k + 1]] <- Fb
    }
  }
  ice }

## ---- one replicate: K1-S routes, oracle centering ---------------------------
analyze_oracle_k1s <- function(rep, n = 6000, nsim = NSIM) {
  d <- gen_obs_g4s(n, seed = 80000 + rep)           
  W1 <- rep(1, n); blip <- set_J(BLIP$unstructured, d$J)
  e <- fit_e_g4s(d, W1, "feas", blip)                
  K <- fit_K_cat(d, W1, "correct")
  ice <- qfix_ICE_cat(d, W1, fit_ICE_cat(d, W1, "correct", blip), "correct", blip)
  ice <- patch_oracle_g4s(ice, d, nsim, seed = 91000 + rep)
  as_ <- assemble_cat(d, W1, e, K, ice, blip, aug = "assembled", centre = "ICE")
  psi <- solve_psi_cat(as_, n)
  rc <- route_c_cat(mu0_of(ice, psi), psi, d$V0, W1, blip)
  c(psi, tau1 = rc$tau[1, M], tau2 = rc$tau[2, M]) }

outfile <- sprintf("oracle_k1s_g4s_%03d.rds", OFFSET)
if (!SCORE_ONLY) {
  cat(sprintf(">>> oracle-mu duplicate of K1-S | G4S | reps %d..%d | nsim=%d | %s on %s | %s\n",
              OFFSET + 1, OFFSET + NREP, NSIM, CAT_VERSION, PIPE_VERSION, format(Sys.time())))
  res <- matrix(NA_real_, NREP, p + 2)
  for (i in 1:NREP) { res[i, ] <- analyze_oracle_k1s(OFFSET + i)
    if (i %% 25 == 0) cat(sprintf("  rep %d / %d (%s)\n", i, NREP, format(Sys.time(), "%H:%M"))) }
  colnames(res) <- c(paste0("psi", 1:p), "tau1", "tau2")
  saveRDS(list(reps = OFFSET + 1:NREP, res = res, nsim = NSIM, stamp = Sys.time()), outfile)
  cat(">>> saved", outfile, "\n")
}


fs <- list.files(".", pattern = "^oracle_k1s_g4s_\\d+\\.rds$")
if (length(fs)) {
  TR <- readRDS("array_truths_g4s.rds")
  pool <- lapply(fs, readRDS)
  reps <- unlist(lapply(pool, `[[`, "reps")); res <- do.call(rbind, lapply(pool, `[[`, "res"))
  o <- order(reps); reps <- reps[o]; res <- res[o, , drop = FALSE]
  cat(sprintf("\n==== ORACLE-MU DUPLICATE OF K1-S, G4S: %d reps pooled ====\n", length(reps)))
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
      cat(sprintf("\npaired K1-S (fitted ICE) minus oracle (same seeds; %d reps matched):\n", sum(okm)))
      for (j in 1:p) { dlt <- rows[[paste0("psi", j)]][mm[okm]] - res[okm, j]
        cat(sprintf("  psi_%d: mean %+0.4f  SD %.4f  MCSE %.4f\n",
            j, mean(dlt), sd(dlt), sd(dlt)/sqrt(sum(okm)))) }
      cat("\nVERDICT GUIDE: oracle biases within bars on psi_2/psi_5 AND the paired\n",
          "K1-S-minus-oracle means carrying the observed offsets (~ +0.007, +0.006)\n",
          "=> the offset lives in the fitted-ICE centering interaction: attribution\n",
          "PROVEN; record in C.6 and upgrade the 'attribution' wording.\n",
          "Oracle ALSO over the bar on the same coordinates => not the centering:\n",
          "escalate (propensity-estimation or assembly under the restricted law).\n")
    }
  } else cat("\n(no shards_g4s cell-1 shards found here -- paired section skipped)\n")
}
