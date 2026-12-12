## ===========================================================================
## oracle_k2_null_cat.R -- the prespecified oracle-mu duplicate of cell K2
## in G4-null, triggered by a 3.0-MCSE psi_1 excursion in the production array
##
##   Rscript oracle_k2_null_cat.R [NREP] [NSIM] [OFFSET]   (defaults 500 300 0)
##   sbatch --partition=<partition> --time=12:00:00 --mem-per-cpu=8G -o ok2-%j.out \
##     --wrap="apptainer exec <R 4.5.1 image> Rscript oracle_k2_null_cat.R 500 300"
##
## DESIGN.  Same data seeds as the array, so the comparison with
## the stored K2 estimates is PAIRED.  Cell = K2's exact routes with the main centering replaced by the oracle.
## The simulation noise in the oracle is independent of A_k given H_k and
## enters the moment linearly, so it costs variance, never bias.
## ===========================================================================
args <- commandArgs(trailingOnly = TRUE)
SCORE_ONLY <- length(args) >= 1 && args[1] == "score"
NREP   <- if (!SCORE_ONLY && length(args) >= 1) as.integer(args[1]) else 500L
NSIM   <- if (length(args) >= 2) as.integer(args[2]) else 300L
OFFSET <- if (length(args) >= 3) as.integer(args[3]) else 0L
source("obs_pipeline.R"); source("cat_pipeline.R")
stopifnot(isTRUE(PAR_CAT$calibrated))
config <- "G4null"; cf <- LAYER_CAT[[config]]
stopifnot(all(cf$betaA == 0), all(cf$phi == 0))   
aY <- PAR_CAT$alpha_Y[[config]]; b0 <- PAR_CAT$b0[[config]]; J <- PAR_CAT$J

## ---- oracle centering: overwrite Gb[, k+1] and Fb[[k+1]] for every (k, m) --
patch_oracle_null <- function(ice, d, nsim, seed) {
  set.seed(seed); n <- d$n; p <- J * RB
  for (k in 0:(M - 1)) {
    okv <- obsK(d, k); ids <- which(okv); nid <- length(ids); if (!nid) next
    L  <- d$L[ids, 1:(k + 1), drop = FALSE]; V0 <- d$V0[ids]
    num <- 2 * (L[, 1] - 0.6 * V0)
    if (k >= 1) for (j in 1:k) num <- num + 1.2 * (L[, j + 1] - 0.5 * L[, j])
    prec <- 2 + 0.36 * k
    muW <- num / prec; sdW <- sqrt(1 / prec)
    N  <- nid * nsim
    Wd <- rnorm(N, rep(muW, each = nsim), sdW)
    V0r <- rep(V0, each = nsim)
    Lcur  <- rep(L[, k + 1], each = nsim)                
    Alag  <- rep(NZ(d$A[ids, if (k > 0) k else 1]) * (k > 0), each = nsim) 
    alive <- rep(TRUE, N); Tsim <- rep(Inf, N)
    Asim  <- matrix(0L, N, M - k)                          
    for (u in (k + 1):M) {                                 
      if (u > k + 1) Lcur <- 0.5 * Lcur + 0.3 * Wd + rnorm(N, 0, 0.5)
      Pm <- mlogit_probs_true(Lcur, Alag, V0r, b0, PAR_CAT)
      Au <- draw_level(Pm); Au[!alive] <- 0L
      Asim[, u - k] <- Au
      lam <- expit(aY + 0.6 * Lcur)                        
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

## ---- one replicate: K2 routes, oracle centering ----------------------------
analyze_oracle_k2 <- function(rep, n = 6000, nsim = NSIM) {
  d <- gen_obs_cat(n, config, seed = 70000 + rep)          
  W1 <- rep(1, n); blip <- set_J(BLIP$unstructured, d$J)
  e <- fit_e_cat(d, W1, "omitL", blip)                    
  K <- fit_K_cat(d, W1, "correct")
  ice <- qfix_ICE_cat(d, W1, fit_ICE_cat(d, W1, "correct", blip), "correct", blip)
  ice <- patch_oracle_null(ice, d, nsim, seed = 90000 + rep)
  as_ <- assemble_cat(d, W1, e, K, ice, blip, aug = "assembled", centre = "ICE")
  psi <- solve_psi_cat(as_, n)
  rc <- route_c_cat(mu0_of(ice, psi), psi, d$V0, W1, blip)
  c(psi, tau1 = rc$tau[1, M], tau2 = rc$tau[2, M]) }

outfile <- sprintf("oracle_k2_null_%03d.rds", OFFSET)
if (!SCORE_ONLY) {
  cat(sprintf(">>> oracle-mu duplicate of K2 | G4null | reps %d..%d | nsim=%d | %s on %s | %s\n",
              OFFSET + 1, OFFSET + NREP, NSIM, CAT_VERSION, PIPE_VERSION, format(Sys.time())))
  res <- matrix(NA_real_, NREP, J * RB + 2)
  for (i in 1:NREP) { res[i, ] <- analyze_oracle_k2(OFFSET + i)
    if (i %% 25 == 0) cat(sprintf("  rep %d / %d (%s)\n", i, NREP, format(Sys.time(), "%H:%M"))) }
  colnames(res) <- c(paste0("psi", 1:(J * RB)), "tau1", "tau2")
  saveRDS(list(reps = OFFSET + 1:NREP, res = res, nsim = NSIM, stamp = Sys.time()), outfile)
  cat(">>> saved", outfile, "\n")
}


fs <- list.files(".", pattern = "^oracle_k2_null_\\d+\\.rds$")
if (length(fs)) {
  pool <- lapply(fs, readRDS)
  reps <- unlist(lapply(pool, `[[`, "reps")); res <- do.call(rbind, lapply(pool, `[[`, "res"))
  o <- order(reps); reps <- reps[o]; res <- res[o, , drop = FALSE]
  cat(sprintf("\n==== ORACLE-MU DUPLICATE OF K2, G4null: %d reps pooled ====\n", length(reps)))
  cat("psi-hat vs 0 (truth is the exact null):\n")
  for (j in 1:(J * RB)) cat(sprintf("  psi_%d: bias %+0.4f  ESE %.4f  MCSE %.4f  (|bias|/MCSE = %.1f)\n",
      j, mean(res[, j]), sd(res[, j]), sd(res[, j])/sqrt(nrow(res)), abs(mean(res[, j]))/(sd(res[, j])/sqrt(nrow(res)))))
  for (tn in c("tau1", "tau2")) cat(sprintf("  %s : bias %+0.4f  ESE %.4f  MCSE %.4f\n",
      tn, mean(res[, tn]), sd(res[, tn]), sd(res[, tn])/sqrt(nrow(res))))
  sd_ <- sprintf("shards_arraycat_%s", config)
  fs2 <- list.files(sd_, pattern = "^cell\\d+_task\\d+\\.rds$", full.names = TRUE)
  if (length(fs2)) {
    sh <- lapply(fs2, readRDS); sh <- sh[sapply(sh, function(s) s$meta$cell == 2)]
    rows <- do.call(rbind, lapply(sh, `[[`, "rows"))
    mm <- match(reps, rows$rep); ok2 <- !is.na(mm)
    if (any(ok2)) {
      cat(sprintf("\npaired vs stored K2 (same seeds; %d reps matched):\n", sum(ok2)))
      for (j in 1:(J * RB)) { dlt <- rows[[paste0("psi", j)]][mm[ok2]] - res[ok2, j]
        cat(sprintf("  psi_%d: K2 - oracle  mean %+0.4f  SD %.4f  MCSE %.4f\n",
            j, mean(dlt), sd(dlt), sd(dlt)/sqrt(sum(ok2)))) }
      cat("\nVERDICT GUIDE: oracle biases all <= 2 MCSE of zero AND paired K2-oracle\n",
          "differences of the excursion's size and sign  =>  attribute the K2-G4null\n",
          "flag to the ICE approximation + multiplicity (record in Web Appendix C).\n",
          "Oracle itself >= 2 MCSE on the same coordinate  =>  escalate: not the ICE chain.\n")
    }
  } else cat("\n(no shards_arraycat_G4null found here -- paired section skipped)\n")
}
