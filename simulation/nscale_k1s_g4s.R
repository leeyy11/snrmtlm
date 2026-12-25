## ===========================================================================
## nscale_k1s_g4s.R -- second prespecified diagnostic for the K1-S residual:
## the n-scaling replicate of K1-S at n = 24000 (4x the production 6000), point estimates only. 
## ===========================================================================
args <- commandArgs(trailingOnly = TRUE)
SCORE_ONLY <- length(args) >= 1 && args[1] == "score"
NREP <- if (!SCORE_ONLY && length(args) >= 1) as.integer(args[1]) else 300L
NBIG <- 24000L
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")
src <- readLines("g4s_cat.R")
cutl <- grep('^if \\(stage %in% c\\("calibrate"', src)[1]
stage <- "none"; eval(parse(text = paste(src[1:(cutl - 1)], collapse = "\n")), envir = globalenv())
stopifnot(isTRUE(PAR_G4S$calibrated_g4s), file.exists("array_truths_g4s.rds"))
p <- PAR_G4S$J * RB
OBS6K <- c(-0.0056, 0.0098, -0.0018, -0.0040, 0.0084, 0.0016)   # K1-S biases at n=6000, 500 reps

one_rep <- function(rep) {
  d <- gen_obs_g4s(NBIG, seed = 95000 + rep)
  W1 <- rep(1, NBIG); blip <- set_J(BLIP$unstructured, d$J)
  e <- fit_e_g4s(d, W1, "feas", blip)
  K <- fit_K_cat(d, W1, "correct")
  ice <- qfix_ICE_cat(d, W1, fit_ICE_cat(d, W1, "correct", blip), "correct", blip)
  as_ <- assemble_cat(d, W1, e, K, ice, blip, aug = "assembled", centre = "ICE")
  psi <- solve_psi_cat(as_, NBIG)
  rc <- route_c_cat(mu0_of(ice, psi), psi, d$V0, W1, blip)
  c(psi, tau1 = rc$tau[1, M], tau2 = rc$tau[2, M]) }

outfile <- "nscale_k1s_g4s.rds"
if (!SCORE_ONLY) {
  done <- if (file.exists(outfile)) readRDS(outfile) else
          list(res = matrix(NA_real_, 0, p + 2), reps = integer(0), version = PIPE_VERSION)
  if (!identical(done$version, PIPE_VERSION))
    stop(outfile, " was written by another pipeline version -- move it away before rerunning")
  todo <- setdiff(1:NREP, done$reps)
  cat(sprintf(">>> n-scaling K1-S | n=%d | %d of %d reps to run | %s on %s | %s\n",
              NBIG, length(todo), NREP, CAT_VERSION, PIPE_VERSION, format(Sys.time())))
  for (i in seq_along(todo)) {
    r <- todo[i]
    done$res <- rbind(done$res, one_rep(r)); done$reps <- c(done$reps, r)
    if (i %% 25 == 0 || i == length(todo)) { saveRDS(done, outfile)
      cat(sprintf("  rep %d / %d saved (%s)\n", length(done$reps), NREP, format(Sys.time(), "%H:%M"))) }
  }
}

if (file.exists(outfile)) {
  TR <- readRDS("array_truths_g4s.rds"); done <- readRDS(outfile)
  res <- done$res; colnames(res) <- c(paste0("psi", 1:p), "tau1", "tau2")
  cat(sprintf("\n==== n-SCALING K1-S, n = %d: %d reps ====\n", NBIG, nrow(res)))
  cat("coord |  bias(24k)  (bar)    | bias(6k, 500 reps) | ratio 24k/6k\n")
  for (j in 1:p) { e <- res[, j] - TR$psi_star[j]
    mcse <- sd(res[, j]) / sqrt(nrow(res)); bar <- 2 * sqrt(mcse^2 + TR$psi_se[j]^2)
    cat(sprintf("psi_%d | %+0.4f (%.4f) | %+0.4f           | %5.2f\n",
        j, mean(e), bar, OBS6K[j], mean(e) / OBS6K[j])) }
  for (l in 1:2) { e <- res[, paste0("tau", l)] - TR$tau_star[l, M]
    cat(sprintf("tau_%d(M): bias %+0.4f  ESE %.4f  MCSE %.4f\n",
        l, mean(e), sd(res[, paste0("tau", l)]), sd(res[, paste0("tau", l)]) / sqrt(nrow(res)))) }
  cat("\nReading: ratios near 0.25 on psi_1/psi_2/psi_5 => O(1/n) solve/assembly term,\n",
      "adjudication closes as the finite-sample remainder; ratios near 1 => fixed\n",
      "target/moment error.\n")
}
