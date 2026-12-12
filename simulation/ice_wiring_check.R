## ============================================================================
## ice_wiring_check.R -- wiring check of the centering recursion:
## at large n, compare the fitted centering
## components a-hat_{k,m}, c-hat_{k,m} with the oracle a*, c* from the latent
## process, once with censoring ON and once with it OFF. This is the test
## that detects a stage-1 selection problem.
##
##   Usage: Rscript ice_wiring_check.R [layer] [n] [nsim]
##          defaults: G3, n = 20000, nsim = 400 (oracle MC draws per k)
##
## Requires: obs_pipeline.R, truths.R.
## ============================================================================
args  <- commandArgs(trailingOnly = TRUE)
layer <- if (length(args) >= 1) args[1] else "G3"
n     <- if (length(args) >= 2) as.integer(args[2]) else 20000L
nsim  <- if (length(args) >= 3) as.integer(args[3]) else 400L
source("obs_pipeline.R"); source("truths.R")
stopifnot(layer %in% c("G2", "G3"))
cat(sprintf(">>> ICE wiring check | PIPE %s | layer %s | n=%d nsim=%d | %s\n",
            PIPE_VERSION, layer, n, nsim, format(Sys.time())))
W1 <- rep(1, n)
for (cens in c("on", "off")) {
  d <- gen_obs(n, layer, seed = 2026)
  if (cens == "off") { d$L <- d$Lat$L; d$A <- d$Lat$A; d$T <- d$Lat$T; d$C <- rep(Inf, n) }
  ice <- fit_ICE(d, W1, "correct")
  cat(sprintf("---- censoring %s ----\n", cens))
  cat(sprintf("%3s %12s %12s %12s %12s\n", "k", "mean(a-a*)", "max|a-a*|", "mean(c-c*)", "max|c-c*|"))
  for (k in 0:(M-1)) {
    om <- oracle_mu(d, k, nsim = nsim, layer = layer)   
    rs <- which(obsK(d, k))
    da <- c(); dc <- c()
    for (m in (k+1):M) {
      da <- c(da, ice[[m]]$Gb[rs, k+1] - om$a[rs, m])
      dc <- c(dc, as.vector(ice[[m]]$Fb[[k+1]][rs, ] - om$c[[m]][rs, ]))
    }
    cat(sprintf("%3d %12.4f %12.4f %12.4f %12.4f\n", k, mean(da), max(abs(da)), mean(dc), max(abs(dc))))
  }
}
cat("Reading: means ~ oracle MC noise with no backward-compounding positive\n")
cat("drift, censoring on and off alike => stage 1 wired correctly.\n")
