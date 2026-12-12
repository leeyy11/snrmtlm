## ============================================================================
## run_oracle.R -- oracle duplicate of cell V5 (V5*) under the survivor-
## conditioned oracle assembly. DIAGNOSTIC run for the residual bias of
## psi_2 in V5 of layer G3; it does not modify the pipeline.
##
## Design (prespecified):
##   oracle arm : build_oracle_ice_surv() -- EXACT survivor-conditioned q
##                components (oracle_stage1_surv, T>u via suppressed
##                interval-u failure draw) + oracle centering; fed to the
##                UNMODIFIED assemble(). NO qfix_ICE here: applying it would
##                overwrite the exact oracle slots with regression
##                approximations and defeat the comparison.
##   working arm: the production array already on disk (shards_array_<layer>,
##                qfix_ICE regression-approximated q) -- NOT rerun.
##   pairing    : same seeds 70000+rep, so working-minus-oracle per replicate
##                isolates the approximation component.
## Reading of the result:
##   oracle cell unbiased (|bias| within ~2 MCSE) AND the paired difference
##     carries the psi_2 residual.
## ============================================================================
args  <- commandArgs(trailingOnly = TRUE)
layer <- args[1]; cellid <- as.integer(args[2])
stopifnot(paste(layer, cellid) %in% c("G3 5", "G2 5"))
task  <- suppressWarnings(as.integer(args[3]))
if (is.na(task)) task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
RPT   <- as.integer(Sys.getenv("REPS_PER_TASK", "20"))
NSIM  <- as.integer(Sys.getenv("ORACLE_NSIM", "200"))
NREP  <- 500L; SPROD <- 400L; NPROD <- 6000L
reps  <- seq.int((task - 1L) * RPT + 1L, min(task * RPT, NREP)); stopifnot(length(reps) >= 1)
source("obs_pipeline.R"); source("truths.R")
source("oracle_cells.R"); source("oracle_cells_v2.R")   
stopifnot(PIPE_VERSION == "2026-10-08")   
cat(sprintf(">>> ORACLE (survivor-conditioned) %s cell V%d* task %d | reps %d..%d | n=%d S=%d nsim=%d | %s\n",
            layer, cellid, task, min(reps), max(reps), NPROD, SPROD, NSIM, format(Sys.time())))

## identical to run_rep_oracle except the oracle object is the CORRECTED one
run_rep_oracle_surv <- function(cell, rep, layer, n = 6000, S = 400, seed0 = 70000, nsim = 200) {
  d <- gen_obs(n, layer, seed = seed0 + rep)             
  orc <- build_oracle_ice_surv(d, layer, nsim = nsim)     
  pt <- analyze_oracle(d, rep(1, n), cell, orc)          
  Vf <- sandwich_fixed(pt$as, pt$psi, n)
  draws <- replicate(S, { w <- rgamma(n, 1); w <- w/mean(w)
                          a <- analyze_oracle(d, w, cell, orc); c(a$psi, a$tau) })
  list(psi = pt$psi, tau = pt$tau, tauv = pt$tauv, viol = pt$viol, psi_hsm = pt$psi_hsm,
       sv_ratio = min(pt$sv)/max(pt$sv), se_fixed = sqrt(diag(Vf)),
       pb_mean = rowMeans(draws), pb_sd = apply(draws, 1, sd),
       lo = apply(draws, 1, quantile, .025), hi = apply(draws, 1, quantile, .975))
}

cell <- CELLS[[cellid]]
rows <- list(); raw <- list(); fails <- list(); t0 <- Sys.time()
for (r in reps) {
  res <- tryCatch(run_rep_oracle_surv(cell, r, layer = layer, n = NPROD, S = SPROD, nsim = NSIM),
                  error = function(e) e)
  if (inherits(res, "error")) {
    fails[[as.character(r)]] <- conditionMessage(res)
    rows[[as.character(r)]] <- data.frame(layer = layer, cell = cellid, rep = r, fail = 1L,
      t(rep(NA_real_, RB)), t(rep(NA_real_, RB)), t(rep(NA_real_, M)),
      sv_ratio = NA_real_, viol = NA_real_,
      t(rep(NA_real_, RB)), t(rep(NA_real_, RB + M)), t(rep(NA_real_, RB + M)))
    cat(sprintf("  [%s|V%d*] rep %d FAILED: %s\n", layer, cellid, r, conditionMessage(res)))
  } else {
    stopifnot(length(res$psi) == RB, length(res$tau) == M, length(res$lo) == RB + M)
    rows[[as.character(r)]] <- data.frame(layer = layer, cell = cellid, rep = r, fail = 0L,
      t(res$psi), t(res$psi_hsm), t(res$tau), sv_ratio = res$sv_ratio, viol = res$viol,
      t(res$se_fixed), t(res$lo), t(res$hi))
    raw[[as.character(r)]] <- res
  }
  cat(sprintf("  [%s|V%d*] rep %d done  (%.1f min elapsed, %s)\n", layer, cellid, r,
              as.numeric(difftime(Sys.time(), t0, units = "mins")), format(Sys.time(), "%H:%M:%S")))
  flush.console()
}
rows <- do.call(rbind, rows)
names(rows) <- c("layer", "cell", "rep", "fail", paste0("psi", 1:RB), paste0("psi_hsm", 1:RB),
                 paste0("tau", 1:M), "sv_ratio", "viol", paste0("sef", 1:RB),
                 paste0("lo", 1:(RB + M)), paste0("hi", 1:(RB + M)))
sd_ <- sprintf("shards_oracle_%s", layer); if (!dir.exists(sd_)) dir.create(sd_)
shard <- sprintf("%s/cell%do4_task%02d.rds", sd_, cellid, task)
saveRDS(list(meta = list(layer = layer, cell = cellid, oracle = "pipeline-working-arm",
                         task = task, reps = reps, n = NPROD, S = SPROD, nsim = NSIM,
                         stamp = Sys.time()),
             rows = rows, raw = raw, fails = fails), shard)
cat(sprintf(">>> saved %s: %d reps, %d failures\n", shard, nrow(rows), length(fails)))
