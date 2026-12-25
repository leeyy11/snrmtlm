## ============================================================================
## run_array.R -- PRODUCTION ARRAY worker for the binary layers G2 and G3
## ============================================================================
args  <- commandArgs(trailingOnly = TRUE)
layer <- args[1]; cellid <- as.integer(args[2])
stopifnot(layer %in% c("G2", "G3"), cellid %in% 1:8)
task  <- suppressWarnings(as.integer(args[3]))
if (is.na(task)) task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
RPT   <- as.integer(Sys.getenv("REPS_PER_TASK", "25"))
NREP  <- 500L; SPROD <- 400L; NPROD <- 6000L
reps  <- seq.int((task - 1L) * RPT + 1L, min(task * RPT, NREP)); stopifnot(length(reps) >= 1)
source("obs_pipeline.R"); source("truths.R")
stopifnot(PIPE_VERSION == "2026-12-21")
cat(sprintf(">>> ARRAY (%s) %s cell %d task %d | reps %d..%d | n=%d S=%d | %s\n",
            PIPE_VERSION, layer, cellid, task, min(reps), max(reps), NPROD, SPROD, format(Sys.time())))
run_rep_array <- function(cell, rep, layer, n = NPROD, S = SPROD, seed0 = 70000) {
  d <- gen_obs(n, layer, seed = seed0 + rep)
  pt <- analyze(d, rep(1, n), cell)
  Vf <- sandwich_fixed(pt$as, pt$psi, n)
  draws <- replicate(S, { w <- rgamma(n, 1); w <- w/mean(w); a <- analyze(d, w, cell); c(a$psi, a$tau) })
  list(psi = pt$psi, tau = pt$tau, tauv = pt$tauv, viol = pt$viol, psi_hsm = pt$psi_hsm,
       sv_ratio = min(pt$sv)/max(pt$sv), se_fixed = sqrt(diag(Vf)),
       pb_mean = rowMeans(draws), pb_sd = apply(draws, 1, sd),
       lo = apply(draws, 1, quantile, .025), hi = apply(draws, 1, quantile, .975))
}
cell <- CELLS[[cellid]]
rows <- list(); raw <- list(); fails <- list(); t0 <- Sys.time()
for (r in reps) {
  res <- tryCatch(run_rep_array(cell, r, layer = layer), error = function(e) e)
  if (inherits(res, "error")) {
    fails[[as.character(r)]] <- conditionMessage(res)
    rows[[as.character(r)]] <- data.frame(layer = layer, cell = cellid, rep = r, fail = 1L,
      t(rep(NA_real_, RB)), t(rep(NA_real_, RB)), t(rep(NA_real_, M)),
      sv_ratio = NA_real_, viol = NA_real_,
      t(rep(NA_real_, RB)), t(rep(NA_real_, RB + M)), t(rep(NA_real_, RB + M)))
    cat(sprintf("  [%s|c%d] rep %d FAILED: %s\n", layer, cellid, r, conditionMessage(res)))
  } else {
    stopifnot(length(res$psi) == RB, length(res$psi_hsm) == RB, length(res$tau) == M,
              length(res$se_fixed) == RB, length(res$lo) == RB + M, length(res$hi) == RB + M)
    rows[[as.character(r)]] <- data.frame(layer = layer, cell = cellid, rep = r, fail = 0L,
      t(res$psi), t(res$psi_hsm), t(res$tau), sv_ratio = res$sv_ratio, viol = res$viol,
      t(res$se_fixed), t(res$lo), t(res$hi))
    raw[[as.character(r)]] <- res
  }
  cat(sprintf("  [%s|c%d] rep %d done  (%.1f min elapsed, %s)\n", layer, cellid, r,
      as.numeric(difftime(Sys.time(), t0, units = "mins")), format(Sys.time(), "%H:%M:%S")))
  flush.console()
}
rows <- do.call(rbind, rows)
names(rows) <- c("layer", "cell", "rep", "fail",
                 paste0("psi", 1:RB), paste0("psi_hsm", 1:RB), paste0("tau", 1:M),
                 "sv_ratio", "viol", paste0("sef", 1:RB),
                 paste0("lo", 1:(RB + M)), paste0("hi", 1:(RB + M)))
sd_ <- sprintf("shards_array_%s", layer); if (!dir.exists(sd_)) dir.create(sd_)
shard <- sprintf("%s/cell%d_task%02d.rds", sd_, cellid, task)
saveRDS(list(meta = list(pipe = "ridge-eps", version = PIPE_VERSION, layer = layer, cell = cellid, task = task,
                         reps = reps, n = NPROD, S = SPROD, stamp = Sys.time()),
             rows = rows, raw = raw, fails = fails), shard)
cat(sprintf(">>> saved %s: %d reps, %d failures\n", shard, nrow(rows), length(fails)))
