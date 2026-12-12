## ============================================================================
## run_array_cat.R -- PRODUCTION ARRAY worker for the categorical layer G4.
##   Usage: Rscript run_array_cat.R <config> <cell 1..10> [task]
##     config in {G4null, G4P, G4N, G4R}; allowed cells per config = CELL_OK
##     (G4null/G4P: 1-7; G4N: 1, 7; G4R: 8 = K8, 9 = K8c, 10 = K8d).
## ============================================================================
args   <- commandArgs(trailingOnly = TRUE)
config <- args[1]; cellid <- as.integer(args[2])
stopifnot(config %in% c("G4null", "G4P", "G4N", "G4R"), cellid %in% 1:10)
task  <- suppressWarnings(as.integer(args[3]))
if (is.na(task)) task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
RPT   <- as.integer(Sys.getenv("REPS_PER_TASK", "25"))
NREP  <- 500L; SPROD <- 400L; NPROD <- 6000L
reps  <- seq.int((task - 1L) * RPT + 1L, min(task * RPT, NREP)); stopifnot(length(reps) >= 1)
source("obs_pipeline.R"); source("cat_pipeline.R")
stopifnot(PIPE_VERSION == "2026-10-08", isTRUE(PAR_CAT$calibrated), cellid %in% CELL_OK[[config]])
cell <- CELLS_CAT[[cellid]]
cat(sprintf(">>> ARRAY-CAT (%s on %s) %s cell %s task %d | reps %d..%d | n=%d S=%d | %s\n",
            CAT_VERSION, PIPE_VERSION, config, cell$label, task, min(reps), max(reps), NPROD, SPROD, format(Sys.time())))
rows <- list(); raw <- list(); fails <- list(); t0 <- Sys.time()
for (r in reps) {
  res <- tryCatch(run_rep_cat(cell, r, config, n = NPROD, S = SPROD), error = function(e) e)
  if (inherits(res, "error")) {
    fails[[as.character(r)]] <- conditionMessage(res)
    cat(sprintf("  [%s|%s] rep %d FAILED: %s\n", config, cell$label, r, conditionMessage(res)))
  } else {
    p <- res$p; J <- res$J; nd <- p + J + (J >= 2)
    stopifnot(length(res$psi) == p, all(dim(res$tau) == c(J, M)), length(res$lo) == nd, length(res$se_fixed) == p)
    rows[[as.character(r)]] <- data.frame(config = config, cell = cellid, label = cell$label, rep = r, fail = 0L,
      p = p, J = J, t(res$psi), t(as.vector(t(res$tau))),
      tau_diff = if (J >= 2) res$tau_diff[M] else NA_real_,
      sv_ratio = res$sv_ratio, kappa = res$kappa, viol_max = max(res$viol),
      emin = min(res$overlap_min), t(res$se_fixed), t(res$lo), t(res$hi))
    raw[[as.character(r)]] <- res
  }
  cat(sprintf("  [%s|%s] rep %d done  (%.1f min elapsed, %s)\n", config, cell$label, r,
      as.numeric(difftime(Sys.time(), t0, units = "mins")), format(Sys.time(), "%H:%M:%S")))
  flush.console()
}
if (length(rows)) {
  rows <- do.call(rbind, rows); p <- rows$p[1]; J <- rows$J[1]; nd <- p + J + (J >= 2)
  names(rows) <- c("config", "cell", "label", "rep", "fail", "p", "J", paste0("psi", 1:p),
                   paste0("tau_l", rep(1:J, each = M), "_m", rep(1:M, J)), "tau_diff",
                   "sv_ratio", "kappa", "viol_max", "emin", paste0("sef", 1:p), paste0("lo", 1:nd), paste0("hi", 1:nd))
} else rows <- NULL
sd_ <- sprintf("shards_arraycat_%s", config); if (!dir.exists(sd_)) dir.create(sd_)
shard <- sprintf("%s/cell%d_task%02d.rds", sd_, cellid, task)
saveRDS(list(meta = list(pipe = PIPE_VERSION, cat = CAT_VERSION, config = config, cell = cellid, label = cell$label,
                         blip = cell$blip, task = task, reps = reps, n = NPROD, S = SPROD, stamp = Sys.time()),
             rows = rows, raw = raw, fails = fails), shard)
cat(sprintf(">>> saved %s: %d reps, %d failures\n", shard, length(reps), length(fails)))
