## ============================================================================
## pilot_table.R -- the compact pilot table (50 reps, G2 V1)
## ============================================================================
source("obs_pipeline.R"); source("truths.R")
R <- 50; S3 <- 100
cores <- max(1L, min(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", parallel::detectCores() - 1L)), R))
cl <- parallel::makeCluster(cores)
parallel::clusterCall(cl, function() { source("obs_pipeline.R"); source("truths.R"); TRUE })
rows <- parallel::parLapplyLB(cl, 1:R, function(r, S3) { set.seed(1000 + r)   
  out <- run_rep(CELLS[[1]], r, layer = "G2", n = 6000, S = S3)
  data.frame(rep = r, psi1 = out$psi[1], psi2 = out$psi[2], psi3 = out$psi[3],
             lo1 = out$lo[1], hi1 = out$hi[1], lo2 = out$lo[2], hi2 = out$hi[2],
             lo3 = out$lo[3], hi3 = out$hi[3],
             sef1 = out$se_fixed[1], sef2 = out$se_fixed[2], sef3 = out$se_fixed[3]) }, S3 = S3)
parallel::stopCluster(cl)
dat <- do.call(rbind, rows); saveRDS(dat, "pilot_replevel.rds")     
sink("pilot_table.txt", split = TRUE)
cat(sprintf("PILOT (G2 V1, n=6000, %d reps, S=%d; truth psi* = 0; percentile primary,\n", R, S3))
cat("nuisance-fixed sandwich = labeled diagnostic for psi only)\n\n")
cat(sprintf("%-6s %9s %9s %9s %14s %18s\n", "coord", "bias", "ESE", "MCSE", "cover(perc)", "cover(sand.diag)"))
for (j in 1:3) { e <- dat[[paste0("psi", j)]]
  cp <- mean(dat[[paste0("lo", j)]] <= 0 & 0 <= dat[[paste0("hi", j)]])
  cs <- mean(abs(e) <= 1.96 * dat[[paste0("sef", j)]])
  cat(sprintf("psi_%d  %9.4f %9.4f %9.4f %14.2f %18.2f\n", j, mean(e), sd(e), sd(e)/sqrt(R), cp, cs)) }
sink()
cat("\nwritten: pilot_replevel.rds, pilot_table.txt\n")
