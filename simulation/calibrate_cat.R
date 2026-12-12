## ============================================================================
## calibrate_cat.R -- calibrate (b0, alpha_Y, alpha_C) for every G4 configuration
##   Rscript calibrate_cat.R [n=50000] [iters=12]
##   Targets (LAYER_CAT$freq): per-interval level frequencies 0.40/0.25/0.35
##   (G4R: 0.40/0.03/0.57); 35% events and 30% drop-out by M (as in G2/G3).
## ============================================================================
args <- commandArgs(trailingOnly = TRUE)
n <- if (length(args) >= 1) as.integer(args[1]) else 50000L
it <- if (length(args) >= 2) as.integer(args[2]) else 12L
source("obs_pipeline.R"); source("cat_pipeline.R")
cat(sprintf(">>> calibrate_cat | %s | n=%d iters=%d | %s\n", CAT_VERSION, n, it, format(Sys.time())))
par <- calibrate_cat(n = n, iters = it)
cat("\n== calibrated values ==\n")
for (cfg in names(LAYER_CAT)) cat(sprintf("  %-6s b0 = (%s)  alpha_Y = %.4f  alpha_C = %.4f\n", cfg,
    paste(sprintf("%.4f", par$b0[[cfg]]), collapse = ", "), par$alpha_Y[[cfg]], par$alpha_C[[cfg]]))
cat("\n== verification at n = 100000 (fresh seed) ==\n")
for (cfg in names(LAYER_CAT)) { d <- gen_obs_cat(100000, cfg, seed = 999); r <- realized_cat(d)
  cat(sprintf("  %-6s freq %s (target %s) | events %.3f (0.35) | drop %.3f (0.30)\n", cfg,
      paste(sprintf("%.3f", r[1:3]), collapse = "/"), paste(LAYER_CAT[[cfg]]$freq, collapse = "/"), r["events"], r["drop"])) }
