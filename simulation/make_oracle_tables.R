## ============================================================================
## make_oracle_tables.R -- tables for the V5* survivor-conditioned oracle
## experiment (run_oracle.R).
##   Usage: Rscript make_oracle_tables.R <layer> [truths_file]
##   Needs: shards_oracle_<layer>/ (all 25 tasks)
##          array_replevel_<layer>.rds  (the WORKING arm, from
##          make_array_tables.R -- the paired comparator)
##          array_truths_precise_<layer>.rds (or the override file).
##   Prints, per oracle cell:
##     (1) oracle cell vs the layer target (is the assembly unbiased
##         when fed exact components?);
##     (2) paired working minus oracle on shared seeds (the
##         approximation component of the residual);
##     (3) the prespecified decision rule applied to psi_2.
## ============================================================================
args <- commandArgs(trailingOnly = TRUE); layer <- args[1]
stopifnot(layer %in% c("G2", "G3"))
tf <- if (length(args) >= 2) args[2] else sprintf("array_truths_precise_%s.rds", layer)
source("obs_pipeline.R"); TR <- readRDS(tf)
wf <- sprintf("array_replevel_%s.rds", layer)
if (!file.exists(wf)) stop("missing ", wf, " -- run make_array_tables.R first (the working arm)")
wk <- readRDS(wf)
sd_ <- sprintf("shards_oracle_%s", layer)
fs <- list.files(sd_, pattern = "o4_task\\d+\\.rds$", full.names = TRUE); stopifnot(length(fs) > 0)
orc <- do.call(rbind, lapply(lapply(fs, readRDS), `[[`, "rows"))
mcse <- function(x) sd(x, na.rm = TRUE)/sqrt(sum(!is.na(x)))
sink(sprintf("oracle_tables_%s.txt", layer), split = TRUE)
cat(sprintf("ORACLE DUPLICATES (survivor-conditioned assembly, stage-1 fix) | layer %s | truths: %s | %s\n",
            layer, tf, format(Sys.time())))
cat("working arm: array_replevel (production pipeline, qfix regression-approximated q), same seeds.\n\n")
for (cid in sort(unique(orc$cell))) {
  d <- orc[orc$cell == cid, ]; ok <- d[d$fail == 0L, ]
  have <- sort(unique(d$rep)); miss <- setdiff(1:500, have)
  cat(sprintf("---- CELL V%d* (oracle, CORRECTED assembly) ---- (%d/500 present, %d failures%s)\n",
      cid, length(have), sum(d$fail),
      if (length(miss)) sprintf("; MISSING reps e.g. %s -- INCOMPLETE", paste(head(miss, 6), collapse = ",")) else ""))
  cat("  (1) oracle cell vs layer target:\n")
  cat(sprintf("      %-6s %9s %9s %9s %12s\n", "", "bias", "ESE", "MCSE", "cover(perc)"))
  bias <- mc <- numeric(RB)
  for (j in 1:RB) { e <- ok[[paste0("psi", j)]] - TR$psi_star[j]
    cp <- mean(ok[[paste0("lo", j)]] <= TR$psi_star[j] & TR$psi_star[j] <= ok[[paste0("hi", j)]])
    bias[j] <- mean(e); mc[j] <- mcse(e)
    cat(sprintf("      psi_%d  %9.4f %9.4f %9.4f %12.3f\n", j, mean(e), sd(e), mcse(e), cp)) }
  jM <- RB + M; eT <- ok[[paste0("tau", M)]] - TR$tau_star[M]
  cT <- mean(ok[[paste0("lo", jM)]] <= TR$tau_star[M] & TR$tau_star[M] <= ok[[paste0("hi", jM)]])
  cat(sprintf("      tau(M) %9.4f %9.4f %9.4f %12.3f\n", mean(eT), sd(eT), mcse(eT), cT))
  ## paired working minus oracle on shared seeds
  w <- wk[wk$cell == cid & wk$fail == 0L, ]
  mm <- merge(w[, c("rep", paste0("psi", 1:RB), paste0("tau", M))],
              ok[, c("rep", paste0("psi", 1:RB), paste0("tau", M))], by = "rep")
  cat("  (2) paired working minus oracle (same seeds; the approximation component):\n")
  pd <- numeric(RB)
  for (j in 1:RB) { dj <- mm[[paste0("psi", j, ".x")]] - mm[[paste0("psi", j, ".y")]]
    pd[j] <- mean(dj)
    cat(sprintf("      psi_%d: mean diff %9.4f  (paired MCSE %7.4f, n=%d)\n", j, mean(dj), mcse(dj), length(dj))) }
  dT <- mm[[paste0("tau", M, ".x")]] - mm[[paste0("tau", M, ".y")]]
  cat(sprintf("      tau(M): mean diff %9.4f  (paired MCSE %7.4f)\n", mean(dT), mcse(dT)))
  ## the prespecified decision rule, applied to psi_2 (V5 in G3)
  cat("  (3) prespecified decision rule, psi_2:\n")
  if (abs(bias[2]) <= 2 * mc[2]) {
    cat(sprintf("      oracle psi_2 bias %.4f within 2 x MCSE (%.4f):\n", bias[2], 2 * mc[2]))
    cat(sprintf("      => corrected RECIPE clean with exact components; the working residual\n"))
    cat(sprintf("         (paired diff %.4f) is the APPROXIMATION component -> class A, CLOSE.\n", pd[2]))
  } else {
    cat(sprintf("      oracle psi_2 bias %.4f EXCEEDS 2 x MCSE (%.4f):\n", bias[2], 2 * mc[2]))
    cat("      => recipe problem REMAINS in the corrected assembly.\n")
    cat("         the assembly must be re-examined.\n")
  }
  cat("\n")
}
sink()
saveRDS(orc, sprintf("oracle_replevel_%s.rds", layer))
cat(sprintf("written: oracle_tables_%s.txt, oracle_replevel_%s.rds\n", layer, layer))
