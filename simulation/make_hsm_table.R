## make_hsm_table.R -- IPCW comparator (psi_hsm: aug off, no centering, same e-hat and
## K-hat) per cell from the scored production arrays.
##   Rscript make_hsm_table.R G2 ; Rscript make_hsm_table.R G3
args <- commandArgs(trailingOnly = TRUE); layer <- args[1]; stopifnot(layer %in% c("G2","G3"))
source("obs_pipeline.R")
rows <- readRDS(sprintf("array_replevel_%s.rds", layer))
TR   <- readRDS(sprintf("array_truths_precise_%s.rds", layer))
mcse <- function(x) sd(x)/sqrt(length(x))
sink(sprintf("hsm_table_%s.txt", layer), split = TRUE)
cat(sprintf("IPCW COMPARATOR (psi_hsm) | %s | bias vs psi_star, ESD, MCSE | %s\n", layer, format(Sys.time())))
cat(sprintf("%-5s %28s %28s %28s\n", "cell", "psi1 bias (ESD) [MCSE]", "psi2 bias (ESD) [MCSE]", "psi3 bias (ESD) [MCSE]"))
for (cid in 1:8) { ok <- rows[rows$cell == cid & rows$fail == 0, ]
  f <- sapply(1:RB, function(j) { e <- ok[[paste0("psi_hsm", j)]] - TR$psi_star[j]
    sprintf("%+.4f (%.4f) [%.4f]", mean(e), sd(e), mcse(e)) })
  cat(sprintf("V%-4d %28s %28s %28s\n", cid, f[1], f[2], f[3])) }
cat("\nexpected: unbiased (<= 2 MCSE) in V1, V3, V6; biased wherever e (V2, V4, V8) or K (V5, V7, V8) is wrong.\n")
sink()
