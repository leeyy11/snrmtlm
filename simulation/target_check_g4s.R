## ===========================================================================
## target_check_g4s.R -- a diagnostic for the offsets of psi_2 and psi_5 in cell
## K1-S: it recomputes psi*_proj under the restricted law on
## six fresh seeds (144..149) at the same N = 2e6 and compares with the stored target.
##
## Reading of the result (prespecified):
##   |fresh - stored| within 2*sqrt(se_stored^2 + se_fresh^2) per coordinate:
##     the target is reproducible across seeds, and the n-scaling replicate
##     (nscale_k1s_g4s.R) separates a fixed error in the target or the moment
##     from an O(1/n) term of the solve or the assembly.
##   a fresh-vs-stored shift the size of the K1-S offsets:
##     the stored target carries Monte Carlo error and is recomputed with more seeds.
## ===========================================================================
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")
src <- readLines("g4s_cat.R")
cutl <- grep('^if \\(stage %in% c\\("calibrate"', src)[1]
stage <- "none"; eval(parse(text = paste(src[1:(cutl - 1)], collapse = "\n")), envir = globalenv())
stopifnot(isTRUE(PAR_G4S$calibrated_g4s), file.exists("array_truths_g4s.rds"))
TR <- readRDS("array_truths_g4s.rds")
p <- length(TR$psi_star)

cat(sprintf(">>> G4-S target check | fresh seeds 144..149 at N = 2e6 | %s\n", format(Sys.time())))
pp <- psi_proj_g4s(N = 2e6, seeds = 144:149)
fresh <- as.numeric(pp); se_f <- as.numeric(attr(pp, "seed_se"))

cat("\n==== TARGET CHECK, psi*_proj under the restricted law ====\n")
cat("coord |    stored      fresh       diff   | 2*sqrt(se_st^2+se_fr^2) | verdict\n")
for (j in 1:p) {
  d <- fresh[j] - TR$psi_star[j]
  bar <- 2 * sqrt(TR$psi_se[j]^2 + se_f[j]^2)
  cat(sprintf("psi_%d | %+0.5f  %+0.5f  %+0.5f |        %.5f          | %s\n",
      j, TR$psi_star[j], fresh[j], d, bar,
      if (abs(d) <= bar) "reproducible" else "TARGET SHIFT"))
}
cat("\nstored seed-SEs:", paste(sprintf("%.5f", TR$psi_se), collapse = " "), "\n")
cat("fresh  seed-SEs:", paste(sprintf("%.5f", se_f), collapse = " "), "\n")
cat("K1-S offsets for scale: psi_1 -0.0056, psi_2 +0.0098, psi_5 +0.0084 (500-rep values)\n")
saveRDS(list(fresh = fresh, se_fresh = se_f, stored = TR$psi_star,
             se_stored = TR$psi_se, stamp = Sys.time()), "target_check_g4s.rds")
cat(">>> saved target_check_g4s.rds (the stored truths file is untouched)\n")
