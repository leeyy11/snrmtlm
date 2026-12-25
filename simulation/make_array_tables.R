## ============================================================================
## make_array_tables.R -- tabulate one binary layer of the production array.
##   Coverage is reported with its MCSE and the
##   PSD/ESD ratio (mean posterior-bootstrap SD over the empirical SD of the
##   point estimates) with a delta-method MCSE.
## ============================================================================
args <- commandArgs(trailingOnly = TRUE)
layer <- args[1]; stopifnot(layer %in% c("G2", "G3"))
source("obs_pipeline.R")
tf <- if (length(args) >= 2 && nzchar(args[2])) args[2] else sprintf("array_truths_precise_%s.rds", layer)  

if (!file.exists(tf)) stop("missing ", tf, " -- run array_truths_precise.R first")
TR <- readRDS(tf)
if (!identical(TR$pipe, PIPE_VERSION))
  stop("the targets in ", tf, " were not computed with pipeline ", PIPE_VERSION, " -- rerun array_truths_precise.R")
sd_ <- sprintf("shards_array_%s", layer)
fs <- list.files(sd_, pattern = "^cell\\d+_task\\d+\\.rds$", full.names = TRUE)
if (!length(fs)) stop("no shards in ", sd_)
sh <- lapply(fs, readRDS)
if (!all(vapply(sh, function(s) identical(s$meta$version, PIPE_VERSION), logical(1))))
  stop("shards from another pipeline version in ", sd_, " -- move them out of this folder and rerun the missing tasks")
rows <- do.call(rbind, lapply(sh, `[[`, "rows"))
pbsd <- do.call(rbind, lapply(sh, function(s) if (length(s$raw)) do.call(rbind, lapply(names(s$raw), function(r)
          data.frame(cell = s$meta$cell, rep = as.integer(r), t(s$raw[[r]]$pb_sd)))) else NULL))
names(pbsd) <- c("cell", "rep", paste0("pbsd", 1:(RB + M)))
NREP <- 500L

incomplete <- FALSE
for (cid in 1:8) {
  have <- sort(unique(rows$rep[rows$cell == cid]))
  miss <- setdiff(1:NREP, have)
  if (length(miss)) { incomplete <- TRUE
    cat(sprintf("cell %d INCOMPLETE: %d reps missing (e.g. %s)\n", cid, length(miss),
                paste(head(miss, 8), collapse = ","))) }
}
if (incomplete) stop("shards incomplete -- resubmit the missing tasks; refusing to tabulate")
mcse <- function(x) sd(x, na.rm = TRUE)/sqrt(sum(!is.na(x)))
mcse_cov <- function(c, R) sqrt(c * (1 - c) / R)
## PSD/ESD ratio and its delta-method MCSE
psd_esd <- function(pb, est) { R <- length(est); PSD <- mean(pb); ESD <- sd(est); r <- PSD/ESD
  c(PSD = PSD, ESD = ESD, ratio = r, mcse = r * sqrt(var(pb)/(R * PSD^2) + 1/(2 * (R - 1)))) }
vgrid <- c(-1, 0, 1)
t2map <- function(psi, v) sum(sapply(0:(M-1), function(k) TR$S1[match(v, vgrid), k+1] *
                                       as.numeric(Bfun(k, M, v) %*% psi)))
sink(sprintf("array_tables_%s.txt", layer), split = TRUE)
cat(sprintf("PRODUCTION ARRAY (PSD/ESD + MCSE; pipeline ridge eps %.0e) | layer %s | 8 cells x %d reps | n=6000 S=400 | truths: %s | %s\n", RIDGE_EPS, layer, NREP, tf, format(Sys.time())))
cat(sprintf("targets: psi_star = (%s); tau_star(M) = %.5f; tau_gform printed in truths log\n\n",
            paste(round(TR$psi_star, 4), collapse = ", "), TR$tau_star[M]))
for (cid in 1:8) {
  d <- rows[rows$cell == cid, ]; ok <- d[d$fail == 0L, ]; nf <- sum(d$fail)
  cat(sprintf("---- CELL V%d ---- (%d/%d clean, %d fitting failures)\n", cid, nrow(ok), NREP, nf))
  if (nf) { msgs <- unlist(lapply(sh, function(s) if (s$meta$cell == cid) unlist(s$fails) else NULL))
    cat("  failure messages: "); print(table(msgs)) }
  ## endpoint (1)
  cat("  (1) psi-hat vs target:\n")
  cat(sprintf("      %-5s %9s %9s %9s %16s %12s %18s\n", "", "bias", "ESE", "MCSE", "cover(perc)[MCSE]", "cover(sand)", "PSD/ESD [MCSE]"))
  pb <- pbsd[pbsd$cell == cid & pbsd$rep %in% ok$rep, ]; pb <- pb[match(ok$rep, pb$rep), ]
  for (j in 1:RB) { e <- ok[[paste0("psi", j)]] - TR$psi_star[j]
    cp <- mean(ok[[paste0("lo", j)]] <= TR$psi_star[j] & TR$psi_star[j] <= ok[[paste0("hi", j)]])
    cs <- mean(abs(e) <= 1.96 * ok[[paste0("sef", j)]])
    pe <- psd_esd(pb[[paste0("pbsd", j)]], ok[[paste0("psi", j)]])
    cat(sprintf("      psi_%d %9.4f %9.4f %9.4f %8.3f [%5.3f] %12.3f %9.3f [%5.3f]\n", j, mean(e), sd(e), mcse(ok[[paste0("psi", j)]]),
                cp, mcse_cov(cp, nrow(ok)), cs, pe["ratio"], pe["mcse"])) }
  ## endpoint (2): oracle-S map at m = M, per v
  cat("  (2) oracle-S standardization at m = M (bias vs map at psi_star):\n")
  for (v in vgrid) { t2 <- apply(as.matrix(ok[paste0("psi", 1:RB)]), 1, t2map, v = v)
    tgt <- t2map(TR$psi_star, v)
    cat(sprintf("      v=%+d: bias %9.5f  ESE %8.5f  MCSE %8.5f  (target %.5f)\n",
                v, mean(t2) - tgt, sd(t2), mcse(t2), tgt)) }
  ## endpoint (3)
  jM <- RB + M
  eT <- ok[[paste0("tau", M)]] - TR$tau_star[M]
  cT <- mean(ok[[paste0("lo", jM)]] <= TR$tau_star[M] & TR$tau_star[M] <= ok[[paste0("hi", jM)]])
  peT <- psd_esd(pb[[paste0("pbsd", jM)]], ok[[paste0("tau", M)]])
  cat(sprintf("  (3) tau-hat(M): bias %9.5f  ESE %8.5f  MCSE %8.5f  cover(perc) %5.3f [%5.3f]  PSD/ESD %5.3f [%5.3f]\n",
              mean(eT), sd(eT), mcse(eT), cT, mcse_cov(cT, nrow(ok)), peT["ratio"], peT["mcse"]))
  cat(sprintf("  diagnostics: median sv_ratio %.2e | mean pre-projection violation rate %.4f\n\n",
              median(ok$sv_ratio), mean(ok$viol)))
}
## pass/fail vs the prespecified pattern 
cat("LAUNCH CRITERIA (prespecified bars; NOT the paper's verdict -- the paper reports bias, coverage\n")
cat("with MCSE and PSD/ESD; bars: |bias|<=2 MCSE for psi; \n")
cat("|bias|<=max(0.05|tau*|, 2 MCSE) for tau; cover in [0.93,0.97]; V4,V7 detect >=5 MCSE)\n")
exp1 <- c("pass","pass","pass","fail","pass","pass","fail","pass")
exp3 <- if (layer == "G2") exp1 else c("pass","pass","fail","fail","pass","pass","fail","pass")
for (cid in 1:8) {
  ok <- rows[rows$cell == cid & rows$fail == 0L, ]
  p1 <- all(sapply(1:RB, function(j) { e <- ok[[paste0("psi", j)]] - TR$psi_star[j]
        abs(mean(e)) <= 2 * mcse(ok[[paste0("psi", j)]]) })) &&
        all(sapply(1:RB, function(j) { cp <- mean(ok[[paste0("lo", j)]] <= TR$psi_star[j] &
        TR$psi_star[j] <= ok[[paste0("hi", j)]]); cp >= 0.93 && cp <= 0.97 }))
  eT <- ok[[paste0("tau", M)]] - TR$tau_star[M]
  p3 <- abs(mean(eT)) <= max(0.05 * abs(TR$tau_star[M]), 2 * mcse(ok[[paste0("tau", M)]]))
  det <- any(sapply(1:RB, function(j) { e <- ok[[paste0("psi", j)]] - TR$psi_star[j]
        abs(mean(e)) >= 5 * mcse(ok[[paste0("psi", j)]]) }))
  v1 <- if (cid %in% c(4, 7)) (if (det) "fail" else "PROBLEM: no detection") else (if (p1) "pass" else "FAIL")
  v3 <- if (p3) "pass" else "fail"
  cat(sprintf("  V%d: (1) %s [expected %s]   (3) %s [expected %s]\n", cid, v1, exp1[cid], v3, exp3[cid]))
}
sink()
saveRDS(rows, sprintf("array_replevel_%s.rds", layer))
saveRDS(pbsd, sprintf("array_pbsd_%s.rds", layer))
cat(sprintf("\nwritten: array_tables_%s.txt, array_replevel_%s.rds, array_pbsd_%s.rds\n", layer, layer, layer))
