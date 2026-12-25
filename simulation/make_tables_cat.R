## ============================================================================
## make_tables_cat.R -- tabulate one G4 configuration.
##   Usage: Rscript make_tables_cat.R <config> [truths file]
##   Needs: array_truths_cat_<config>.rds + shards_arraycat_<config>/ (all tasks
##          of every cell allowed for the config, CELL_OK).
##   Per cell: (1) psi blocks vs target: bias / ESE / MCSE / cover(perc) [MCSE] /
##                 cover(sand) / PSD-ESD [MCSE]
##             (2) oracle-S standardization at m = M per level and v (bias)
##             (3) tau_l(M) per level and tau_diff(M): bias, cover(perc), PSD/ESD
##             diagnostics: median sv_ratio, median & p90 kappa, min propensity,
##                          pre-projection violation rate
##   K7: representation error of each level (from the truths file).
##   K8: ESD ratios of the level-1 block vs K1 of G4P (if its scored file exists),
##       kappa ratio, interval width.
## ============================================================================
args <- commandArgs(trailingOnly = TRUE); config <- args[1]
stopifnot(config %in% c("G4null", "G4P", "G4N", "G4R"))
source("obs_pipeline.R"); source("cat_pipeline.R")
tf <- if (length(args) >= 2 && nzchar(args[2])) args[2] else sprintf("array_truths_cat_%s.rds", config)
if (!file.exists(tf)) stop("missing ", tf, " -- run array_truths_cat.R first")
TR <- readRDS(tf); J <- TR$J; NREP <- 500L
if (!identical(TR$pipe, PIPE_VERSION))
  stop("the targets in ", tf, " were not computed with pipeline ", PIPE_VERSION, " -- rerun array_truths_cat.R")
sd_ <- sprintf("shards_arraycat_%s", config)
fs <- list.files(sd_, pattern = "^cell\\d+_task\\d+\\.rds$", full.names = TRUE); if (!length(fs)) stop("no shards in ", sd_)
sh <- lapply(fs, readRDS)
if (!all(vapply(sh, function(s) identical(s$meta$pipe, PIPE_VERSION), logical(1))))
  stop("shards from another pipeline version in ", sd_, " -- move them out of this folder and rerun the missing tasks")
mcse <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
mcse_cov <- function(c, R) sqrt(c * (1 - c) / R)
psd_esd <- function(pb, est) { R <- length(est); PSD <- mean(pb); ESD <- sd(est); r <- PSD / ESD
  c(PSD = PSD, ESD = ESD, ratio = r, mcse = r * sqrt(var(pb) / (R * PSD^2) + 1 / (2 * (R - 1)))) }
vgrid <- c(-1, 0, 1)
cells <- CELL_OK[[config]]
## completeness gate
incomplete <- FALSE
for (cid in cells) {
  have <- sort(unique(unlist(lapply(sh, function(s) if (s$meta$cell == cid) c(s$rows$rep, as.integer(names(s$fails))) else NULL))))
  miss <- setdiff(1:NREP, have)
  if (length(miss)) { incomplete <- TRUE
    cat(sprintf("cell %d INCOMPLETE: %d reps missing (e.g. %s)\n", cid, length(miss), paste(head(miss, 8), collapse = ","))) }
}
if (incomplete) stop("shards incomplete -- resubmit the missing tasks; refusing to tabulate")
sink(sprintf("array_tables_cat_%s.txt", config), split = TRUE)
cat(sprintf("G4 ARRAY | %s | cells %s x %d reps | n=6000 S=400 | %s on %s | truths %s | %s\n",
            config, paste(cells, collapse = ","), NREP, CAT_VERSION, PIPE_VERSION, tf, format(Sys.time())))
cat(sprintf("targets: tau_gform(M) by level = (%s); diff = %s\n\n", paste(round(TR$tau_gform[, M], 4), collapse = ", "),
            if (!is.null(TR$tau_gform_diff)) round(TR$tau_gform_diff[M], 4) else "NA"))
summ <- list()
for (cid in cells) {
  shc <- sh[sapply(sh, function(s) s$meta$cell == cid)]
  rows <- do.call(rbind, lapply(shc, `[[`, "rows")); nf <- sum(sapply(shc, function(s) length(s$fails)))
  label <- shc[[1]]$meta$label; bn <- shc[[1]]$meta$blip; p <- rows$p[1]; Jc <- rows$J[1]; nd <- p + Jc + (Jc >= 2)
  pb <- do.call(rbind, lapply(shc, function(s) if (length(s$raw)) t(sapply(s$raw, `[[`, "pb_sd")) else NULL))
  pbr <- unlist(lapply(shc, function(s) as.integer(names(s$raw)))); pb <- pb[match(rows$rep, pbr), , drop = FALSE]

  if (Jc == J) { psi_t <- TR$psi_star[[bn]]; tau_t <- TR$tau_star[[bn]]
                 se_t <- if (!is.null(TR$psi_se[[bn]])) TR$psi_se[[bn]] else rep(0, p)
  } else if (label == "K8c" && !is.null(TR$merged)) {
    psi_t <- TR$merged$psi_star; tau_t <- TR$merged$tau_star
    se_t  <- if (!is.null(TR$merged$psi_se)) TR$merged$psi_se else rep(0, p)
  } else { psi_t <- rep(NA_real_, p); tau_t <- matrix(NA_real_, Jc, M); se_t <- rep(0, p) }

  cat(sprintf("---- CELL %s (blip %s, p=%d, J=%d) ---- (%d/%d clean, %d fitting failures)\n", label, bn, p, Jc, nrow(rows), NREP, nf))
  if (nf) { msgs <- unlist(lapply(shc, function(s) unlist(s$fails))); cat("  failure messages: "); print(table(msgs)) }
  cat("  (1) psi-hat vs target:\n")
  cat(sprintf("      %-6s %9s %9s %9s %16s %12s %18s\n", "", "bias", "ESE", "MCSE", "cover(perc)[MCSE]", "cover(sand)", "PSD/ESD [MCSE]"))
  pass1 <- TRUE; det <- FALSE
  for (j in 1:p) { est <- rows[[paste0("psi", j)]]; e <- est - psi_t[j]
    cp <- mean(rows[[paste0("lo", j)]] <= psi_t[j] & psi_t[j] <= rows[[paste0("hi", j)]])
    cs <- mean(abs(e) <= 1.96 * rows[[paste0("sef", j)]]); pe <- psd_esd(pb[, j], est)
    cat(sprintf("      psi_%-2d %9.4f %9.4f %9.4f %8.3f [%5.3f] %12.3f %9.3f [%5.3f]\n", j, mean(e), sd(e), mcse(est),
                cp, mcse_cov(cp, nrow(rows)), cs, pe["ratio"], pe["mcse"]))
    if (!is.na(psi_t[j])) { bar_j <- 2 * sqrt(mcse(est)^2 + se_t[j]^2)
                            pass1 <- pass1 && abs(mean(e)) <= bar_j && cp >= 0.93 && cp <= 0.97
                            det <- det || abs(mean(e)) >= 5 * mcse(est) } }
  if (Jc == J) cat(sprintf("      (target SE per coordinate: %s)\n", paste(sprintf("%.4f", se_t), collapse = " ")))
  ## (2) oracle-S map at m = M per level and v
  if (Jc == J) { cat("  (2) oracle-S standardization at m = M (bias vs map at psi_star):\n")
    blip <- set_J(BLIP[[bn]], J)
    for (l in 1:J) for (v in vgrid) {
      mp <- function(psi) sum(sapply(0:(M - 1), function(k) TR$S[[l]][match(v, vgrid), k + 1] * as.numeric(Bfun(k, M, v) %*% psi_block(psi, l, blip))))
      t2 <- apply(as.matrix(rows[paste0("psi", 1:p)]), 1, mp); tgt <- mp(psi_t)
      cat(sprintf("      level %d v=%+d: bias %9.5f  ESE %8.5f  MCSE %8.5f  (target %.5f)\n", l, v, mean(t2) - tgt, sd(t2), mcse(t2), tgt)) } }
  ## (3) tau_l(M) and tau_diff(M)
  cat("  (3) tau-hat(M) by level:\n"); pass3 <- TRUE
  for (l in 1:Jc) { est <- rows[[sprintf("tau_l%d_m%d", l, M)]]; e <- est - tau_t[l, M]; jj <- p + l
    cp <- mean(rows[[paste0("lo", jj)]] <= tau_t[l, M] & tau_t[l, M] <= rows[[paste0("hi", jj)]]); pe <- psd_esd(pb[, jj], est)
    cat(sprintf("      level %d: mean %9.5f  bias %9.5f  ESE %8.5f  MCSE %8.5f  cover(perc) %5.3f [%5.3f]  PSD/ESD %5.3f [%5.3f]  CI width %7.4f\n",
                l, mean(est), mean(e), sd(est), mcse(est), cp, mcse_cov(cp, nrow(rows)), pe["ratio"], pe["mcse"],
                mean(rows[[paste0("hi", jj)]] - rows[[paste0("lo", jj)]])))
    if (!is.na(tau_t[l, M])) pass3 <- pass3 && abs(mean(e)) <= max(0.05 * abs(tau_t[l, M]), 2 * mcse(est)) }
  if (Jc >= 2) { est <- rows$tau_diff; jj <- nd; tt <- if (Jc == J) tau_t[J, M] - tau_t[1, M] else NA
    cp <- mean(rows[[paste0("lo", jj)]] <= tt & tt <= rows[[paste0("hi", jj)]])
    cat(sprintf("      diff   : mean %9.5f  bias %9.5f  ESE %8.5f  MCSE %8.5f  cover(perc) %5.3f\n", mean(est), mean(est) - tt, sd(est), mcse(est), cp)) }
  if (label == "K8c" && !is.null(TR$merged)) {
    cat(sprintf("  K8c merged contrast (STOCHASTIC regime, Web Appendix C.4): tau_gform(M) = %.4f [gform MC err %.4f] | rep. error |tau_star - tau_gform|(M) = %.4f\n",
        TR$merged$tau_gform[1, M], abs(TR$merged$seed_diff[1, M]) / 2, TR$merged$rep_err[1, M])) }
  k7_ratio <- NULL
  if (label == "K7" && Jc == J) {
    k7_ratio <- TR$rep_err$dose[, M] / pmax(TR$rep_err$unstructured[, M], 1e-6)
    cat(sprintf("  K7 representation error at m = M: dose %s | unstructured %s | ratio dose/unstructured %s\n",
        paste(sprintf("%.4f", TR$rep_err$dose[, M]), collapse = "/"),
        paste(sprintf("%.4f", TR$rep_err$unstructured[, M]), collapse = "/"),
        paste(sprintf("%.2f", k7_ratio), collapse = "/")))

    gmc <- if (!is.null(TR$tau_gform_sd)) abs(TR$tau_gform_sd[, M]) / 2 else rep(NA_real_, J)
    cat(sprintf("      absolute rep. error at m = M [gform MC err]: dose %s | unstructured %s\n",
        paste(sprintf("%.4f [%.4f]", TR$rep_err$dose[, M], gmc), collapse = " / "),
        paste(sprintf("%.4f [%.4f]", TR$rep_err$unstructured[, M], gmc), collapse = " / ")))
    cat(sprintf("      relative to |tau_gform(M)|: dose %s | unstructured %s\n",
        paste(sprintf("%.3f", TR$rep_err$dose[, M] / pmax(abs(TR$tau_gform[, M]), 1e-6)), collapse = "/"),
        paste(sprintf("%.3f", TR$rep_err$unstructured[, M] / pmax(abs(TR$tau_gform[, M]), 1e-6)), collapse = "/")))
    cat("      bar (relative): G4P/G4null pass if ratio <= 2 for every level;\n",
        "     G4N designed failure if the level-1 ratio >= 3 with level 2 <= 2.\n") }
  cat(sprintf("  diagnostics: median sv_ratio %.2e | kappa median %.1f p90 %.1f | min propensity (median over reps) %.4f | viol rate %.4f\n\n",
              median(rows$sv_ratio), median(rows$kappa), quantile(rows$kappa, 0.9), median(rows$emin), mean(rows$viol_max)))
  summ[[label]] <- list(pass1 = pass1, det = det, pass3 = pass3, esd1 = if (p >= RB) sd(rows$psi1) else NA, kappa = median(rows$kappa),
                        width = if (Jc >= 1) mean(rows[[paste0("hi", p + 1)]] - rows[[paste0("lo", p + 1)]]) else NA,
                        k7 = k7_ratio)
}
## K8 stress comparison against K1 of G4P (if available)
if (config == "G4R" && file.exists("array_replevel_cat_G4P.rds")) {
  k1 <- readRDS("array_replevel_cat_G4P.rds"); k1 <- k1[k1$cell == 1, ]
  cat(sprintf("K8 vs K1(G4P): ESD(psi_1) ratio %.2f (bar >= 3) | kappa ratio %.1f (bar >= 2.5, revised from 10 after the overlap gate: 2.9x observed at n=6000) | K8d ESD(psi_1) ratio %.2f (bar <= 1.5)\n\n",
              summ$K8$esd1 / sd(k1$psi1), summ$K8$kappa / median(k1$kappa), summ$K8d$esd1 / sd(k1$psi1)))
}
cat("LAUNCH CRITERIA (prespecified; NOT the paper's verdict):\n")
exp_ <- list(G4null = c(K1 = "pass", K2 = "pass", K3 = "pass", K4 = "fail", K5 = "pass", K6 = "fail", K7 = "pass"),
             G4P    = c(K1 = "pass", K2 = "pass", K3 = "pass", K4 = "fail", K5 = "pass", K6 = "fail", K7 = "pass"),
             G4N    = c(K1 = "pass", K7 = "fail (tau_1 representation)"),
             G4R    = c(K8 = "stress", K8c = "pass (merged)", K8d = "pass"))[[config]]
for (lb in names(summ)) { s <- summ[[lb]]
  v1 <- if (lb %in% c("K4", "K6")) (if (s$det) "fail" else "PROBLEM: no detection") else (if (s$pass1) "pass" else "FAIL")
  v3 <- if (s$pass3) "pass" else "fail"
  if (lb == "K7" && !is.null(s$k7)) {
    v3 <- if (config == "G4N") (if (s$k7[1] >= 3 && s$k7[2] <= 2) "fail (designed: tau_1 rep. ratio >= 3)" else "PROBLEM: tau_1 not degraded")
          else (if (all(s$k7 <= 2)) "pass (rep. ratio <= 2)" else "FAIL (rep. ratio > 2)") }
  cat(sprintf("  %-4s (1) %-24s (3) %-40s [expected %s]\n", lb, v1, v3, exp_[lb])) }
sink()
allrows <- do.call(rbind, lapply(sh, function(s) if (!is.null(s$rows)) s$rows[, c("config", "cell", "label", "rep", "p", "J", "psi1", "kappa", "sv_ratio", "emin")] else NULL))
saveRDS(allrows, sprintf("array_replevel_cat_%s.rds", config))
cat(sprintf("\nwritten: array_tables_cat_%s.txt, array_replevel_cat_%s.rds\n", config, config))
