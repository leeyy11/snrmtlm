## ============================================================================
## jia_analysis.R -- primary analysis of the application: point estimates,
## S full-refit posterior bootstrap draws with 95% percentile intervals,
## nuisance-fixed sandwich SEs, the IPCW comparator, and overlap and
## conditioning diagnostics.
##   Usage: Rscript jia_analysis.R [d_file] [tag]
##   Reads jia_d.rds (from jia_prepare.R); writes jia_results<tag>.txt and
##   jia_results<tag>.rds.
## ============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (exists("JIA_ARGS")) args <- JIA_ARGS     
d_file <- if (length(args) >= 1) args[1] else "jia_d.rds"
tag    <- if (length(args) >= 2) paste0("_", args[2]) else ""

source("obs_pipeline.R")
if (isTRUE(get0("JIA_OVERRIDE", ifnotfound = FALSE))) {
  stopifnot(exists("JIA")); JIA_OVERRIDE <- FALSE
  cat(">>> jia_analysis: using the DRIVER-SUPPLIED config (override flag consumed)\n")
} else {
  if (exists("JIA")) rm(JIA)
  source("jia_config.R")
}
source("jia_adapter.R")                                 
d <- readRDS(d_file); cfg <- JIA


# if (is.null(d$cfg_snapshot)) stop("jia_d.rds predates the provenance rule -- rerun jia_prepare.R")
# chk <- c(M = identical(d$cfg_snapshot$M, cfg$M),
#          int = identical(d$cfg_snapshot$int_months, cfg$int_months),
#          tv = identical(d$cfg_snapshot$tv_cols, cfg$tv_cols),
#          base = identical(d$cfg_snapshot$base_cols, cfg$base_cols),
#          treat = identical(d$cfg_snapshot$treat_levels_one, cfg$treat_levels_one) &&
#                  identical(d$cfg_snapshot$treat_levels_zero, cfg$treat_levels_zero),
#          v0 = identical(d$cfg_snapshot$v0_col, cfg$v0_col))
# if (!all(chk)) stop("jia_d.rds was built under a DIFFERENT config (mismatch: ",
#                     paste(names(chk)[!chk], collapse = ", "), ") -- rerun jia_prepare.R first")

jia_bind(d, cfg)
stopifnot(M == d$M, exists("ADAPTER_VERSION"))

if (is.null(cfg$ridge_eps)) stop("config has no ridge_eps -- add it to jia_config.R")
RIDGE_EPS <- cfg$ridge_eps
cat("================ RUN PROVENANCE ================\n")
cat(sprintf("  pipeline %s | adapter %s | config M=%d x %d mo | d built %s\n",
            PIPE_VERSION, ADAPTER_VERSION, cfg$M, cfg$int_months, format(d$made)))
cat(sprintf("  tv_cols : %s\n  base    : %s\n", paste(cfg$tv_cols, collapse = ", "),
            paste(cfg$base_cols, collapse = ", ")))
cat(sprintf("  basis_e : %s\n  basis_K : %s\n", cfg$basis_e, cfg$basis_K))
cat(sprintf("  ridge   : Sigma_psi^-1 = %.0e I  (%s)\n", RIDGE_EPS, if (RIDGE_EPS <= 1e-4) "negligible, primary" else "SENSITIVITY: former 100 I prior"))
cat(sprintf("  S=%d seed=%d | A=1: %s | A=0: %s | V0=%s\n", cfg$S, cfg$seed,
            paste(cfg$treat_levels_one, collapse = "/"), paste(cfg$treat_levels_zero, collapse = "/"), cfg$v0_col))
cat("=================================================\n")
cat(sprintf(">>> JIA analysis | PIPE_VERSION %s | n=%d, M=%d x %d months, S=%d | %s\n",
            PIPE_VERSION, d$n, M, d$int_months, cfg$S, format(Sys.time())))

## v-grid: raw units -> standardized V0
vg_raw <- if (is.null(cfg$vgrid_raw)) unname(quantile(d$v0_raw, c(.10, .50, .90))) else cfg$vgrid_raw
vg_std <- (vg_raw - d$v0_center) / d$v0_scale
nv <- length(vg_std)

## ---- point estimate -----------------------------------------------------------
W1 <- rep(1, d$n)
pt <- analyze(d, W1, JIA_CELL, vgrid = vg_std)
Vf <- sandwich_fixed(pt$as, pt$psi, d$n)
e_pt <- fit_e(d, W1, "correct"); K_pt <- fit_K(d, W1, "correct")   # refit once for diagnostics

## ---- posterior bootstrap --------------------------------------------------------
set.seed(cfg$seed)
nfail <- 0L; draws <- vector("list", cfg$S)
t0 <- Sys.time()
for (s in seq_len(cfg$S)) {
  w <- rgamma(d$n, 1); w <- w / mean(w)
  a <- tryCatch(analyze(d, w, JIA_CELL, vgrid = vg_std), error = function(e) e)
  if (inherits(a, "error")) { nfail <- nfail + 1L
    cat(sprintf("  draw %d FAILED: %s\n", s, conditionMessage(a))); next }
  draws[[s]] <- c(a$psi, a$tau, as.vector(a$tauv), a$psi_hsm)
  if (s %% 50 == 0) cat(sprintf("  draw %d/%d (%.1f min)\n", s, cfg$S,
      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
dm <- do.call(rbind, draws)
colnames(dm) <- c(paste0("psi", 1:RB), paste0("tau", 1:M),
                  as.vector(outer(seq_len(nv), 1:M, function(v, m) sprintf("tauv_v%d_m%d", v, m))),
                  paste0("psi_hsm", 1:RB))
qlo <- apply(dm, 2, quantile, .025); qhi <- apply(dm, 2, quantile, .975)
if (nfail > 0) cat(sprintf("NOTE: %d of %d draws failed and are excluded -- report this count.\n", nfail, cfg$S))

## ---- diagnostics ----------------------------------------------------------------
ov <- t(sapply(0:(M-1), function(k) { ok <- obsK(d, k)
  on <- if (k > 0) ok & (Aat(d, k-1) == 1) else ok
  eh <- e_pt$ehat[which(on), k+1]
  c(k = k, n_cont = sum(on), n_stop0 = sum(ok & !on), min = min(eh), q01 = quantile(eh, .01),
    q99 = quantile(eh, .99), max = max(eh), n_lt05 = sum(eh < .05), n_gt95 = sum(eh > .95)) }))
K0M <- Kpath(K_pt, 0, M)[obsK(d, 0)]

## ---- report ---------------------------------------------------------------------
fmt <- function(x) sprintf("%8.4f", x)
sink(sprintf("jia_results%s.txt", tag), split = TRUE)
cat("==============================================================================\n")
cat(sprintf("JIA SNRMTLM application | %s | PIPE %s | n=%d | grid %dx%dmo | S=%d (%d failed)\n",
            format(Sys.time()), PIPE_VERSION, d$n, M, d$int_months, cfg$S, nfail))
cat(sprintf("A=1: %s | A=0: %s | V0 = %s (standardized)\n\n",
            paste(cfg$treat_levels_one, collapse = "/"), paste(cfg$treat_levels_zero, collapse = "/"), cfg$v0_col))
cat("psi-hat (blip parameters; percentile 95% CI; sandwich SE = labeled diagnostic)\n")
for (j in 1:RB)
  cat(sprintf("  psi_%d  %s  [%s, %s]   (sand SE %s)\n", j, fmt(pt$psi[j]),
              fmt(qlo[j]), fmt(qhi[j]), fmt(sqrt(diag(Vf))[j])))
cat("\ntau-hat(m): RMTL difference, always-continue minus stop-at-baseline\n")
cat("  (interval units; x", d$int_months, "for months; negative = continuing adalimumab reduces time lost to flare)\n")
for (m in 1:M) { i <- RB + m
  cat(sprintf("  m=%d (%2d mo)  %s  [%s, %s]   = %7.2f months [%6.2f, %6.2f]\n",
      m, m * d$int_months, fmt(pt$tau[m]), fmt(qlo[i]), fmt(qhi[i]),
      pt$tau[m] * d$int_months, qlo[i] * d$int_months, qhi[i] * d$int_months)) }
cat(sprintf("\ntau-hat(M; v) at %s = %s (raw units):\n", cfg$v0_col,
            paste(sprintf("%.1f", vg_raw), collapse = ", ")))
for (v in seq_len(nv)) { i <- RB + M + v + nv * (M - 1)
  cat(sprintf("  v=%6.1f  %s  [%s, %s]   Delta(M;v) = %s\n", vg_raw[v], fmt(pt$tauv[v, M]),
              fmt(qlo[i]), fmt(qhi[i]), fmt(pt$tauv[v, M] - pt$tau[M]))) }
cat("\nIPCW comparator at the same basis (aug off, no centering), percentile CI:\n")
for (j in 1:RB) { i <- RB + M + nv * M + j
  cat(sprintf("  psi_hsm_%d  %s  [%s, %s]\n", j, fmt(pt$psi_hsm[j]), fmt(qlo[i]), fmt(qhi[i]))) }
cat("\nDIAGNOSTICS\n")
svr <- min(pt$sv) / max(pt$sv)
cat(sprintf("  Jacobian sv ratio (min/max): %.3e%s\n", svr,
            if (svr < 1e-4) "  << NEAR-DEGENERATE: stop and review basis/grid" else ""))
cat(sprintf("  pre-projection violation rate: %.3f (blip-misspecification diagnostic)\n", pt$viol))
cat(sprintf("  K-hat_0(M) among baseline at-risk: min %.3f, 1st pct %.3f\n", min(K0M), quantile(K0M, .01)))
stp <- sapply(0:(M-1), function(k) { ok <- obsK(d, k)
  on <- if (k > 0) ok & (Aat(d, k-1) == 1) else ok
  c(on = sum(on), stops = sum(d$A[which(on), k+1] == 0L)) })
cat("  stops per window (continuers at k-1 -> A_k = 0; where psi is identified):\n")
cat(sprintf("    k:        %s\n", paste(sprintf("%6d", 0:(M-1)), collapse = "")))
cat(sprintf("    on drug:  %s\n", paste(sprintf("%6d", stp[1, ]), collapse = "")))
cat(sprintf("    stops:    %s\n", paste(sprintf("%6d", stp[2, ]), collapse = "")))
cat("  e-hat overlap AMONG CONTINUERS at k-1 (where the propensity is fitted);\n")
cat("  stoppers(e=0) = prior stoppers, e-hat = 0 by structure, contribute 0 to the estimating function:\n")
cat(sprintf("   %2s %7s %12s %8s %8s %8s %8s %7s %7s\n", "k","n_cont","stoppers(e=0)","min","q01","q99","max","n<.05","n>.95"))
for (r in seq_len(nrow(ov)))
  cat(sprintf("   %2d %7d %12d %8.3f %8.3f %8.3f %8.3f %7d %7d\n", ov[r,1], ov[r,2], ov[r,3],
              ov[r,4], ov[r,5], ov[r,6], ov[r,7], ov[r,8], ov[r,9]))
cat("==============================================================================\n")
sink()

saveRDS(list(point = pt, sand = Vf, draws = dm, lo = qlo, hi = qhi, nfail = nfail,
             vg_raw = vg_raw, vg_std = vg_std, overlap = ov, K0M_summ = summary(K0M),
             cfg = cfg, pipe = PIPE_VERSION, d_file = d_file, stamp = Sys.time()),
        sprintf("jia_results%s.rds", tag))
cat(sprintf("\nwritten: jia_results%s.rds, jia_results%s.txt\n", tag, tag))
