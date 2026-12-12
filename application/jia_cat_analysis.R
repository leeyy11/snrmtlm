## ============================================================================
## jia_cat_analysis.R -- three-level secondary analysis: checks the
## prespecified 5% taper threshold, then fits the unstructured level-specific
## blip with S full-refit posterior bootstrap draws. Reports the marginal
## contrasts tau_1(m) (taper vs stop), tau_2(m) (continue vs stop) and
## tau_2(m) - tau_1(m), conditional contrasts over disease duration,
## sandwich SEs, and overlap and conditioning diagnostics.
##   Usage: Rscript jia_cat_analysis.R [d_file] [tag]
##   Reads jia_d.rds and jia_cat_d.rds; writes jia_cat_results<tag>.txt/.rds.
## ============================================================================
t_start <- Sys.time()
if (!exists("JIA"))     source("jia_config.R")
if (!exists("JIA_CAT")) source("jia_cat_config.R")
source("obs_pipeline.R"); source("cat_pipeline.R")
source("jia_adapter.R")
dbin <- readRDS("jia_d.rds")
jia_bind(dbin)                                  
source("jia_cat_adapter.R")

args  <- if (exists("JIA_CAT_ARGS")) JIA_CAT_ARGS else commandArgs(trailingOnly = TRUE)
dfile <- if (length(args) >= 1) args[1] else JIA_CAT$d_file
tag   <- if (length(args) >= 2) paste0("_", args[2]) else ""
d <- readRDS(dfile)
jia_cat_bind(d, JIA, JIA_CAT)
n <- d$n; S <- JIA_CAT$S; len <- JIA$int_months

## ---- the pre-specified 5% gate ------------------------------------------------
share <- if (JIA_CAT$rule5_denom == "active") d$taper_share_active else d$taper_share_all
if (share < JIA_CAT$rule5_min && !isTRUE(JIA_CAT$force_run))
  stop(sprintf(paste0("taper share %.3f < %.2f: the pre-specified 5%% rule FAILS, so the ",
       "secondary analysis is not reported (the binary primary stands). ",
       "JIA_CAT$force_run = TRUE exists for exploration only."), share, JIA_CAT$rule5_min))

## ---- one full analysis at weights W --------------------------------------------
analyze_jia_cat <- function(d, W) {
  blip <- set_J(BLIP$unstructured, d$J)
  e   <- fit_e_jia(d, W, JIA_CAT)
  K   <- fit_K_cat(d, W, "correct")
  ice <- qfix_ICE_cat(d, W, fit_ICE_cat(d, W, "correct", blip), "correct", blip)
  as_ <- assemble_cat(d, W, e, K, ice, blip, aug = "assembled", centre = "ICE")
  psi <- solve_psi_cat(as_, d$n)
  rc  <- route_c_cat(mu0_of(ice, psi), psi, d$V0, W, blip)
  tv  <- lapply(rc$tauL0, function(tl) as.numeric(vsmooth(tl, d$V0, W, d$vgrid_std)))
  list(psi = psi, tau = rc$tau, viol = rc$viol, tauv = tv, as = as_, e = e,
       K = K, sv = svd(as_$M)$d, p = blip$RBc)
}

cat(sprintf(">>> JIA three-level SECONDARY analysis | %s on %s + %s | n=%d, M=%d x %dmo, S=%d | %s\n",
            CAT_VERSION, PIPE_VERSION, JIA_CAT_ADAPTER_VERSION, n, M, len, S, format(Sys.time())))
pt <- analyze_jia_cat(d, rep(1, n))
Vf <- sandwich_fixed_cat(pt$as, pt$psi, n)
nv <- length(pt$tauv[[1]])

## draw vector: psi (p), tau_taper(1..M), tau_continue(1..M), diff(1..M),
## tau(M; v) per level at the vgrid
dv <- function(a) c(a$psi, a$tau[1, ], a$tau[2, ], a$tau[2, ] - a$tau[1, ], a$tauv[[1]], a$tauv[[2]])
pv <- dv(pt); npar <- length(pv)
LBL <- c(paste0("psi_", 1:pt$p), paste0("tau1_m", 1:M), paste0("tau2_m", 1:M),
         paste0("taudiff_m", 1:M), paste0("tauv1_", 1:nv), paste0("tauv2_", 1:nv))
stopifnot(length(LBL) == npar)

## ---- S full-refit Dirichlet draws ----------------------------------------------
set.seed(20261103)
draws <- matrix(NA_real_, npar, S); nfail <- 0L
for (s in 1:S) {
  w <- rgamma(n, 1); w <- w / mean(w)
  z <- tryCatch(dv(analyze_jia_cat(d, w)), error = function(e) NULL)
  if (is.null(z)) nfail <- nfail + 1L else draws[, s] <- z
  if (s %% 25 == 0) cat(sprintf("  draw %d / %d  (%d failed)  %s\n", s, S, nfail, format(Sys.time(), "%H:%M")))
}
draws <- draws[, colSums(is.na(draws)) == 0, drop = FALSE]
lo <- apply(draws, 1, quantile, 0.025); hi <- apply(draws, 1, quantile, 0.975)

## ---- per-level overlap among the ACTIVE rows ------------------------------------
ovl <- lapply(0:(M - 1), function(k) {
  act <- pt$e$act_rows[[k + 1]]
  if (!length(act)) return(NULL)
  E <- pt$e$ehat[[k + 1]][act, , drop = FALSE]
  data.frame(k = k, n_active = length(act),
             min_tap = min(E[, 1]), q01_tap = quantile(E[, 1], .01), q99_tap = quantile(E[, 1], .99),
             min_con = min(E[, 2]), q01_con = quantile(E[, 2], .01), q99_con = quantile(E[, 2], .99)) })
ovl <- do.call(rbind, ovl)

## ---- report ----------------------------------------------------------------------
idx <- function(nm) match(nm, LBL)
out <- sprintf("%s%s.txt", JIA_CAT$out_stub, tag)
sink(out, split = TRUE)
cat("==============================================================================\n")
cat(sprintf("JIA SNRMTLM THREE-LEVEL SECONDARY ANALYSIS (supplement) | %s\n", format(Sys.time())))
cat(sprintf("%s on %s + %s | n = %d | grid %d x %dmo | S = %d (%d failed)\n",
            CAT_VERSION, PIPE_VERSION, JIA_CAT_ADAPTER_VERSION, n, M, len, ncol(draws) + 0L, nfail))
cat("coding: 0 = stop (reference, ABSORBING), 1 = taper, 2 = continue; route of stop = evtap in H_k\n")
cat(sprintf("propensity on the feasible choice set (%s); ehat = 0 for prior stoppers\n", pt$e$route))
if (!isTRUE(JIA_CAT$taper_to_continue))
  cat(sprintf("structural zero taper -> continue: A(taper) = {stop, taper}; %s recorded continue decision(s) after a taper recoded as continued taper at preparation\n",
              if (!is.null(d$n_recode)) as.character(d$n_recode) else "(rerun jia_cat_prepare.R)"))
if (!is.null(pt$e$note)) cat("NOTE:", pt$e$note, "\n")
cat(sprintf("the 5%% rule: taper = %.1f%% of person-decisions (%s denominator) -- %s\n",
            100 * share, JIA_CAT$rule5_denom, if (share >= JIA_CAT$rule5_min) "CLEARS" else "FORCED RUN"))
cat(sprintf("V0 = %s (standardized); blip: unstructured, p = %d\n\n", JIA$v0_col, pt$p))

cat("psi-hat (level-specific blip; percentile 95% CI; sandwich SE = labeled diagnostic)\n")
cat("  [taper block 1-3, continue block 4-6; basis s(1, s, V0)]\n")
for (j in 1:pt$p)
  cat(sprintf("  psi_%d  %8.4f  [%8.4f, %8.4f]   (sand SE %7.4f)\n",
              j, pv[j], lo[j], hi[j], sqrt(diag(Vf))[j]))

for (l in 1:2) {
  nm <- c("ALWAYS-TAPER", "ALWAYS-CONTINUE")[l]
  cat(sprintf("\ntau_%d-hat(m): RMTL difference, %s minus stop-at-baseline\n", l, nm))
  cat("  (interval units; x", len, "for months; negative = that regime reduces time lost to flare)\n")
  for (m in 1:M) { i <- idx(sprintf("tau%d_m%d", l, m))
    cat(sprintf("  m=%d (%2d mo)  %8.4f  [%8.4f, %8.4f]  = %7.2f months [%6.2f, %6.2f]\n",
        m, m * len, pv[i], lo[i], hi[i], len * pv[i], len * lo[i], len * hi[i])) }
}
cat("\ntau_2 - tau_1 (continue vs taper, by differencing the shared stop anchor):\n")
for (m in 1:M) { i <- idx(sprintf("taudiff_m%d", m))
  cat(sprintf("  m=%d (%2d mo)  %8.4f  [%8.4f, %8.4f]  = %7.2f months [%6.2f, %6.2f]\n",
      m, m * len, pv[i], lo[i], hi[i], len * pv[i], len * lo[i], len * hi[i])) }


nvv <- length(d$vgrid_raw)
vsel <- if (nv == M * nvv) (M - 1) * nvv + seq_len(nvv) else seq_len(min(nv, nvv))
cat(sprintf("\ntau-hat(M; v) at %s = %s (raw):\n", JIA$v0_col,
            paste(sprintf("%.1f", d$vgrid_raw), collapse = ", ")))
for (l in 1:2) for (vj in seq_along(vsel)) { i <- idx(sprintf("tauv%d_%d", l, vsel[vj]))
  cat(sprintf("  level %d (%s), v = %6.1f:  %8.4f  [%8.4f, %8.4f]\n",
      l, c("taper", "continue")[l], d$vgrid_raw[vj], pv[i], lo[i], hi[i])) }

cat("\nDIAGNOSTICS\n")
cat(sprintf("  Jacobian sv ratio (min/max): %.3e   condition number: %.0f\n",
            min(pt$sv) / max(pt$sv), max(pt$sv) / min(pt$sv)))
cat(sprintf("  pre-projection violation rate by level: %s\n",
            paste(sprintf("%.3f", pt$viol), collapse = ", ")))
cat("  per-(k, level) decision counts (from jia_cat_audit.txt):\n")
print(d$counts_k)
cat("  e-hat overlap among the ACTIVE person-decisions (per level, by k):\n")
print(ovl, row.names = FALSE, digits = 3)
cat("  observed transition matrix:\n"); print(d$trans)
cat("==============================================================================\n")
sink()

saveRDS(list(point = list(psi = pt$psi, tau = pt$tau, tauv = pt$tauv, viol = pt$viol),
             labels = LBL, pv = pv, lo = lo, hi = hi, draws = draws, nfail = nfail,
             se_fixed = sqrt(diag(Vf)), sv = pt$sv, overlap = ovl,
             counts_k = d$counts_k, trans = d$trans, taper_share = share,
             bases = list(e = pt$e$basis, K = KBASIS_JIA, s1 = S1_JIA, s2 = S2_JIA),
             cfg = JIA, cfg3 = JIA_CAT, versions = c(CAT_VERSION, PIPE_VERSION, JIA_CAT_ADAPTER_VERSION),
             stamp = Sys.time()),
        sprintf("%s%s.rds", JIA_CAT$out_stub, tag))
cat(sprintf("\nwritten: %s%s.{txt,rds} | wall time %.1f min\n", JIA_CAT$out_stub, tag,
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
