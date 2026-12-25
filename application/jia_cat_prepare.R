## ============================================================================
## jia_cat_prepare.R -- builds jia_cat_d.rds and jia_cat_audit.txt for the
## three-level analysis from jia_d.rds and the analytic file. The grid, T/C,
## covariates and V_0 are taken from the binary object; the script checks
## subject alignment, agreement with the binary coding, that there is no
## restart after stopping, and the 5% taper rule.
##   Usage: Rscript jia_cat_prepare.R        (after jia_prepare.R)
## ============================================================================
if (!exists("JIA"))     source("jia_config.R")
if (!exists("JIA_CAT")) source("jia_cat_config.R")
cfg <- JIA; cfg3 <- JIA_CAT

## ---- the binary object ----------------------------------------------
d <- readRDS("jia_d.rds")
need <- c("A", "T", "C", "V0", "n")
if (!all(need %in% names(d)))
  stop("jia_d.rds is missing field(s) ", paste(setdiff(need, names(d)), collapse = ", "),
       " -- its fields are: ", paste(names(d), collapse = ", "),
       "")
M_J <- ncol(d$A); len <- cfg$int_months
stopifnot(M_J == as.integer(cfg$M), nrow(d$A) == d$n)

## ---- analytic file ------------------------------------------------------------
raw <- if (grepl("\\.rds$", cfg$input_file)) readRDS(cfg$input_file) else
       read.csv(cfg$input_file, stringsAsFactors = FALSE)
for (cl in c(cfg$id_col, cfg$time_col, cfg$treat_col, cfg$v0_col))
  if (!cl %in% names(raw)) stop("analytic file has no column '", cl, "'")

lv <- as.character(raw[[cfg$treat_col]])
known <- c(cfg3$lev_continue, cfg3$lev_taper, cfg3$lev_stop)
if (!all(lv %in% known))
  stop("unrecognized dose_decision level(s): ",
       paste(setdiff(unique(lv), known), collapse = ", "),
       "\nobserved levels: ", paste(unique(lv), collapse = ", "),
       "\nfix lev_continue / lev_taper / lev_stop in jia_cat_config.R")
raw$code3 <- ifelse(lv %in% cfg3$lev_stop, 0L, ifelse(lv == cfg3$lev_taper, 1L, 2L))

## ---- check (a): subject order + V0 standardization reproduce d$V0 -------------
first_vals <- function(ids) vapply(ids, function(i) {
  rr <- raw[raw[[cfg$id_col]] == i, ]; rr[[cfg$v0_col]][which.min(rr[[cfg$time_col]])] },
  numeric(1))
cand <- list(appearance = unique(raw[[cfg$id_col]]),
             sorted     = sort(unique(raw[[cfg$id_col]])))
ids <- NULL; v0raw <- NULL; sd_used <- NA_character_
for (nmo in names(cand)) {
  io <- cand[[nmo]]; if (length(io) != d$n) next
  v  <- first_vals(io)
  for (nms in c("n-1", "n")) {
    s  <- if (nms == "n-1") sd(v) else sd(v) * sqrt((length(v) - 1) / length(v))
    vs <- (v - mean(v)) / s
    if (max(abs(vs - d$V0)) < 1e-6) { ids <- io; v0raw <- v
      sd_used <- nms; order_used <- nmo; break }
  }
  if (!is.null(ids)) break
}
if (is.null(ids))
  stop("could not reproduce d$V0 from the analytic ", cfg$v0_col,
       " under appearance/sorted subject order and n / n-1 SD -- jia_prepare.R",
       " standardizes V0 differently; see",
       " str(readRDS('jia_d.rds'), max.level = 1).")
cat(sprintf("V0 check PASSED: subject order = %s, SD denominator = %s\n", order_used, sd_used))
sdv <- if (sd_used == "n-1") sd(v0raw) else sd(v0raw) * sqrt((d$n - 1) / d$n)
std <- function(x) (x - mean(v0raw)) / sdv

## ---- re-grid ONLY the treatment to three levels --------------------------------
rule_fw <- if (is.null(cfg$flare_window_rule)) "last_in_window" else cfg$flare_window_rule
stopifnot(rule_fw %in% c("last_in_window", "before_flare", "strictly_before_flare"), cfg$flare_col %in% names(raw))
flr <- raw[[cfg$flare_col]]; tmr <- raw[[cfg$time_col]]
raw <- raw[switch(rule_fw,
  last_in_window        = rep(TRUE, nrow(raw)),
  before_flare          = is.na(flr) | tmr <= flr,
  strictly_before_flare = is.na(flr) | tmr < flr | tmr == 0), ]
A3 <- matrix(NA_integer_, d$n, M_J)
sp <- split(raw[, c(cfg$time_col, "code3")], raw[[cfg$id_col]])
for (i in seq_len(d$n)) {
  rr <- sp[[as.character(ids[i])]]
  rr <- rr[order(rr[[cfg$time_col]]), ]
  wn <- floor(rr[[cfg$time_col]] / len)
  last <- NA_integer_
  for (k in 0:(M_J - 1)) {
    inw <- which(wn == k)
    if (length(inw)) last <- rr$code3[inw[length(inw)]]
    A3[i, k + 1] <- last
  }
}

obsmask <- !is.na(d$A)
nohist  <- which(obsmask & is.na(A3), arr.ind = TRUE)
if (nrow(nohist))
  stop("no visit and no LOCF source for ", nrow(nohist), " observed person-decision(s), first: id ",
       ids[nohist[1, 1]], ", k = ", nohist[1, 2] - 1)
A3[!obsmask] <- NA_integer_

## ---- check (b): collapsed re-grid == production binary A, cell by cell --------
bad <- which(obsmask & ((A3 > 0) != (d$A == 1)), arr.ind = TRUE)
if (nrow(bad)) {
  cat("RE-GRID DISAGREES WITH THE PRODUCTION BINARY A at", nrow(bad), "cells; first 10:\n")
  for (r in seq_len(min(10, nrow(bad))))
    cat(sprintf("  id %s  k = %d  regrid(3-level) = %d  binary A = %d\n",
        as.character(ids[bad[r, 1]]), bad[r, 2] - 1, A3[bad[r, 1], bad[r, 2]], d$A[bad[r, 1], bad[r, 2]]))
  stop("the window rule here differs from jia_prepare.R's -- do NOT proceed")
}
cat(sprintf("consistency check PASSED: 3-level re-grid collapses to the production binary A on all %d observed person-decisions\n",
            sum(obsmask)))

## ---- absorbing-stop check  -----------------------------------------------
restarts <- 0L
for (k in 1:(M_J - 1)) {
  ok <- obsmask[, k] & obsmask[, k + 1]
  restarts <- restarts + sum(ok & A3[, k] == 0L & A3[, k + 1] > 0L)
}
if (restarts > 0)
  stop(restarts, " stop -> active transition(s) observed: stop is NOT absorbing in this data; ",
       "the feasible-set formulation (Assumption S1, Web Appendix A.8) does not apply to this data as coded")

## ---- feasible-set ruling: taper -> continue is a STRUCTURAL ZERO ----------------
n_recode <- 0L; sub_recode <- integer(0)
if (!isTRUE(cfg3$taper_to_continue)) {
  for (i in seq_len(d$n)) {
    tapped <- FALSE
    for (k in 1:M_J) {
      a <- A3[i, k]; if (is.na(a)) next
      if (a == 1L) tapped <- TRUE
      else if (a == 2L && tapped) { A3[i, k] <- 1L
        n_recode <- n_recode + 1L; sub_recode <- union(sub_recode, i) }
    }
  }
}

## ---- route indicator ------------------
EV <- matrix(0L, d$n, M_J)
for (k in 1:(M_J - 1))
  EV[, k + 1] <- as.integer(EV[, k] | (!is.na(A3[, k]) & A3[, k] == 1L))

## ---- transition matrix, level counts, the 5% rule -------------------------------
lvl_nm <- c("stop", "taper", "continue")
trans <- matrix(0L, 3, 3, dimnames = list(from = lvl_nm, to = lvl_nm))
for (k in 1:(M_J - 1)) {
  ok <- which(obsmask[, k] & obsmask[, k + 1])
  for (r in ok) trans[A3[r, k] + 1, A3[r, k + 1] + 1] <- trans[A3[r, k] + 1, A3[r, k + 1] + 1] + 1L
}
state_at <- function(k) if (k == 0) rep(2L, d$n) else A3[, k]      
cnt <- t(vapply(0:(M_J - 1), function(k) {
  ok <- obsmask[, k + 1]
  c(at_risk = sum(ok), stop = sum(A3[ok, k + 1] == 0), taper = sum(A3[ok, k + 1] == 1),
    continue = sum(A3[ok, k + 1] == 2),
    active_state = sum(ok & !is.na(state_at(k)) & state_at(k) > 0)) },
  c(at_risk = 0, stop = 0, taper = 0, continue = 0, active_state = 0)))
n_obs    <- sum(cnt[, "at_risk"]); n_taper <- sum(cnt[, "taper"])
share_all    <- n_taper / n_obs
share_active <- n_taper / sum(cnt[, "active_state"])
share_gate   <- if (cfg3$rule5_denom == "active") share_active else share_all
verdict <- if (share_gate >= cfg3$rule5_min) "CLEARS" else "FAILS"


vg_raw <- as.numeric(quantile(v0raw, c(.10, .50, .90)))
vg_std <- std(vg_raw)

## ---- audit ----------------------------------------------------------------------
sink("jia_cat_audit.txt", split = TRUE)
cat(sprintf("JIA THREE-LEVEL (SECONDARY) DATA AUDIT | n = %d | grid %d x %d months | %s\n",
            d$n, M_J, len, format(Sys.time())))
cat(sprintf("coding: 0 = stop (reference, absorbing) <- {%s}; 1 = taper; 2 = continue\n",
            paste(cfg3$lev_stop, collapse = ", ")))
cat("route of a stop is HISTORY: evtap (ever tapered before k) carried in every regression basis\n\n")
cat(sprintf("%3s %8s %7s %7s %9s %8s\n", "k", "at_risk", "stop", "taper", "continue", "%taper"))
for (k in 0:(M_J - 1))
  cat(sprintf("%3d %8d %7d %7d %9d %8.1f\n", k, cnt[k + 1, 1], cnt[k + 1, 2], cnt[k + 1, 3],
              cnt[k + 1, 4], 100 * cnt[k + 1, 3] / cnt[k + 1, 1]))
cat(sprintf("\nTHE 5%% RULE: taper = %d of %d observed person-decisions = %.1f%% (active-rows denominator: %.1f%%)\n",
            n_taper, n_obs, 100 * share_all, 100 * share_active))
cat(sprintf("  gate uses the '%s' denominator: the rule %s (bar %.0f%%)\n",
            cfg3$rule5_denom, verdict, 100 * cfg3$rule5_min))
cat("\nobserved decision-to-decision transitions (consecutive observed pairs):\n")
print(trans)
cat(sprintf("\nstop -> active restarts: %d (stop is absorbing, as required)\n", restarts))
if (!isTRUE(cfg3$taper_to_continue)) {
  if (trans["taper", "continue"] > 0)
    stop("internal error: the structural-zero recode left taper -> continue transitions")
  cat(sprintf("feasible-set ruling: taper -> continue is a STRUCTURAL ZERO. %d recorded continue\ndecision(s) after a taper, in %d subject(s), recoded as continued taper (active vs\nstopped unchanged, so the binary primary analysis is untouched).\n",
              n_recode, length(sub_recode)))
} else if (trans["taper", "continue"] == 0)
  cat("NOTE: taper -> continue never observed. With taper_to_continue = TRUE the fit keeps the\n",
      "transition feasible (data decides); report this count with the audit.\n")
cat(sprintf("\never-tapered at final decision: %d subjects (%.1f%%)\n",
            sum(EV[, M_J]), 100 * mean(EV[, M_J])))
cat(sprintf("V0 = %s, vgrid (raw 10/50/90th pct): %.1f / %.1f / %.1f\n",
            cfg$v0_col, vg_raw[1], vg_raw[2], vg_raw[3]))
sink()

## ---- save -----------------------------------------------------------------------
d_cat <- d
d_cat$A <- A3; d_cat$J <- 2L; d_cat$EV <- EV
d_cat$taper_share_all <- share_all; d_cat$taper_share_active <- share_active
d_cat$n_recode <- n_recode; d_cat$sub_recode <- length(sub_recode)
d_cat$trans <- trans; d_cat$counts_k <- cnt
d_cat$vgrid_std <- vg_std; d_cat$vgrid_raw <- vg_raw
d_cat$ids <- ids; d_cat$fake <- isTRUE(d$fake)
saveRDS(d_cat, cfg3$d_file)
cat(sprintf("\nwritten: %s, jia_cat_audit.txt\n", cfg3$d_file))
if (verdict == "FAILS")
  cat("** the 5% rule FAILS: per the prespecified rule the secondary analysis is NOT reported;\n",
      "jia_cat_analysis.R will refuse to run (force_run exists for exploration only). **\n")
