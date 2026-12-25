## ============================================================================
## jia_prepare.R -- builds the analysis object jia_d.rds and the data audit
## jia_audit.txt from the analytic file, and stores the configuration used.
##   Usage: Rscript jia_prepare.R            (reads jia_config.R)
## Timeline coding (months -> intervals of length int_months):
##   decision k = 0..M-1 at month k*len; interval u = (u-1, u] in grid units.
##   Flare during (u-1, u]              -> T = u          (right-endpoint)
##   last seen at decision k, no flare  -> C = k          ("last seen at k")
##   tie rule: a flare in the interval after the last visit window is still
##   an observed failure iff T <= C + 1 (failure resolves first).
## Treatment recode: A_k = 1 if the dose decision is in treat_levels_one
##   (continue or taper), 0 if in treat_levels_zero (stop).
## ============================================================================
if (isTRUE(get0("JIA_OVERRIDE", ifnotfound = FALSE))) {
  stopifnot(exists("JIA")); JIA_OVERRIDE <- FALSE
  cat(">>> jia_prepare: using the DRIVER-SUPPLIED config (override flag consumed)\n")
} else {
  if (exists("JIA")) rm(JIA)
  source("jia_config.R")
}
cfg <- JIA
cat(sprintf(">>> jia_prepare | config M=%d x %d mo | tv: %s | base: %d cols | input %s | %s\n",
            cfg$M, cfg$int_months, paste(cfg$tv_cols, collapse = ","), length(cfg$base_cols),
            cfg$input_file, format(Sys.time())))
len <- cfg$int_months; M_J <- cfg$M

read_any <- function(p) { if (grepl("\\.rds$", p, TRUE)) readRDS(p)
  else read.csv(p, stringsAsFactors = FALSE) }
dat <- read_any(cfg$input_file)
need <- c(cfg$id_col, cfg$time_col, cfg$treat_col, cfg$flare_col, cfg$lastfu_col,
          cfg$v0_col, cfg$tv_cols, cfg$base_cols)
miss <- setdiff(need, names(dat))
if (length(miss)) stop("analytic file is missing columns: ", paste(miss, collapse = ", "),
                       "\n  (edit jia_config.R to the file's actual names)")

tr <- trimws(as.character(dat[[cfg$treat_col]]))
known <- c(cfg$treat_levels_one, cfg$treat_levels_zero)
bad <- setdiff(unique(tr[!is.na(tr)]), known)
if (length(bad)) stop("dose-decision values not covered by the config recode: ",
                      paste(sprintf("'%s'", bad), collapse = ", "),
                      "\n  observed levels: ", paste(sprintf("'%s'", sort(unique(tr))), collapse = ", "),
                      "\n  edit treat_levels_one / treat_levels_zero in jia_config.R")
dat$.A <- ifelse(tr %in% cfg$treat_levels_one, 1L,
          ifelse(tr %in% cfg$treat_levels_zero, 0L, NA_integer_))


ids <- unique(dat[[cfg$id_col]]); n <- length(ids)
sub1 <- dat[!duplicated(dat[[cfg$id_col]]), ]           
rownames(sub1) <- sub1[[cfg$id_col]]
fl  <- sub1[as.character(ids), cfg$flare_col]           
lfu <- sub1[as.character(ids), cfg$lastfu_col]
if (any(is.na(lfu))) stop("lastfu_months is NA for some subjects")
if (any(!is.na(fl) & fl <= 0)) stop("flare at or before baseline for some subjects (not eligible)")

Tg <- ifelse(is.na(fl), Inf, ceiling(fl / len))         
Tg[Tg > M_J] <- Inf                                     
Ck <- pmin(floor(lfu / len), M_J - 1)                   
rule_cf <- if (is.null(cfg$complete_rule)) "last_decision" else cfg$complete_rule
stopifnot(rule_cf %in% c("last_decision", "horizon"))
seen_end <- if (rule_cf == "horizon") lfu >= M_J * len else floor(lfu / len) >= M_J - 1
Cg <- ifelse(seen_end | (is.finite(Tg) & lfu >= (Tg - 1) * len), Inf, Ck)
Tobs <- ifelse(is.finite(Tg) & is.finite(Cg) & Tg > Cg + 1, Inf, Tg)   


rule_fw <- if (is.null(cfg$flare_window_rule)) "last_in_window" else cfg$flare_window_rule
stopifnot(rule_fw %in% c("last_in_window", "before_flare", "strictly_before_flare"))
flr <- dat[[cfg$flare_col]]; tmr <- dat[[cfg$time_col]]
keep_rec <- switch(rule_fw,
  last_in_window        = rep(TRUE, nrow(dat)),
  before_flare          = is.na(flr) | tmr <= flr,
  strictly_before_flare = is.na(flr) | tmr < flr | tmr == 0)
cat(sprintf(">>> flare_window_rule = %s: %d dose record(s) not used | complete_rule = %s: %d subject(s) with C = M-1\n",
            rule_fw, sum(!keep_rec), rule_cf, sum(Cg == M_J - 1)))
dat <- dat[keep_rec, ]
dat$.k <- floor(dat[[cfg$time_col]] / len)              
dat <- dat[dat$.k >= 0 & dat$.k <= M_J - 1, ]
ord <- order(dat[[cfg$id_col]], dat[[cfg$time_col]])
dat <- dat[ord, ]
key <- paste(dat[[cfg$id_col]], dat$.k)
dat <- dat[!duplicated(key, fromLast = TRUE), ]         

A  <- matrix(NA_integer_, n, M_J)
X  <- setNames(lapply(cfg$tv_cols, function(z) matrix(NA_real_, n, M_J)), cfg$tv_cols)
locf_used <- 0L
for (i in seq_len(n)) {
  di <- dat[dat[[cfg$id_col]] == ids[i], ]
  lastk <- -1L
  for (k in 0:(M_J - 1)) {
    under_fu <- (Tobs[i] > k) && (Cg[i] >= k)           
    if (!under_fu) next
    row <- di[di$.k == k, ]
    if (nrow(row) == 1) {
      A[i, k + 1] <- row$.A
      for (z in cfg$tv_cols) X[[z]][i, k + 1] <- row[[z]]
      lastk <- k
    } else {                                            
      if (lastk < 0 || (k - lastk) > cfg$locf_max_windows)
        stop(sprintf("subject %s: no visit in window %d and LOCF limit exceeded (last seen window %d)",
                     ids[i], k, lastk))
      A[i, k + 1] <- A[i, lastk + 1]
      for (z in cfg$tv_cols) X[[z]][i, k + 1] <- X[[z]][i, lastk + 1]
      locf_used <- locf_used + 1L
    }
  }
}
if (anyNA(A[ (Tobs > 0) & (Cg >= 0), 1 ])) stop("missing baseline (k=0) decision for some subjects")
for (z in cfg$tv_cols) {
  on_fu <- outer(seq_len(n), 0:(M_J-1), function(i, k) (Tobs[i] > k) & (Cg[i] >= k))
  if (anyNA(X[[z]][on_fu])) stop("NA in time-varying covariate '", z,
      "' within follow-up -- run this on an IMPUTED analytic file")
}


v0_raw <- as.numeric(sub1[as.character(ids), cfg$v0_col])
if (anyNA(v0_raw)) stop("NA in baseline V0 column ", cfg$v0_col)
v0_c <- mean(v0_raw); v0_s <- sd(v0_raw)
B0 <- sub1[as.character(ids), cfg$base_cols, drop = FALSE]
B0[] <- lapply(B0, function(x) if (is.character(x) || is.factor(x)) as.numeric(factor(x)) - 1 else as.numeric(x))
if (anyNA(B0)) stop("NA in baseline adjusters -- impute first")

d <- list(n = n, id = ids,
          V0 = (v0_raw - v0_c) / v0_s,
          v0_raw = v0_raw, v0_center = v0_c, v0_scale = v0_s,
          L = X[[cfg$tv_cols[1]]],                     
          X = X, B0 = as.data.frame(B0),
          A = A, T = Tobs, C = Cg,
          M = M_J, int_months = len, made = Sys.time(),
          cfg_snapshot = cfg)                          

## ---- DATA AUDIT ---------------------------------------------------------------
aud <- data.frame(k = 0:(M_J - 1))
aud$at_risk  <- sapply(0:(M_J-1), function(k) sum(Tobs > k & Cg >= k))
aud$treated  <- sapply(0:(M_J-1), function(k) { ok <- Tobs > k & Cg >= k; sum(A[ok, k+1] == 1L) })
aud$pct_A1   <- round(100 * aud$treated / pmax(aud$at_risk, 1), 1)
aud$flares   <- sapply(1:M_J, function(u) sum(Tobs == u))
aud$censored <- sapply(0:(M_J-1), function(k) sum(Cg == k))
sink("jia_audit.txt", split = TRUE)
cat(sprintf("JIA DATA AUDIT | n = %d subjects | grid: %d x %d-month intervals | %s\n",
            n, M_J, len, format(Sys.time())))
cat(sprintf("treatment recode: A=1 <- {%s}; A=0 <- {%s}\n",
            paste(cfg$treat_levels_one, collapse = ", "), paste(cfg$treat_levels_zero, collapse = ", ")))
cat(sprintf("events: %d observed flares (%.1f%%); %d censored before horizon; LOCF fills used: %d\n",
            sum(is.finite(Tobs)), 100*mean(is.finite(Tobs)), sum(is.finite(Cg)), locf_used))
cat(sprintf("V0 = %s: mean %.2f, SD %.2f (standardized for the basis)\n\n", cfg$v0_col, v0_c, v0_s))
cat(sprintf("%3s %8s %8s %7s %7s %9s\n", "k", "at_risk", "A=1", "%A=1", "flares", "censored"))
for (r in seq_len(nrow(aud)))
  cat(sprintf("%3d %8d %8d %7.1f %7d %9d\n", aud$k[r], aud$at_risk[r], aud$treated[r],
              aud$pct_A1[r], aud$flares[r], aud$censored[r]))
low <- aud$k[aud$at_risk < cfg$min_risk_per_k]
if (length(low)) cat("\nWARNING: at-risk below", cfg$min_risk_per_k, "at k =", paste(low, collapse = ","),
                     "-- reconsider the grid or M before running.\n")
onoff <- sapply(0:(M_J-2), function(k) { ok <- Tobs > k+1 & Cg >= k+1
  sum(A[ok, k+1] == 0L & A[ok, k+2] == 1L) })
cat(sprintf("\nrestart pattern (A: 0 -> 1 between consecutive decisions): %s\n",
            paste(onoff, collapse = ", ")))
cat("(near-zero restarts means e_k is close to degenerate among prior stoppers --\n read the overlap diagnostics of the analysis with that in mind.)\n")
sink()
saveRDS(d, "jia_d.rds")
cat("\nwritten: jia_d.rds, jia_audit.txt\n")
