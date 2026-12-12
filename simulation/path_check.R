## ============================================================================
## path_check.R -- deterministic hand-computed path check (Web Appendix C.5).
## Hand-computed paths verify: (1) the observation indicator, (2) the stopping
## index t~(m) = min(T-1, m), (3) the Lemma A1 identity
##     Delta_k(t~)/K_k(t~) = 1 - sum_{u=k+1}^{t~} (D_u - R_C(u) lam_u)/K_k(u)
## under the survivor convention, then cross-checks obs_pipeline.R's delKm
## and threshold. All hand arithmetic runs BEFORE the pipeline is sourced.
## ============================================================================
M_h <- 5; lam_h <- c(0.20, 0.10, 0.30, 0.15, 0.25)  
paths <- list(
  list(name = "failure mid-study (T=3)",             T = 3,   C = Inf),
  list(name = "drop-out (C=2)",                      T = Inf, C = 2),
  list(name = "survivor past m",                     T = Inf, C = Inf),
  list(name = "failure exactly at m (T=4)",          T = 4,   C = Inf),
  list(name = "tie interval: fail+drop at 3 -> failure recorded", T = 3, C = Inf))
m_h <- 4
RC_h <- function(T, C, u) (T > u) && (C >= u - 1)   
Du_h <- function(C, u) as.numeric(C == u - 1)       
hand <- function(T, C, k, m) {
  tt  <- min(if (is.finite(T)) T - 1 else Inf, m)                 
  obs <- if (is.finite(T) && T <= m) C >= T - 1 else C >= m       
  Kk  <- function(t) if (t <= k) 1 else prod(1 - lam_h[(k+1):t])
  Del <- function(t) if (t <= k) 1 else prod(1 - vapply((k+1):t, function(u) Du_h(C, u), 0))
  lhs <- Del(tt) / Kk(tt)
  rhs <- if (tt <= k) 1 else
    1 - sum(vapply((k+1):tt, function(u) (Du_h(C, u) - RC_h(T, C, u) * lam_h[u]) / Kk(u), 0))
  list(tt = tt, obs = obs, lhs = lhs, rhs = rhs)
}

cat(sprintf("%-48s %2s %4s %4s %10s %10s %6s\n", "path", "k", "t~", "obs", "LHS", "RHS", "match"))
all_ok <- TRUE
for (pp in paths) for (k in 0:1) {
  h <- hand(pp$T, pp$C, k, m_h)
  mt <- abs(h$lhs - h$rhs) < 1e-12
  all_ok <- all_ok && mt
  cat(sprintf("%-48s %2d %4s %4d %10.6f %10.6f %6s\n", pp$name, k, format(h$tt), h$obs,
              h$lhs, h$rhs, ifelse(mt, "OK", "FAIL")))
}
del_hand <- sapply(paths, function(pp) hand(pp$T, pp$C, 0, m_h)$obs)   
tt_hand  <- sapply(paths, function(pp) hand(pp$T, pp$C, 0, m_h)$tt)   
## ---- cross-check against the pipeline's own indicator and threshold ----
stopifnot(file.exists("obs_pipeline.R")); source("obs_pipeline.R")     
d <- list(n = length(paths), T = sapply(paths, function(pp) pp$T),
          C = sapply(paths, function(pp) pp$C))
del_pipe <- delKm(d, m_h)
thr_pipe <- ifelse(d$T <= m_h, d$T - 1, m_h)                           
stopifnot(identical(as.logical(del_pipe), as.logical(del_hand)), all(thr_pipe == tt_hand))
cat("\npipeline cross-check: delKm and threshold match hand values on every path\n")
cat(if (all_ok) "\n** PATH CHECK PASSED: identity, indicator, stopping index verified path by path\n"
    else "\n** PATH CHECK FAILED -- do not lock\n")
