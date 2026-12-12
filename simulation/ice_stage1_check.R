## ============================================================================
## ice_stage1_check.R -- stripped-down null check of the stage-1 selection
## problem in the centering recursion.
##   Usage: Rscript ice_stage1_check.R
## ============================================================================
M <- 5L
BINS <- list(`0` = c(lT = 0.115, lC = 0.18), `1` = c(lT = 0.20, lC = 0.12))

truth <- function(lT) sum(sapply(1:M, function(t) (1-lT)^(t-1)*lT*(M-t)))
old_limit <- function(lT, lC) {                 
  f <- 0
  for (j in (M-1):0) f <- (lT*(M-j-1) + (1-lT)*(1-lC)*f) / (lT + (1-lT)*(1-lC))
  f }
new_limit <- function(lT) { f <- 0; for (j in (M-1):0) f <- lT*(M-j-1) + (1-lT)*f; f }

cat("ANALYTIC population limits (binned => regressions are exact bin means)\n")
cat(sprintf("%4s %9s %11s %9s %11s %9s %12s\n","bin","truth","old(C on)","bias","new(C on)","bias","old(C off)"))
for (b in names(BINS)) { p <- BINS[[b]]
  cat(sprintf("%4s %9.4f %11.4f %+9.4f %11.4f %+9.4f %12.4f\n", b, truth(p["lT"]),
      old_limit(p["lT"], p["lC"]), old_limit(p["lT"], p["lC"]) - truth(p["lT"]),
      new_limit(p["lT"]), new_limit(p["lT"]) - truth(p["lT"]), old_limit(p["lT"], 0))) }

set.seed(7); n <- 600000L
b <- rep(0:1, length.out = n); lT <- ifelse(b == 0, .115, .20); lC <- ifelse(b == 0, .18, .12)
T <- rep(Inf, n); C <- rep(Inf, n)
for (u in 1:M) {                                 # tie rule
  idx <- which(is.infinite(T) & is.infinite(C))  
  f  <- rbinom(length(idx), 1, lT[idx]) == 1
  T[idx[f]] <- u
  dr <- rbinom(length(idx), 1, lC[idx]) == 1 & !f
  C[idx[dr]] <- u - 1
}
Tobs <- T                                        
for (mode in c("old", "new")) for (bb in 0:1) {
  rowsT <- Tobs[b == bb]; rowsC <- C[b == bb]; fb <- 0
  for (j in (M-1):0) {
    if (mode == "old") {
      R <- which(rowsT > j & rowsC >= j & (rowsT == j+1 | rowsC >= j+1))
      ps <- ifelse(rowsT[R] == j+1, M-j-1, ifelse(rowsT[R] > j+1, fb, 0))
      fb <- mean(ps)
    } else {
      O <- which(rowsT > j & rowsC >= j)
      ph <- mean(rowsT[O] == j+1)
      fb <- ph*(M-j-1) + (1-ph)*fb       
    }
  }
  tr <- truth(if (bb == 0) .115 else .20)
  cat(sprintf("SIM n=%d  %s stage 1, bin %d: est %.4f truth %.4f bias %+.4f\n",
              n, mode, bb, fb, tr, fb - tr))
}
cat("Expected: OLD biased up, matching the analytic limits above; NEW at MC noise.\n")
