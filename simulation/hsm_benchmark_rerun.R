## ===========================================================================
## hsm_benchmark_rerun.R -- a fully self-contained rerun of the HSM benchmark.
##
## TWO FACTS ABOUT THIS BENCHMARK
##  Fact A (time scale): the generator of Hagiwara, Shinozaki & Matsuyama
##    (Biometrics 2020;76:799-810) is CONTINUOUS-TIME, and censoring has the
##    continuous hazard.
##    Any discrete-M analysis therefore GRID-ROUNDS these times and this script
##    uses right-endpoint coding with the survivor convention.
##    CONSEQUENCE (verified below by simulation): the continuous-time truth is
##    tau_cont = -0.0998 (closed form), while the estimand of any
##    right-endpoint-coded analysis is the grid-rounded contrast tau_grid ~= -0.0896.
##    Discrete estimators are scored against tau_grid, with both targets and
##    the gap printed. The vanishing basis is the one appropriate to this
##    coding (c_{k+1}=0 for a subject alive at k); HSM's (1, 2(m-k-1)) basis
##    does not vanish and is run as the paired comparison.
##  Fact B: every cell below says which estimator produced
##    it. "proposed" = the doubly centered IPCW g-estimator (treatment factor
##    centered at a fitted pooled-logistic e; residual centered by an
##    H_k-basis regression), vanishing basis. "HSM" = the IPCW observational
##    g-estimator exactly as in their Section 3 (d=1, their one-parameter
##    additive model (3), b_{k,m} = IPCW mean among A_k=0).
## ===========================================================================
args <- commandArgs(trailingOnly = TRUE)
R_REPS <- if (length(args) >= 1) as.integer(args[1]) else 500L
n      <- if (length(args) >= 2) as.integer(args[2]) else 6000L
M <- 10L; LAM0 <- -log(0.95)/10; PSI_AFT <- log(0.6)
expit <- function(x) 1/(1+exp(-x))

## ---- generator (Hagiwara et al. 2020, Section 3; continuous time) ----------
gen_hsm <- function(n, seed) {
  set.seed(seed)
  U  <- runif(n); T0 <- -log(1-U)/LAM0
  W01 <- as.numeric(runif(n) < expit(log(0.5)*U)); W02 <- rnorm(n, 0.15-0.3*U, 1)
  V1 <- matrix(0, n, M); V2 <- matrix(0, n, M); A <- matrix(0L, n, M)
  V1[,1] <- as.numeric(runif(n) < expit(log(0.5)*U)); V2[,1] <- rnorm(n, 0.15-0.3*U, 1)
  A[,1]  <- as.integer(runif(n) < 0.5)                        # randomized 1:1
  for (k in 2:M) {
    V1[,k] <- as.numeric(runif(n) < expit(log(0.5)*U + log(0.5)*A[,k-1] + log(2)*V1[,k-1]))
    V2[,k] <- rnorm(n, 0.15-0.3*U-0.5*A[,k-1]+0.5*V2[,k-1], 1)
    A[,k]  <- as.integer(runif(n) < expit(log(0.05)+log(250)*A[,k-1]
                 +log(2)*V1[,k]+log(2)*V2[,k]+log(2)*W01+log(2)*W02))
  }
  ## SNAFTM inversion
  Tc <- rep(Inf, n); rem <- T0; done <- rep(FALSE, n)
  for (k in 0:59) {
    a <- A[, min(k+1, M)]; rate <- exp(PSI_AFT*a)
    hit <- !done & (rem <= rate)
    Tc[hit] <- k + rem[hit]/rate[hit]; done <- done | hit
    rem <- rem - rate
    if (all(done)) break
  }
  ## continuous censoring, hazard piecewise constant within intervals
  Cc <- rep(Inf, n); alive <- rep(TRUE, n)
  for (k in 0:(M-1)) {
    lam <- 0.04*exp(log(0.5)*V1[,k+1] + log(1.5)*A[,k+1])
    cens <- alive & (runif(n) < 1-exp(-lam))
    w <- runif(n)
    Cc[cens] <- k + (-log(1 - w[cens]*(1-exp(-lam[cens])))/lam[cens])
    alive <- alive & !cens
  }
  list(U=U, T0=T0, W01=W01, W02=W02, V1=V1, V2=V2, A=A, Tc=Tc, Cc=Cc)
}

## ---- grid-rounding: right-endpoint, survivor convention ---------------------
grid_code <- function(d) {
  Td <- ifelse(d$Tc <= M, ceiling(d$Tc), Inf)      
  Cd <- ifelse(is.finite(d$Cc), floor(d$Cc), Inf) 
  obsT <- ifelse(is.finite(Td) & Td <= Cd + 1, Td, Inf)  
  list(obsT = obsT, Cd = Cd)
}

## ---- continuous-time KM RMTL (for ITT / PP, as in HSM) ----------------------
km_rmtl <- function(time, event, m = M) {
  o <- order(time); t <- time[o]; e <- event[o]
  S <- 1; last <- 0; area <- 0; atrisk <- length(t); i <- 1
  while (i <= length(t) && t[i] <= m) {
    ti <- t[i]; j <- i
    while (j <= length(t) && t[j] == ti) j <- j + 1
    dcount <- sum(e[i:(j-1)]); ccount <- (j-i) - dcount
    area <- area + S*(ti-last); last <- ti
    if (dcount > 0) S <- S*(1 - dcount/atrisk)
    atrisk <- atrisk - dcount - ccount; i <- j
  }
  m - (area + S*(m-last))
}

wls <- function(X, y, w) as.numeric(solve(crossprod(X, X*w) + 1e-8*diag(ncol(X)), crossprod(X, y*w)))
plogit <- function(X, y) glm.fit(X, y, family = binomial())$coefficients

## ---- one analysis -----------------------------------------------------------
analyze <- function(d, g, cens_route = "correct", basis = "van", centering = "reg") {
  obsT <- g$obsT; Cd <- g$Cd; A <- d$A; V1 <- d$V1; V2 <- d$V2
  ## censoring hazard
  XC <- NULL; YC <- NULL; idxC <- vector("list", M)
  for (u in 1:M) {
    rc <- (obsT > u) & (Cd >= u - 1)
    D  <- as.numeric(rc & is.finite(Cd) & (Cd == u - 1))
    X  <- if (cens_route == "correct") cbind(1, V1[, u], A[, u]) else cbind(rep(1, n))
    idxC[[u]] <- list(rc = rc, X = X[rc, , drop = FALSE])
    XC <- rbind(XC, X[rc, , drop = FALSE]); YC <- c(YC, D[rc])
  }
  bC <- plogit(XC, YC)
  lamC <- matrix(0, n, M)
  for (u in 1:M) lamC[idxC[[u]]$rc, u] <- expit(idxC[[u]]$X %*% bC)
  ## propensity (k = 0 randomized 0.5; k >= 1 pooled logistic, DGM form)
  XE <- NULL; YE <- NULL; idxE <- vector("list", M - 1)
  for (k in 1:(M-1)) {
    rs <- (obsT > k) & (Cd >= k)
    X <- cbind(1, A[, k], V1[, k+1], V2[, k+1], d$W01, d$W02)
    idxE[[k]] <- list(rs = rs, X = X[rs, , drop = FALSE])
    XE <- rbind(XE, X[rs, , drop = FALSE]); YE <- c(YE, A[rs, k+1])
  }
  bE <- plogit(XE, YE)
  ehat <- matrix(0.5, n, M)
  for (k in 1:(M-1)) ehat[idxE[[k]]$rs, k+1] <- expit(idxE[[k]]$X %*% bE)
  ## affine solve over all (k, m)
  p <- if (basis == "hsm") 1L else 2L
  bnum <- numeric(p); Mden <- matrix(0, p, p)
  for (m in 1:M) {
    c_m  <- m - pmin(ifelse(is.finite(obsT), obsT, Inf), m)
    ttil <- pmin(ifelse(is.finite(obsT), obsT - 1, m), m)
    for (k in 0:(m-1)) {
      atrisk <- (obsT > k) & (Cd >= k)
      delta  <- Cd >= ttil
      W <- rep(1, n)
      for (u in (k+1):m) { use <- ttil >= u; W[use] <- W[use]/(1 - lamC[use, u]) }
      sel <- atrisk & delta; wgt <- W * sel
      if (basis == "hsm") {
        z <- numeric(n)
        for (j in k:(m-1)) z <- z + A[, j+1]*(1 + 2*(m-j-1))*(obsT > j)
        Zv <- matrix(z, n, 1); Bk <- 1
      } else {
        z1 <- numeric(n); z2 <- numeric(n)
        for (j in k:(m-1)) { s <- (m-j-1)/M
          z1 <- z1 + A[, j+1]*s*(obsT > j); z2 <- z2 + A[, j+1]*s*s*(obsT > j) }
        Zv <- cbind(z1, z2); sk <- (m-k-1)/M; Bk <- c(sk, sk*sk)
      }
      res_t <- A[, k+1] - ehat[, k+1]
      if (centering == "hsm") {
        ctrl <- sel & (A[, k+1] == 0)
        b_a  <- sum(wgt[ctrl]*c_m[ctrl]) / max(sum(wgt[ctrl]), 1e-12)
        num  <- sum(wgt * res_t * (c_m - b_a))
        den  <- colSums(wgt * res_t * Zv)
      } else {
        Xc <- cbind(1, if (k > 0) A[, k] else numeric(n), V1[, k+1], V2[, k+1], d$W01, d$W02)
        ii <- sel
        ahat <- as.numeric(Xc %*% wls(Xc[ii, , drop=FALSE], c_m[ii], wgt[ii]))
        zhat <- matrix(0, n, p)
        for (r_ in 1:p) zhat[, r_] <- Xc %*% wls(Xc[ii, , drop=FALSE], Zv[ii, r_], wgt[ii])
        num <- sum(wgt * res_t * (c_m - ahat))
        den <- colSums(wgt * res_t * (Zv - zhat))
      }
      bnum <- bnum + Bk * num
      Mden <- Mden + outer(Bk, den)
    }
  }
  psi <- as.numeric(solve(Mden, bnum))
  gam <- if (basis == "hsm") function(k, m) psi[1]*(1 + 2*(m-k-1))
         else function(k, m) { s <- (m-k-1)/M; psi[1]*s + psi[2]*s*s }
  ## marginal tau
  R0 <- numeric(M)
  for (m in 1:M) {
    c_m  <- m - pmin(ifelse(is.finite(obsT), obsT, Inf), m)
    ttil <- pmin(ifelse(is.finite(obsT), obsT - 1, m), m)
    W <- rep(1, n)
    for (u in 1:m) { use <- ttil >= u; W[use] <- W[use]/(1 - lamC[use, u]) }
    delta <- Cd >= ttil
    if (basis == "hsm") {
      z <- numeric(n); for (j in 0:(m-1)) z <- z + A[, j+1]*(1 + 2*(m-j-1))*(obsT > j)
      H0 <- c_m - psi[1]*z
    } else {
      z1 <- numeric(n); z2 <- numeric(n)
      for (j in 0:(m-1)) { s <- (m-j-1)/M
        z1 <- z1 + A[, j+1]*s*(obsT > j); z2 <- z2 + A[, j+1]*s*s*(obsT > j) }
      H0 <- c_m - psi[1]*z1 - psi[2]*z2
    }
    wgt <- W * delta; R0[m] <- sum(wgt*H0)/sum(wgt)
  }
  S <- rep(1, M + 1); cumlam <- 0; ET1p <- 0; R1M <- NA
  for (m in 1:M) {
    R1 <- R0[m] + sum(sapply(0:(m-1), function(k) S[k+1]*gam(k, m)))
    if (m == M) R1M <- R1
    ET1 <- m - R1; inc <- ET1 - ET1p; ET1p <- ET1
    f <- function(lm) (exp(-cumlam) - exp(-cumlam - lm))/max(lm, 1e-12) - inc
    lm <- tryCatch(uniroot(f, c(1e-8, 5))$root,
                   error = function(e) if (f(1e-8) < 0) 1e-8 else 5)
    cumlam <- cumlam + lm; S[m + 1] <- exp(-cumlam)       
  }
  list(psi = psi, tau = R1M - R0[M])
}

## ---- targets ---------------------------------------
tau_cont_cf <- (M-(1-exp(-0.6*LAM0*M))/(0.6*LAM0)) - (M-(1-exp(-LAM0*M))/LAM0)
tg <- sapply(c(11, 22), function(sd) { set.seed(sd); U <- runif(2e6)
  T0 <- -log(1-U)/LAM0; T1 <- T0/0.6
  c(cont = mean(pmin(T0, M)) - mean(pmin(T1, M)),
    grid = mean(pmin(ceiling(T0), M)) - mean(pmin(ceiling(T1), M))) })
tau_cont <- mean(tg["cont", ]); tau_grid <- mean(tg["grid", ])
hdr <- sprintf(paste0(
  "HSM benchmark rerun | n=%d R=%d | %s\n",
  "Fact A: continuous-time generator (Hagiwara et al. 2020 Sec. 3), grid-rounded here with\n",
  "        right-endpoint coding + survivor convention. Targets: tau_cont = %.5f (closed form %.5f;\n",
  "        archived -0.0998), tau_grid = %.5f [two-seed diff %.5f]; coding gap = %+.5f.\n",
  "        Discrete estimators are scored against tau_grid; ITT/PP (continuous KM) against tau_cont.\n",
  "Fact B: every cell below is produced by this script; estimator named per row.\n"),
  n, R_REPS, format(Sys.time()), tau_cont, tau_cont_cf, tau_grid,
  diff(tg["grid", ]), tau_grid - tau_cont)
cat(hdr); sink("hsm_benchmark_results.txt", split = TRUE); cat(hdr, "\n")

## ---- replicate loop ---------------------------------------------------------
variants <- list(
  prop_van_correct = list(cens="correct", basis="van", centering="reg",
    label="proposed (doubly centered, vanishing basis), censoring model correct"),
  prop_van_miscens = list(cens="miscens", basis="van", centering="reg",
    label="proposed (IPCW form, NO augmentation), censoring model misspecified"),
  hsm_correct      = list(cens="correct", basis="hsm", centering="hsm",
    label="HSM Sec.3 IPCW g-estimator (their basis 1+2(m-k-1), their b), censoring correct"),
  hsm_miscens      = list(cens="miscens", basis="hsm", centering="hsm",
    label="HSM Sec.3 IPCW g-estimator, censoring model misspecified"))
out <- list(itt = numeric(R_REPS), pp = numeric(R_REPS))
for (v in names(variants)) out[[v]] <- numeric(R_REPS)
for (r_ in 1:R_REPS) {
  d <- gen_hsm(n, 50000 + r_); g <- grid_code(d)
  tte <- pmin(d$Tc, d$Cc); evt <- d$Tc <= d$Cc; a0 <- d$A[, 1] == 1
  out$itt[r_] <- km_rmtl(tte[a0], evt[a0]) - km_rmtl(tte[!a0], evt[!a0])
  dev <- rep(Inf, n)
  for (k in 0:(M-1)) { bad <- (d$A[, k+1] != d$A[, 1]) & (dev == Inf) & (d$Tc > k); dev[bad] <- k }
  ttep <- pmin(tte, dev); evtp <- evt & (d$Tc <= dev)
  out$pp[r_] <- km_rmtl(ttep[a0], evtp[a0]) - km_rmtl(ttep[!a0], evtp[!a0])
  for (v in names(variants)) {
    sp <- variants[[v]]
    out[[v]][r_] <- analyze(d, g, sp$cens, sp$basis, sp$centering)$tau
  }
  if (r_ %% 25 == 0) cat(sprintf("  rep %d / %d  (%s)\n", r_, R_REPS, format(Sys.time(), "%H:%M")))
}
## ---- table ------------------------------------------------------------------
line <- function(x, target, lab) cat(sprintf(
  "%-78s mean %+.4f  bias %+.4f  ESD %.4f  MCSE %.4f  (target %+.4f)\n",
  lab, mean(x), mean(x) - target, sd(x), sd(x)/sqrt(length(x)), target))
cat("\n")
line(out$itt, tau_cont, "ITT (continuous KM; expected biased toward null, paper +0.041)")
line(out$pp,  tau_cont, "PP (censor at deviation; expected biased, paper +0.060)")
for (v in names(variants))
  line(out[[v]], tau_grid, variants[[v]]$label)
dpr <- abs(out$prop_van_correct - out$hsm_correct)
cat(sprintf("\npaired basis/centering change (shared seeds, correct arm): max |d tau| %.4f  median %.4f  max/ESD %.2f\n",
            max(dpr), median(dpr), max(dpr)/sd(out$prop_van_correct)))
cat("\nREADING GUIDE: the correct-censoring cells should be within ~2 MCSE of tau_grid\n",
    "(both estimators); the miscens cells are EXPECTED to be biased (no augmentation\n",
    "here); ITT/PP reproduce the paper's null-ward bias. The paragraph to reinstate\n",
    "states tau_cont vs tau_grid (Fact A) and names this script (Fact B).\n")
sink()
saveRDS(c(out, list(tau_cont = tau_cont, tau_grid = tau_grid, n = n, R = R_REPS)),
        "hsm_benchmark_results.rds")
cat("\nwritten: hsm_benchmark_results.txt / .rds\n")
