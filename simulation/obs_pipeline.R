## ============================================================================
## obs_pipeline.R -- doubly centered, augmented g-estimation of the structural
## nested restricted mean time lost model (SNRMTLM), binary treatment.
##
## Contents: timeline convention, the data generator of simulation layers
## G2/G3, the nuisance fits (treatment model, censoring model, two-stage
## centering recursion), the survivor-conditioned augmentation components (qfix_ICE, applied inside
## analyze()), the vanishing basis, assembly and solve of the estimating
## equation, the subject-level standardization recursion (route c), and the
## degraded variants used as misspecification cells, as callable flags.
##
## ============================================================================
suppressPackageStartupMessages({ library(stats); library(splines) })
PIPE_VERSION <- "2026-12-21"  # version tag written into every result file
## Ridge: Sigma_psi^-1 = RIDGE_EPS I, a numerical regularization chosen to be
## negligible. A larger ridge (Sigma_psi = 100 I, i.e. Sigma^-1 = 0.01 I) is
## informative along the weakly identified (s, s^2) direction at the
## application's sample size, so it is used only as a sensitivity analysis.
## RIDGE_EPS is set so that eps <= 0.01 * n * lambda_min(M'M) at n = 760.
RIDGE_EPS <- 1e-4
## Stage 1 of the centering recursion uses two regressions on response-independent risk sets

M  <- 5L; RB <- 3L
expit <- function(x) 1/(1+exp(-x))
Bfun  <- function(k, m, v) { s <- (m-k-1)/M; cbind(s, s*s, s*v) }   # vanishing basis
NZ    <- function(x) ifelse(is.finite(x), x, 0)

## ---------------------------------------------------------------------------
## 1. Generator (latent, then coarsen)  --  layers G2 / G3
## ---------------------------------------------------------------------------
LAYER <- list(G2 = list(beta_A = 0.0, phi_AL = 0.0),
              G3 = list(beta_A = 0.7, phi_AL = 0.4))
PAR <- list(alpha_e = -0.4, alpha_Y = -2.10, alpha_C = -2.12)   

gen_obs <- function(n, layer = "G3", seed = 1, par = PAR) {
  set.seed(seed); ly <- LAYER[[layer]]
  V0 <- rnorm(n); W <- rnorm(n)
  L <- matrix(NA_real_, n, M); A <- matrix(NA_integer_, n, M)
  Tlat <- rep(Inf, n); Clat <- rep(Inf, n)
  alive <- rep(TRUE, n); followed <- rep(TRUE, n)
  for (u in 1:M) {                                   
    k <- u - 1
    idx <- which(alive)                              
    L[idx, u] <- if (u == 1) 0.6*V0[idx] + 0.5*W[idx] + rnorm(length(idx), 0, 0.5)
                 else 0.5*L[idx, u-1] + ly$phi_AL*A[idx, u-1] + 0.3*W[idx] + rnorm(length(idx), 0, 0.5)
    Alag <- if (u > 1) A[idx, u-1] else 0L
    A[idx, u] <- rbinom(length(idx), 1, expit(par$alpha_e + 0.8*L[idx, u] + 0.5*Alag + 0.3*V0[idx]))
    lamT <- expit(par$alpha_Y + 0.6*L[idx, u] - ly$beta_A*(1 + 0.3*V0[idx])*A[idx, u])   # NO W
    lamC <- expit(par$alpha_C - 0.8*A[idx, u] + 0.7*L[idx, u])
    fail <- rbinom(length(idx), 1, lamT) == 1
    drop <- rbinom(length(idx), 1, lamC) == 1
    Tlat[idx[fail]] <- u; alive[idx[fail]] <- FALSE
    newdrop <- idx[drop & !fail & followed[idx]]
    Clat[newdrop] <- u - 1; followed[newdrop] <- FALSE
  }

  Lobs <- L; Aobs <- A
  for (i in which(is.finite(Clat))) { if (Clat[i] + 1 < M) { Lobs[i, (Clat[i]+2):M] <- NA; Aobs[i, (Clat[i]+2):M] <- NA } }
  Tobs <- ifelse(is.finite(Clat) & Tlat > Clat + 1, Inf, Tlat)   
  list(n = n, V0 = V0, W = W, L = Lobs, A = Aobs, T = Tobs, C = Clat,
       Lat = list(L = L, A = A, T = Tlat), layer = layer, par = par)
}


obsK  <- function(d, k) (d$T > k) & (d$C >= k)
Yu    <- function(d, u) (d$T >= u) & (d$C >= u - 1)
Du    <- function(d, u) as.integer(d$C == u - 1)
delKm <- function(d, m) { thr <- ifelse(d$T <= m, d$T - 1, m); d$C >= thr }
Tm    <- function(d, m) pmin(d$T, m)
Aat   <- function(d, k) NZ(d$A[, k + 1])             
Lat   <- function(d, k) NZ(d$L[, k + 1])

## ---------------------------------------------------------------------------
## 2. Light-weight regression objects 
## ---------------------------------------------------------------------------
mkX <- function(basis, df) {                     
  X <- model.matrix(as.formula(paste("~", basis)), df); X }

fit_lm  <- function(basis, df, y, w) {
  X <- mkX(basis, df); XtW <- t(X * w)
  cf <- tryCatch(solve(XtW %*% X, XtW %*% y), error = function(e) MASS_ginv(XtW %*% X) %*% (XtW %*% y))
  cf <- as.numeric(cf); cf[is.na(cf)] <- 0
  list(basis = basis, coef = cf, fam = "gaussian") }
fit_glm <- function(basis, df, y, w) {
  X <- mkX(basis, df); g <- suppressWarnings(glm.fit(X, y, weights = w, family = binomial()))
  cf <- as.numeric(coef(g)); cf[is.na(cf)] <- 0
  list(basis = basis, coef = cf, fam = "binomial") }

MASS_ginv <- function(A) { s <- svd(A); tol <- max(dim(A))*max(s$d)*1e-12; d <- ifelse(s$d > tol, 1/s$d, 0); s$v %*% (d * t(s$u)) }
pred <- function(f, df) { eta <- as.numeric(mkX(f$basis, df) %*% f$coef); stopifnot(!anyNA(eta)); if (f$fam == "binomial") expit(eta) else eta }

## ---------------------------------------------------------------------------
## 3. Nuisances 
## ---------------------------------------------------------------------------
df_e <- function(d, k) data.frame(V0 = d$V0, L = Lat(d, k), Alag = if (k > 0) Aat(d, k-1) else 0)
fit_e <- function(d, W, route = "correct") {
  basis <- if (route == "correct") "V0 + L + Alag" else "V0 + Alag"
  fits <- vector("list", M); eh <- matrix(NA_real_, d$n, M)
  for (k in 0:(M-1)) { rs <- which(obsK(d, k)); df <- df_e(d, k)
    fits[[k+1]] <- fit_glm(basis, df[rs, ], d$A[rs, k+1], W[rs]); eh[rs, k+1] <- pred(fits[[k+1]], df[rs, ]) }
  list(fits = fits, ehat = eh)
}
df_K <- function(d, u) data.frame(uu = factor(u, levels = 1:M), L = Lat(d, u-1), A = Aat(d, u-1), V0 = d$V0)
fit_K <- function(d, W, route = "correct") {
  basis <- if (route == "correct") "uu + L + A + V0" else "uu"
  rows <- do.call(rbind, lapply(1:M, function(u) { rs <- which((d$T > u) & (d$C >= u - 1)); cbind(df_K(d, u)[rs, ], y = Du(d, u)[rs], w = W[rs]) }))
  f <- fit_glm(basis, rows, rows$y, rows$w)
  lam <- matrix(NA_real_, d$n, M)
  for (u in 1:M) { rs <- which(obsK(d, u-1)); lam[rs, u] <- pred(f, df_K(d, u)[rs, ]) }   
  cl <- t(apply(log(1 - NZ(lam)), 1, cumsum))                                              
  list(fit = f, lam = lam, cumlog = cl)
}
Kpath <- function(K, k, t) { i <- seq_len(nrow(K$cumlog)); exp(K$cumlog[cbind(i, pmax(t,1))] - (if (k >= 1) K$cumlog[cbind(i, k)] else 0)) * (t > k) + (t <= k) }

df_H <- function(d, j) data.frame(V0 = d$V0, L = Lat(d, j), Llag = if (j > 0) Lat(d, j-1) else 0,
                                  Alag = if (j > 0) Aat(d, j-1) else 0, Aj = Aat(d, j))
ICE_BASIS <- list(correct  = list(s1 = "V0 + L + Llag + Aj + Alag + V0:L", s2 = "V0 + L + Llag + Alag + V0:L"),
              degraded = list(s1 = "Aj", s2 = "1"))
## Two-stage centering recursion for horizon m: returns per-step stage-1 and stage-2 prediction matrices
fit_ICE <- function(d, W, route = "correct") {
  rb <- ICE_BASIS[[if (route == "degraded_nostage2") "degraded" else route]]
  if (is.null(rb)) stop("fit_ICE: unknown mu route ", route)
  out <- vector("list", M)
  for (m in 1:M) {
    G1 <- matrix(NA_real_, d$n, m); Gb <- matrix(NA_real_, d$n, m)         
    F1 <- vector("list", m); Fb <- vector("list", m)                       
    fbar_next <- rep(0, d$n); Fbar_next <- matrix(0, d$n, RB)              
    fits <- vector("list", m)
    for (j in (m-1):0) {
      ## STAGE 1: two regressions on response-independent risk sets.
      Oj <- which(obsK(d, j))                     
      Sj <- which(obsK(d, j+1))                  
      H  <- df_H(d, j)
      yev <- as.numeric(d$T[Oj] == j + 1)        
      stopifnot(!anyNA(yev), length(Oj) > 0)
      sev <- fit_lm(rb$s1, H[Oj, ], yev, W[Oj])
      ph  <- pred(sev, H[Oj, ])                   
      if (length(Sj) > 0) {
        scn <- fit_lm(rb$s1, H[Sj, ], fbar_next[Sj], W[Sj])                 
        gct <- pred(scn, H[Oj, ])
        SCN <- lapply(1:RB, function(r) fit_lm(rb$s1, H[Sj, ], Fbar_next[Sj, r], W[Sj]))
        Fct <- sapply(1:RB, function(r) pred(SCN[[r]], H[Oj, ]))
      } else { scn <- NULL; SCN <- NULL; gct <- rep(0, length(Oj)); Fct <- matrix(0, length(Oj), RB) }
      G1[Oj, j+1] <- ph * (m - j - 1) + (1 - ph) * gct
      Bj <- Bfun(j, m, d$V0[Oj])
      F1[[j+1]] <- matrix(NA_real_, d$n, RB)
      for (r in 1:RB) F1[[j+1]][Oj, r] <- Aat(d, j)[Oj] * Bj[, r] + (1 - ph) * Fct[, r]
      s1 <- sev; S1 <- SCN                       
      if (route == "degraded_nostage2") {                                   
        Gb[Oj, j+1] <- G1[Oj, j+1]; Fb[[j+1]] <- F1[[j+1]]; s2 <- NULL; S2 <- NULL
      } else {                                                              
        s2 <- fit_lm(rb$s2, H[Oj, ], G1[Oj, j+1], W[Oj]); Gb[Oj, j+1] <- pred(s2, H[Oj, ])
        S2 <- lapply(1:RB, function(r) fit_lm(rb$s2, H[Oj, ], F1[[j+1]][Oj, r], W[Oj]))
        Fb[[j+1]] <- matrix(NA_real_, d$n, RB); for (r in 1:RB) Fb[[j+1]][Oj, r] <- pred(S2[[r]], H[Oj, ])
      }
      fbar_next <- NZ(Gb[, j+1]); Fbar_next <- NZ(Fb[[j+1]])               
      fits[[j+1]] <- list(s1 = s1, S1 = S1, s2 = s2, S2 = S2)
    }
    out[[m]] <- list(G1 = G1, Gb = Gb, F1 = F1, Fb = Fb, fits = fits)
  }
  out
}

## ---------------------------------------------------------------------------
## 3b. SURVIVOR-CONDITIONED augmentation components.
## ---------------------------------------------------------------------------
qfix_ICE <- function(d, W, ice, route = "correct") {
  rb <- ICE_BASIS[[if (route == "degraded_nostage2") "degraded" else route]]
  for (m in 1:M) {
    for (u in 1:m) {
      j <- u - 1                                        
      Oj <- which(obsK(d, j))                           
      if (u == m) {                                     
        ice[[m]]$G1[Oj, u] <- 0
        ice[[m]]$F1[[u]][Oj, ] <- Aat(d, j)[Oj] * Bfun(j, m, d$V0[Oj])   
        next
      }
      R2 <- which(obsK(d, u))                           
      H  <- df_H(d, j)                                  
      yg <- ice[[m]]$Gb[R2, u + 1]                     
      stopifnot(!anyNA(yg))
      sg <- fit_lm(rb$s1, H[R2, ], yg, W[R2])
      ice[[m]]$G1[Oj, u] <- pred(sg, H[Oj, ])
      accB <- Aat(d, j) * Bfun(j, m, d$V0)              
      for (r in 1:RB) {
        yF <- ice[[m]]$Fb[[u + 1]][R2, r]               
        stopifnot(!anyNA(yF))
        sF <- fit_lm(rb$s1, H[R2, ], yF, W[R2])
        ice[[m]]$F1[[u]][Oj, r] <- accB[Oj, r] + pred(sF, H[Oj, ])
      }
    }
  }
  ice
}

## ---------------------------------------------------------------------------
## 4. Vectorised assembly of U^A = b - M psi  (per-subject pieces kept for sandwiches)
##    aug in {"assembled","restart","off"}; cener in {"ICE","none"} (none = HSM comparator)
## ---------------------------------------------------------------------------
assemble <- function(d, W, e, K, ice, aug = "assembled", centre = "ICE") {
  n <- d$n; Ub <- matrix(0, n, RB); UM <- matrix(0, n, RB*RB)
  for (k in 0:(M-1)) {
    ok <- obsK(d, k); res <- (Aat(d, k) - NZ(e$ehat[, k+1])) * ok
    for (m in (k+1):M) {
      B <- Bfun(k, m, d$V0)
      a <- if (centre == "ICE") NZ(ice[[m]]$Gb[, k+1]) else 0
      cc <- if (centre == "ICE") NZ(ice[[m]]$Fb[[k+1]]) else matrix(0, n, RB)
      del <- delKm(d, m) & ok; tm <- Tm(d, m)
      thr <- ifelse(d$T <= m, d$T - 1, m)          
      Kt  <- Kpath(K, k, thr)
      cm <- m - ifelse(is.finite(tm), tm, m)
      Z <- Reduce(`+`, lapply(k:(m-1), function(j) Aat(d, j) * Bfun(j, m, d$V0)))
      wmain <- del * res / Kt
      Ub <- Ub + (wmain * (cm - a)) * B
      for (r in 1:RB) for (cix in 1:RB)
        UM[, r + RB*(cix-1)] <- UM[, r + RB*(cix-1)] + B[, r] * wmain * (Z[, cix] - cc[, cix])
      ## augmentation
      if (aug != "off") {
        acc <- matrix(0, n, RB)
        for (u in (k+1):M) {
          at <- (d$T > u) & (d$C >= u - 1) & ok & (u <= m); if (!any(at)) next   
          surp <- (Du(d, u) - NZ(K$lam[, u])) / Kpath(K, k, u) * at
          g_u <- NZ(ice[[m]]$G1[, u])                                       
          h_u <- (if (aug == "assembled") acc else 0) + NZ(ice[[m]]$F1[[u]])
          waug <- surp * res
          Ub <- Ub + (waug * (g_u - a)) * B
          for (r in 1:RB) for (cix in 1:RB)
            UM[, r + RB*(cix-1)] <- UM[, r + RB*(cix-1)] + B[, r] * waug * (h_u[, cix] - cc[, cix])
          acc <- acc + Aat(d, u-1) * Bfun(u-1, m, d$V0)                     
        }
      }
    }
  }
  b <- colSums(W * Ub) / sum(W); Mm <- matrix(colSums(W * UM) / sum(W), RB, RB)
  list(b = b, M = Mm, Ub = Ub, UM = UM)
}

solve_psi <- function(as, n, Sigma_inv = diag(RB) * RIDGE_EPS) {   # negligible ridge
  A <- n * crossprod(as$M) + Sigma_inv; psi <- as.numeric(solve(A, n * t(as$M) %*% as$b))
  if (!all(is.finite(psi))) stop("non-finite psi"); psi }

## ---------------------------------------------------------------------------
## 5. Route (c): subject-level interpolating-regime recursion
## ---------------------------------------------------------------------------
pava_nondec <- function(x) { n <- length(x); w <- rep(1, n); v <- x; i <- 1
  while (i < length(v)) { if (v[i] > v[i+1]) { nv <- (w[i]*v[i] + w[i+1]*v[i+1])/(w[i]+w[i+1]); v[i] <- nv; w[i] <- w[i]+w[i+1]; v <- v[-(i+1)]; w <- w[-(i+1)]; i <- max(1, i-1) } else i <- i + 1 }
  rep(v, w) }
project_cone <- function(r) {                     
  inc <- diff(r); inc <- pmin(pmax(pava_nondec(inc), 0), 1); c(0, cumsum(inc)) }
route_c <- function(mu0, psi, V0, W, tol = 1e-8) { 
  n <- nrow(mu0); tauL0 <- matrix(0, n, M); viol <- 0
  for (i in seq_len(n)) {
    r0 <- mu0[i, ]; r0[1] <- 0; p0 <- project_cone(r0); viol <- viol + (max(abs(p0 - r0)) > tol)
    r <- p0
    for (k in 0:(M-2)) {
      Sk <- if (k == 0L) 1 else 1 - (r[k+1] - r[k])
      if (k+2 <= M) for (m in (k+2):M) r[m] <- r[m] + Sk * sum(Bfun(k, m, V0[i]) * psi)
      r <- project_cone(r)
    }
    tauL0[i, ] <- r - p0
  }
  list(tauL0 = tauL0, tauhat = colSums(W * tauL0)/sum(W), viol_rate = viol/n)
}
## Self-test of route_c against a hand calculation with Web Algorithm 5. 
## Sourcing this file stops with an error if route_c does not reproduce it.
if (M == 5L && RB == 3L) local({
  got  <- route_c(matrix(c(0, 0.10, 0.30, 0.60, 1.00), 1), c(-0.15, 0, 0), V0 = 0, W = 1)$tauL0[1, ]
  want <- c(0, -0.03, -0.0879, -0.171537, -0.27868311)
  if (max(abs(got - want)) > 1e-10)
    stop("route_c self-test failed: got ", paste(signif(got, 8), collapse = " "))
})
mu0_of <- function(ice, psi) sapply(1:M, function(m) NZ(ice[[m]]$Gb[, 1]) - NZ(ice[[m]]$Fb[[1]]) %*% psi)
vsmooth <- function(tauL0, V0, W, vgrid) sapply(1:M, function(m) {
  f <- lm(tauL0[, m] ~ ns(V0, df = 3), weights = W); predict(f, newdata = data.frame(V0 = vgrid)) })

## ---------------------------------------------------------------------------
## 6. Cell spec, one analysis, intervals, one replicate
## ---------------------------------------------------------------------------
mk <- function(id, e, mu, K, aug) list(id = id, e = e, mu = mu, K = K, aug = aug)
CELLS <- list(mk(1,"correct","correct","correct","assembled"),
              mk(2,"omitL",  "correct","correct","assembled"),
              mk(3,"correct","degraded","correct","assembled"),
              mk(4,"omitL",  "degraded","correct","assembled"),
              mk(5,"correct","correct","interceptU","assembled"),
              mk(6,"correct","correct","correct","off"),
              mk(7,"correct","correct","interceptU","off"),
              mk(8,"omitL",  "correct","interceptU","assembled"))

analyze <- function(d, W, cell, vgrid = c(-1, 0, 1)) {
  e <- fit_e(d, W, cell$e); K <- fit_K(d, W, cell$K)
  ice <- qfix_ICE(d, W, fit_ICE(d, W, cell$mu), cell$mu)   
  as <- assemble(d, W, e, K, ice, aug = cell$aug, centre = "ICE"); psi <- solve_psi(as, d$n)
  rc <- route_c(mu0_of(ice, psi), psi, d$V0, W)
  tv <- vsmooth(rc$tauL0, d$V0, W, vgrid)
  hs <- assemble(d, W, e, K, ice, aug = "off", centre = "none"); psi_h <- solve_psi(hs, d$n)   
  list(psi = psi, tau = rc$tauhat, tauv = tv, viol = rc$viol_rate, psi_hsm = psi_h, as = as, sv = svd(as$M)$d)
}
sandwich_fixed <- function(as, psi, n) {          
  U <- as$Ub - t(apply(as$UM, 1, function(r) matrix(r, RB, RB) %*% psi)); Mi <- solve(as$M)
  Mi %*% cov(U) %*% t(Mi) / n }
run_rep <- function(cell, rep, layer = "G3", n = 6000, S = 400, seed0 = 70000) {
  d <- gen_obs(n, layer, seed = seed0 + rep)     
  pt <- analyze(d, rep(1, n), cell)
  Vf <- sandwich_fixed(pt$as, pt$psi, n)
  draws <- replicate(S, { w <- rgamma(n, 1); w <- w/mean(w); a <- analyze(d, w, cell); c(a$psi, a$tau) })
  list(psi = pt$psi, tau = pt$tau, tauv = pt$tauv, viol = pt$viol, psi_hsm = pt$psi_hsm,
       sv_ratio = min(pt$sv)/max(pt$sv), se_fixed = sqrt(diag(Vf)),
       pb_mean = rowMeans(draws), pb_sd = apply(draws, 1, sd),
       lo = apply(draws, 1, quantile, .025), hi = apply(draws, 1, quantile, .975))
}
