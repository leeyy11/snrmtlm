## ============================================================================
## truths.R -- reference quantities for the three endpoints (Web Appendix C.3-C.4)
##   tau_gform(m)        : two-seed g-formula truth, censoring off
##   S1_true(k | V0 bin) : oracle always-treat survival (column 2 target)
##   psi_proj            : K*_0-weighted root at the TRUE e on the uncensored cohort (G3 target)
##   mu0_true(L0; psi)   : true H_0-conditional centering (for tau_proj)
##   oracle_mu(d,k,m)    : E[c_m|H_k,T>k], E[Z_{k,m}|H_k,T>k] by nested forward simulation
##                         with the exact Gaussian posterior of latent W given the L-history
## Uses obs_pipeline.R conventions.
## ============================================================================
if (!exists("PIPE_VERSION")) source("obs_pipeline.R")

## forward simulation under a fixed regime a (1 or 0), censoring off ---------
sim_regime <- function(N, layer, a, seed, par = PAR) {
  set.seed(seed); ly <- LAYER[[layer]]; V0 <- rnorm(N); W <- rnorm(N)
  L <- numeric(N); T <- rep(Inf, N); alive <- rep(TRUE, N); surv <- matrix(NA, N, M+1); surv[,1] <- TRUE
  for (u in 1:M) { idx <- which(alive)
    L[idx] <- if (u == 1) 0.6*V0[idx] + 0.5*W[idx] + rnorm(length(idx),0,0.5) else 0.5*L[idx] + ly$phi_AL*a + 0.3*W[idx] + rnorm(length(idx),0,0.5)
    lamT <- expit(par$alpha_Y + 0.6*L[idx] - ly$beta_A*(1+0.3*V0[idx])*a)
    f <- rbinom(length(idx),1,lamT)==1; T[idx[f]] <- u; alive[idx[f]] <- FALSE; surv[, u+1] <- alive }
  list(V0 = V0, T = T, surv = surv)
}
truth_gform <- function(layer = "G3", N = 2e6, seeds = c(11, 22)) {   # two-seed check
  est <- sapply(seeds, function(sd) { s1 <- sim_regime(N, layer, 1, sd); s0 <- sim_regime(N, layer, 0, sd+1)
    sapply(1:M, function(m) mean(m - pmin(s1$T, m)) - mean(m - pmin(s0$T, m))) })
  list(tau = rowMeans(est), seed_diff = est[,1] - est[,2], mcse = sqrt(2/N) )
}
S1_true <- function(layer = "G3", N = 2e6, seed = 33, vgrid = c(-1,0,1), bw = 0.1) {   
  s1 <- sim_regime(N, layer, 1, seed)
  t(sapply(vgrid, function(v) { sel <- abs(s1$V0 - v) < bw; colMeans(s1$surv[sel, 1:M, drop=FALSE]) }))  
}

## psi_proj: root at true e, uncensored observational cohort, records weighted by K*_0(k|H_k) ----
Kstar0 <- function(d, k, par = PAR) {         
  if (k == 0) return(rep(1, d$n))
  lam <- sapply(1:k, function(u) expit(par$alpha_C - 0.8*NZ(d$Lat$A[, u]) + 0.7*NZ(d$Lat$L[, u])))
  apply(1 - lam, 1, prod)
}
psi_proj <- function(layer = "G3", N = 4e5, seed = 44) {
  d <- gen_obs(N, layer, seed); d$L <- d$Lat$L; d$A <- d$Lat$A; d$T <- d$Lat$T; d$C <- rep(Inf, N)  
  e <- list(ehat = sapply(0:(M-1), function(k) expit(PAR$alpha_e + 0.8*Lat(d,k) + 0.5*(if (k>0) Aat(d,k-1) else 0) + 0.3*d$V0)))
  K <- list(lam = matrix(0, N, M), cumlog = matrix(0, N, M))                     
  ## with e exact, any H_k-measurable centering yields the same root: use centre="none" (mu = 0)
  ## but weight each at-risk record by K*_0(k|H_k): fold the weight into a per-k reweighted assembly
  Ub <- 0; UM <- 0
  for (k in 0:(M-1)) { w_k <- Kstar0(d, k)
    dk <- d; ok <- obsK(d, k)                                                    
    as <- assemble_k(d, w_k * ok, e, K, k) ; Ub <- Ub + as$b; UM <- UM + as$M }
  as.numeric(solve(UM, Ub))
}
assemble_k <- function(d, W, e, K, k) {        
  n <- d$n; b <- numeric(RB); Mm <- matrix(0, RB, RB); res <- Aat(d,k) - NZ(e$ehat[, k+1])
  for (m in (k+1):M) { B <- Bfun(k, m, d$V0); tm <- Tm(d, m); cm <- m - ifelse(is.finite(tm), tm, m)
    Z <- Reduce(`+`, lapply(k:(m-1), function(j) Aat(d,j)*Bfun(j,m,d$V0)))
    w <- W * res; b <- b + colSums(w * cm * B); Mm <- Mm + crossprod(w * B, Z) }
  list(b = b/n, M = Mm/n)
}
## true mu_{0,m}(L0; psi): E[c_m - Z_{0,m}' psi | L0, T>0] on the reference cohort, flexible regression
mu0_true <- function(psi, layer = "G3", N = 4e5, seed = 55, newL0) {
  d <- gen_obs(N, layer, seed); Tl <- d$Lat$T
  sapply(1:M, function(m) { cm <- m - pmin(Tl, m); Z <- Reduce(`+`, lapply(0:(m-1), function(j) NZ(d$Lat$A[, j+1])*Bfun(j, m, d$V0)))
    H <- cm - as.numeric(Z %*% psi); f <- lm(H ~ ns(L0, 5) * ns(V0, 3), data = data.frame(H = H, L0 = d$Lat$L[,1], V0 = d$V0))
    predict(f, newdata = newL0) })
}
tau_proj <- function(psi, d_eval, W) {         
  mu0 <- mu0_true(psi, newL0 = data.frame(L0 = d_eval$L[,1], V0 = d_eval$V0))
  route_c(mu0, psi, d_eval$V0, W)$tauhat
}

## oracle mu*_{k,m}(H_k): nested forward simulation; W | L-history is Gaussian (W enters lambda_T only via L)
post_W <- function(d, k, phi_AL) {            
  prec <- 1; num <- 0
  for (j in 0:k) { coef <- if (j == 0) 0.5 else 0.3
    obs <- if (j == 0) Lat(d,0) - 0.6*d$V0 else Lat(d,j) - 0.5*Lat(d,j-1) - phi_AL*Aat(d,j-1)
    prec <- prec + coef^2/0.25; num <- num + coef*obs/0.25 }
  list(mean = num/prec, sd = sqrt(1/prec))
}
oracle_mu <- function(d, k, nsim = 200, layer = "G3", par = PAR) {  
  ly <- LAYER[[layer]]; n <- d$n; pw <- post_W(d, k, ly$phi_AL)
  a_star <- matrix(0, n, M); c_star <- lapply(1:M, function(m) matrix(0, n, RB))
  for (s in seq_len(nsim)) {
    Wd <- rnorm(n, pw$mean, pw$sd); Lc <- Lat(d, k); Ac <- integer(n); alive <- obsK(d, k); Tsim <- rep(Inf, n)
    Aprev <- if (k > 0) Aat(d, k-1) else 0
    Zacc <- lapply(1:M, function(m) matrix(0, n, RB))
    for (u in (k+1):M) { j <- u - 1                                     
      if (j > k) { Lc <- 0.5*Lc + ly$phi_AL*Aprev + 0.3*Wd + rnorm(n, 0, 0.5) }
      Ac <- rbinom(n, 1, expit(par$alpha_e + 0.8*Lc + 0.5*Aprev + 0.3*d$V0))        
      for (m in u:M) Zacc[[m]] <- Zacc[[m]] + alive * Ac * Bfun(j, m, d$V0)
      f <- rbinom(n, 1, expit(par$alpha_Y + 0.6*Lc - ly$beta_A*(1+0.3*d$V0)*Ac)) == 1
      Tsim[alive & f & !is.finite(Tsim)] <- u; alive <- alive & !f; Aprev <- Ac }
    for (m in (k+1):M) { a_star[, m] <- a_star[, m] + (m - pmin(Tsim, m)); c_star[[m]] <- c_star[[m]] + Zacc[[m]] }
  }
  list(a = a_star/nsim, c = lapply(c_star, function(x) x/nsim))
}
## To run an oracle-mu cell: build an `ice`-shaped object whose Gb[,k+1] = a*[,m] and Fb[[k+1]] = c*[[m]]
## for every (k,m), and G1/F1 from the same oracle started at each u (aug components), then call assemble().

TRUTHS_LOADED <- TRUE
