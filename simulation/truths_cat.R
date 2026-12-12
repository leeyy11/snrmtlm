## ============================================================================
## truths_cat.R -- scoring targets for the categorical layer G4 (Web App. C.6)
##   source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")
##   Objects:
##     sim_regime_cat   forward simulation under a constant level, censoring off
##     truth_gform_cat  tau_j(m) = E[c_m^{bar j}] - E[c_m^{bar 0}], two-seed check
##     sim_regime_merged_cat  forward simulation under the STOCHASTIC merged
##                      regime (Web App. C.6): at every decision
##                      an ACTIVE level is drawn from its conditional law
##                      P(A_k = j | H_k, A_k > 0) evaluated along the
##                      counterfactual path -- NOT a mixture of constant-level
##                      regimes in the observed proportions
##     truth_gform_merged_cat  tau_{1,2}(m) of the stochastic merged regime
##                      vs never-treat, two-seed protocol (the K8c truth)
##     S_true_cat       oracle S^{bar j}_k(v) by level (rows v, cols k = 0..M-1)
##     Kstar0_cat       prod_{u<=k}(1 - lamC_true(u)) along the latent path
##     psi_proj_cat     g-estimation projection root at the TRUE multinomial e on
##                      the uncensored cohort, K*_0-weighted (unstructured, dose,
##                      or "merged": the collapsed J=1 analysis scored in K8c,
##                      with the true collapsed propensity e = P_1 + P_2 and
##                      K*_0 computed from the ORIGINAL levels)
##     mu0_true_cat     true never-treat RMTL given (L0, V0), W marginalised
##     tau_proj_cat     per-level recursion at (psi_proj, mu0_true)
## ============================================================================
TRUTHS_CAT_LOADED <- TRUE
stopifnot(exists("CAT_VERSION"))

sim_regime_cat <- function(N, config, level, seed, par = PAR_CAT) {
  set.seed(seed); cf <- LAYER_CAT[[config]]; aY <- par$alpha_Y[[config]]
  V0 <- rnorm(N); W <- rnorm(N); L <- numeric(N); T <- rep(Inf, N); alive <- rep(TRUE, N)
  surv <- matrix(NA, N, M + 1); surv[, 1] <- TRUE
  eff <- if (level > 0) cf$betaA[level] else 0; ph <- if (level > 0) cf$phi[level] else 0
  for (u in 1:M) { idx <- which(alive)
    L[idx] <- if (u == 1) 0.6 * V0[idx] + 0.5 * W[idx] + rnorm(length(idx), 0, 0.5)
              else 0.5 * L[idx] + ph + 0.3 * W[idx] + rnorm(length(idx), 0, 0.5)
    lamT <- expit(aY + 0.6 * L[idx] - (1 + 0.3 * V0[idx]) * eff)
    f <- rbinom(length(idx), 1, lamT) == 1; T[idx[f]] <- u; alive[idx[f]] <- FALSE; surv[, u + 1] <- alive }
  list(V0 = V0, T = T, surv = surv) }

## STOCHASTIC merged regime: everyone is treated at every decision; the
## active level j in `levels` is drawn with probability P_j / sum_{l in levels} P_l,
## the P's from mlogit_probs_true evaluated at the counterfactual (L_k, A_{k-1}, V0).
sim_regime_merged_cat <- function(N, config, levels = 1:PAR_CAT$J, seed, par = PAR_CAT) {
  set.seed(seed); cf <- LAYER_CAT[[config]]; b0 <- par$b0[[config]]; aY <- par$alpha_Y[[config]]
  V0 <- rnorm(N); W <- rnorm(N); L <- numeric(N); T <- rep(Inf, N); alive <- rep(TRUE, N)
  Aprev <- rep(0L, N); surv <- matrix(NA, N, M + 1); surv[, 1] <- TRUE
  for (u in 1:M) { idx <- which(alive); ni <- length(idx)
    if (ni) {
      L[idx] <- if (u == 1) 0.6 * V0[idx] + 0.5 * W[idx] + rnorm(ni, 0, 0.5)
                else 0.5 * L[idx] + lvl_of(Aprev[idx], cf$phi) + 0.3 * W[idx] + rnorm(ni, 0, 0.5)
      P <- mlogit_probs_true(L[idx], Aprev[idx], V0[idx], b0, par)[, levels, drop = FALSE]
      P <- P / rowSums(P)
      cum <- t(apply(P, 1, cumsum)); if (length(levels) == 1L) cum <- matrix(cum, ncol = 1)
      Acur <- levels[pmin(rowSums(runif(ni) > cum) + 1L, length(levels))]
      lamT <- expit(aY + 0.6 * L[idx] - (1 + 0.3 * V0[idx]) * lvl_of(Acur, cf$betaA))
      f <- rbinom(ni, 1, lamT) == 1
      T[idx[f]] <- u; alive[idx[f]] <- FALSE; Aprev[idx] <- Acur
    }
    surv[, u + 1] <- alive }
  list(V0 = V0, T = T, surv = surv) }

truth_gform_merged_cat <- function(config, levels = 1:PAR_CAT$J, N = 2e6, seeds = c(11, 22), par = PAR_CAT) {
  est <- lapply(seeds, function(sd) { s0 <- sim_regime_cat(N, config, 0, sd, par)
    s1 <- sim_regime_merged_cat(N, config, levels, sd + 101, par)
    matrix(sapply(1:M, function(m) mean(m - pmin(s1$T, m)) - mean(m - pmin(s0$T, m))), nrow = 1) })
  tau <- Reduce(`+`, est) / length(est)
  list(tau = tau, seed_diff = est[[1]] - est[[2]], mcse = sqrt(2 / N)) }

truth_gform_cat <- function(config, N = 2e6, seeds = c(11, 22), par = PAR_CAT) {
  J <- par$J
  est <- lapply(seeds, function(sd) { s0 <- sim_regime_cat(N, config, 0, sd, par)
    t(sapply(1:J, function(l) { s1 <- sim_regime_cat(N, config, l, sd + l, par)
      sapply(1:M, function(m) mean(m - pmin(s1$T, m)) - mean(m - pmin(s0$T, m))) })) })   
  tau <- Reduce(`+`, est) / length(est)
  list(tau = tau, tau_diff = if (J >= 2) tau[J, ] - tau[1, ] else NULL,
       seed_diff = est[[1]] - est[[2]], mcse = sqrt(2 / N)) }

S_true_cat <- function(config, level, N = 2e6, seed = 33, vgrid = c(-1, 0, 1), bw = 0.1, par = PAR_CAT) {
  s1 <- sim_regime_cat(N, config, level, seed, par)
  t(sapply(vgrid, function(v) { sel <- abs(s1$V0 - v) < bw; colMeans(s1$surv[sel, 1:M, drop = FALSE]) })) }

Kstar0_cat <- function(d, k, par = PAR_CAT) {
  if (k == 0) return(rep(1, d$n)); aC <- par$alpha_C[[d$config]]
  lam <- sapply(1:k, function(u) expit(aC + lvl_of(NZ(d$Lat$A[, u]), par$gammaC) + 0.7 * NZ(d$Lat$L[, u])))
  apply(matrix(1 - lam, ncol = k), 1, prod) }

## root at the true e, uncensored latent cohort, records weighted by K*_0(k|H_k); no ridge.
psi_proj_cat <- function(config, blip_name = "unstructured", N = 4e5, seeds = c(44, 45), par = PAR_CAT) {
  merged <- identical(blip_name, "merged")
  one <- function(seed) {
    d <- gen_obs_cat(N, config, seed, par); d$L <- d$Lat$L; d$A <- d$Lat$A; d$T <- d$Lat$T; d$C <- rep(Inf, N)
    Aorig <- d$Lat$A; dK <- d                                                   
    if (merged) d <- collapse_levels(d, 1L, 2L)
    blip <- set_J(BLIP[[if (merged) "unstructured" else blip_name]], d$J); p <- blip$RBc; b0 <- par$b0[[config]]
    basis <- ebasis_cat(d$J, TRUE)
    b <- numeric(p); Mm <- matrix(0, p, p)
    for (k in 0:(M - 1)) {
      ok <- obsK(d, k); okw <- which(ok); w_k <- Kstar0_cat(dK, k, par) * ok
      Alag <- if (k > 0) NZ(Aorig[, k]) else rep(0L, N)
      Pt <- mlogit_probs_true(Lat(d, k), Alag, d$V0, b0, par)                     
      et <- if (merged) matrix(rowSums(Pt), ncol = 1)
            else if (blip$type == "dose") Pt %*% blip$score else Pt
      res <- (Tf(d, k, blip) - et) * ok
      df <- df_e_cat(d, k, d$J)                                                   
      for (m in (k + 1):M) {
        Dx <- kronrows(res, Bfun(k, m, d$V0)); cm <- m - pmin(d$T, m)
        Z <- Reduce(`+`, lapply(k:(m - 1), function(j) Zinc(d, j, m, blip)))
        af <- fit_lm(basis, df[okw, , drop = FALSE], cm[okw], w_k[okw])
        a <- rep(0, N); a[okw] <- pred(af, df[okw, , drop = FALSE])
        cc <- matrix(0, N, p)
        for (r in 1:p) { cf <- fit_lm(basis, df[okw, , drop = FALSE], Z[okw, r], w_k[okw])
          cc[okw, r] <- pred(cf, df[okw, , drop = FALSE]) }
        b <- b + colSums(w_k * (cm - a) * Dx) / N
        Mm <- Mm + crossprod(w_k * Dx, Z - cc) / N
      }
    }
    as.numeric(solve(Mm, b))
  }
  roots <- sapply(seeds, one)                                                     
  psi <- rowMeans(roots)
  attr(psi, "seed_half") <- max(abs(roots - psi))
  attr(psi, "seed_se")   <- if (length(seeds) >= 2) apply(roots, 1, sd) / sqrt(length(seeds)) else rep(NA_real_, length(psi))
  attr(psi, "roots")     <- roots
  psi }


mu0_true_cat <- function(config, L0, V0, nsim = 400, seed = 55, par = PAR_CAT) {
  set.seed(seed); n <- length(L0); aY <- par$alpha_Y[[config]]; acc <- matrix(0, n, M)
  for (s in seq_len(nsim)) {
    Wd <- rnorm(n, L0 - 0.6 * V0, sqrt(0.5)); Lc <- L0; alive <- rep(TRUE, n); Tsim <- rep(Inf, n)
    for (u in 1:M) { if (u > 1) Lc <- 0.5 * Lc + 0.3 * Wd + rnorm(n, 0, 0.5)
      f <- rbinom(n, 1, expit(aY + 0.6 * Lc)) == 1
      Tsim[alive & f] <- u; alive <- alive & !f }
    acc <- acc + sapply(1:M, function(m) m - pmin(Tsim, m)) }
  acc / nsim }
tau_proj_cat <- function(psi, d_eval, W, config, blip_name = "unstructured", nsim = 400, par = PAR_CAT) {
  blip <- set_J(BLIP[[blip_name]], d_eval$J)
  mu0 <- mu0_true_cat(config, d_eval$L[, 1], d_eval$V0, nsim = nsim, par = par)
  route_c_cat(mu0, psi, d_eval$V0, W, blip)$tau }
