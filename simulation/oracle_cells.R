## ============================================================================
## oracle_cells.R -- BASE oracle machinery for the oracle duplicates of the
## simulation cells. Needed by oracle_cells_v2.R and
## run_oracle.R; source it after obs_pipeline.R and truths.R.
##
## It builds an ice-shaped object in which the fitted nuisance
## pieces are replaced by ORACLE values, obtained by nested forward simulation
## of the true process from each subject's observed history, with censoring
## off. The object is then passed to the UNMODIFIED assemble().
##
## Functions: oracle_stage1(), build_oracle_ice(), analyze_oracle(),
## run_rep_oracle().
##
## Oracle objects are population functionals of the observed histories, so
## they are computed once per replicate and reused across all posterior
## bootstrap draws.
## ============================================================================

## stage-1 oracle at decision j
oracle_stage1 <- function(d, j, nsim = 200, layer = "G3", par = PAR) {
  ly <- LAYER[[layer]]; n <- d$n; pw <- post_W(d, j, ly$phi_AL)
  g_star <- matrix(0, n, M); f_star <- lapply(1:M, function(m) matrix(0, n, RB))
  for (s in seq_len(nsim)) {
    Wd <- rnorm(n, pw$mean, pw$sd); Lc <- Lat(d, j); alive <- obsK(d, j); Tsim <- rep(Inf, n)
    Aprev <- if (j > 0) Aat(d, j-1) else 0
    Zacc <- lapply(1:M, function(m) matrix(0, n, RB))
    for (u in (j+1):M) { jj <- u - 1                        
      if (jj > j) { Lc <- 0.5*Lc + ly$phi_AL*Aprev + 0.3*Wd + rnorm(n, 0, 0.5) }
      Ac <- if (jj == j) Aat(d, j) else                     
              rbinom(n, 1, expit(par$alpha_e + 0.8*Lc + 0.5*Aprev + 0.3*d$V0))
      for (m in u:M) Zacc[[m]] <- Zacc[[m]] + alive * Ac * Bfun(jj, m, d$V0)
      f <- rbinom(n, 1, expit(par$alpha_Y + 0.6*Lc - ly$beta_A*(1+0.3*d$V0)*Ac)) == 1
      Tsim[alive & f & !is.finite(Tsim)] <- u; alive <- alive & !f; Aprev <- Ac }
    for (m in (j+1):M) { g_star[, m] <- g_star[, m] + (m - pmin(Tsim, m))
                         f_star[[m]] <- f_star[[m]] + Zacc[[m]] }
  }
  list(g = g_star/nsim, f = lapply(f_star, function(x) x/nsim))
}

## the ice-shaped oracle object assemble() consumes with centre = "ICE"
build_oracle_ice <- function(d, layer, nsim = 200) {
  out <- lapply(1:M, function(m) list(
    G1 = matrix(0, d$n, m), Gb = matrix(0, d$n, m),
    F1 = lapply(1:m, function(u) matrix(0, d$n, RB)),
    Fb = lapply(1:m, function(u) matrix(0, d$n, RB))))
  for (k in 0:(M-1)) {                                     # stage-2 oracle: centering (a*, c*)
    om <- oracle_mu(d, k, nsim = nsim, layer = layer)
    for (m in (k+1):M) { out[[m]]$Gb[, k+1] <- om$a[, m]; out[[m]]$Fb[[k+1]] <- om$c[[m]] }
  }
  for (j in 0:(M-1)) {                                     # stage-1 oracle: augmentation (g, F-part of h)
    os <- oracle_stage1(d, j, nsim = nsim, layer = layer) 
    for (m in (j+1):M) { out[[m]]$G1[, j+1] <- os$g[, m]; out[[m]]$F1[[j+1]] <- os$f[[m]] }
  }
  out
}

analyze_oracle <- function(d, W, cell, orc, vgrid = c(-1, 0, 1)) {
  e <- fit_e(d, W, cell$e); K <- fit_K(d, W, cell$K)
  as <- assemble(d, W, e, K, orc, aug = cell$aug, centre = "ICE"); psi <- solve_psi(as, d$n)
  rc <- route_c(mu0_of(orc, psi), psi, d$V0, W)
  tv <- vsmooth(rc$tauL0, d$V0, W, vgrid)
  hs <- assemble(d, W, e, K, orc, aug = "off", centre = "none"); psi_h <- solve_psi(hs, d$n)
  list(psi = psi, tau = rc$tauhat, tauv = tv, viol = rc$viol_rate, psi_hsm = psi_h,
       as = as, sv = svd(as$M)$d)
}

run_rep_oracle <- function(cell, rep, layer, n = 6000, S = 400, seed0 = 70000, nsim = 200) {
  d <- gen_obs(n, layer, seed = seed0 + rep)               
  orc <- build_oracle_ice(d, layer, nsim = nsim)          
  pt <- analyze_oracle(d, rep(1, n), cell, orc)
  Vf <- sandwich_fixed(pt$as, pt$psi, n)
  draws <- replicate(S, { w <- rgamma(n, 1); w <- w/mean(w)
                          a <- analyze_oracle(d, w, cell, orc); c(a$psi, a$tau) })
  list(psi = pt$psi, tau = pt$tau, tauv = pt$tauv, viol = pt$viol, psi_hsm = pt$psi_hsm,
       sv_ratio = min(pt$sv)/max(pt$sv), se_fixed = sqrt(diag(Vf)),
       pb_mean = rowMeans(draws), pb_sd = apply(draws, 1, sd),
       lo = apply(draws, 1, quantile, .025), hi = apply(draws, 1, quantile, .975))
}
