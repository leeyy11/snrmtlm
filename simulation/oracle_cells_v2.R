## ============================================================================
## oracle_cells_v2.R -- SURVIVOR-CONDITIONED stage-1 oracle components.
## An ADD-ON to oracle_cells.R.
##
## It keeps the centering components built here and overwrites only G1 / F1 with
## versions that condition on T > u, which is what the augmentation requires.
##
## build_oracle_ice_surv() calls build_oracle_ice() from oracle_cells.R, keeps
## its centering components (Gb / Fb) and overwrites only G1 / F1.
## ============================================================================

oracle_stage1_surv <- function(d, j, nsim = 200, layer = "G2", par = PAR) {
  ly <- LAYER[[layer]]; n <- d$n; pw <- post_W(d, j, ly$phi_AL)
  u0 <- j + 1                                              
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
      if (u > u0) {                                        
        f <- rbinom(n, 1, expit(par$alpha_Y + 0.6*Lc - ly$beta_A*(1+0.3*d$V0)*Ac)) == 1
        Tsim[alive & f & !is.finite(Tsim)] <- u; alive <- alive & !f }
      Aprev <- Ac }
    for (m in (j+1):M) { g_star[, m] <- g_star[, m] + (m - pmin(Tsim, m))
                         f_star[[m]] <- f_star[[m]] + Zacc[[m]] }
  }
  list(g = g_star/nsim, f = lapply(f_star, function(x) x/nsim))
}

build_oracle_ice_surv <- function(d, layer, nsim = 200) {
  out <- build_oracle_ice(d, layer, nsim = nsim)           # centering (Gb/Fb) identical: oracle_mu of oracle_cells.R
  for (j in 0:(M-1)) {                                     # overwrite stage-1 slots with T>u conditioning
    os <- oracle_stage1_surv(d, j, nsim = nsim, layer = layer)
    for (m in (j+1):M) { out[[m]]$G1[, j+1] <- os$g[, m]; out[[m]]$F1[[j+1]] <- os$f[[m]] }
  }
  out
}
