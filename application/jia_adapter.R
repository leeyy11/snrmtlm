## ============================================================================
## jia_adapter.R -- binds obs_pipeline.R to the application data: design-
## matrix builders for the treatment, censoring and centering models with
## the bases of jia_config.R. The treatment model is fitted among children
## still on adalimumab at the previous decision; e-hat = 0 for prior
## stoppers. The estimating core of obs_pipeline.R is not changed.
## ============================================================================

ADAPTER_VERSION <- "release-1"
Xat <- function(d, nm, k) NZ(d$X[[nm]][, k + 1])   

jia_bind <- function(d, cfg = JIA) {
  M  <<- d$M                                       
  cat(sprintf(">>> adapter %s bound | M=%d | e-model: MONOTONE (fit among continuers, e=0 for prior stoppers)\n",
              ADAPTER_VERSION, M))

  base_df <- function(d) d$B0                     

  ## --- treatment model: one logistic per decision k, basis_e -----------------
  df_e <<- function(d, k) {
    out <- data.frame(V0 = d$V0, Alag = if (k > 0) Aat(d, k - 1) else 0)
    for (z in cfg$tv_cols) out[[z]] <- Xat(d, z, k)
    cbind(out, base_df(d))
  }
  fit_e <<- function(d, W, route = "correct") {
    basis <- cfg$basis_e
    fits <- vector("list", M); eh <- matrix(NA_real_, d$n, M)
    for (k in 0:(M - 1)) {
      atr <- obsK(d, k)
      on  <- if (k > 0) atr & (Aat(d, k - 1) == 1) else atr  
      rs  <- which(on); df <- df_e(d, k)
      fits[[k + 1]] <- fit_glm(basis, df[rs, ], d$A[rs, k + 1], W[rs])
      eh[rs, k + 1] <- pred(fits[[k + 1]], df[rs, ])
      off <- which(atr & !on)                                  
      if (length(off)) eh[off, k + 1] <- 0
    }
    list(fits = fits, ehat = eh)
  }

  ## --- censoring model: pooled discrete hazard on the SURVIVOR risk set ------
  df_K <<- function(d, u) {
    out <- data.frame(uu = factor(u, levels = 1:M), A = Aat(d, u - 1), V0 = d$V0)
    for (z in cfg$tv_cols) out[[z]] <- Xat(d, z, u - 1)
    cbind(out, base_df(d))
  }
  fit_K <<- function(d, W, route = "correct") {
    basis <- cfg$basis_K
    rows <- do.call(rbind, lapply(1:M, function(u) {
      rs <- which((d$T > u) & (d$C >= u - 1))              # survivor convention (tie rule)
      cbind(df_K(d, u)[rs, ], y = Du(d, u)[rs], w = W[rs]) }))
    f <- fit_glm(basis, rows, rows$y, rows$w)
    lam <- matrix(NA_real_, d$n, M)
    for (u in 1:M) { rs <- which(obsK(d, u - 1)); lam[rs, u] <- pred(f, df_K(d, u)[rs, ]) }
    cl <- t(apply(log(1 - NZ(lam)), 1, cumsum))
    list(fit = f, lam = lam, cumlog = cl)
  }

  ## --- ICE / augmentation history at decision j ------------------------------
  df_H <<- function(d, j) {
    out <- data.frame(V0 = d$V0,
                      Alag = if (j > 0) Aat(d, j - 1) else 0,
                      Aj   = Aat(d, j))
    for (z in cfg$tv_cols) { out[[z]] <- Xat(d, z, j)
      out[[paste0(z, "_lag")]] <- if (j > 0) Xat(d, z, j - 1) else 0 }
    cbind(out, base_df(d))
  }
  ICE_BASIS <<- list(correct = list(s1 = cfg$basis_s1, s2 = cfg$basis_s2))

  invisible(TRUE)
}

## the single real-data configuration
JIA_CELL <- list(id = 1L, e = "correct", mu = "correct", K = "correct", aug = "assembled")
