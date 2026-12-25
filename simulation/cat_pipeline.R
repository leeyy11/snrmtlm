## ============================================================================
## cat_pipeline.R -- CATEGORICAL-TREATMENT overlay for the SNRMTLM pipeline
##
## Implements categorical extension and the G4 simulation
## layer of the main text on top of obs_pipeline.R, which must
## be sourced first and is NOT modified:
##     source("obs_pipeline.R"); source("cat_pipeline.R")
##
## The assembly uses the survivor convention of obs_pipeline.R: IPCW
## denominator K_k(min(T-1,m)) and augmentation at-risk set
##
## REUSED FROM obs_pipeline.R (asserted below): M, RB, RIDGE_EPS, PIPE_VERSION,
##   expit, NZ, Bfun, mkX, fit_lm, fit_glm, pred, MASS_ginv, obsK, Yu, Du,
##   delKm, Tm, Aat, Lat, Kpath, route_c, project_cone, mu0_of, vsmooth.
##
## WHAT CHANGES:
##   blip     : level-specific  gamma = {1(a) (x) B}' psi,  psi in R^{J*RB}
##              or dose-structured gamma = s(a) B' psi,     psi in R^{RB}
##   centering: 1(A_k) - e_k(H_k)  (multinomial propensity vector, n x J)
##              or s(A_k) - sbar_k(H_k)  (scalar, dose blip)
##   dose     : Z_{k,m} = sum_j 1(A_j) (x) B(j,m,V0)   (n x J*RB)
## ============================================================================
CAT_VERSION <- "2026-10-21-cat-PROPOSED"   # version tag written into every result file
stopifnot(exists("PIPE_VERSION"), exists("RIDGE_EPS"), exists("Bfun"), exists("NZ"),
          exists("fit_lm"), exists("fit_glm"), exists("pred"), exists("mkX"),
          exists("obsK"), exists("Yu"), exists("Du"), exists("delKm"), exists("Tm"),
          exists("Aat"), exists("Lat"), exists("Kpath"), exists("route_c"),
          exists("mu0_of"), exists("vsmooth"), exists("MASS_ginv"))
if (PIPE_VERSION != "2026-12-21")
  warning("cat_pipeline.R was written against PIPE_VERSION 2026-12-21; found ", PIPE_VERSION)

## ---------------------------------------------------------------------------
## 0. Level helpers
## ---------------------------------------------------------------------------
lvl_of <- function(a, vec) {                 
  out <- numeric(length(a)); pos <- which(a > 0); out[pos] <- vec[a[pos]]; out }
Ind <- function(d, k, J = d$J) {             
  a <- Aat(d, k); matrix(vapply(1:J, function(l) as.numeric(a == l), numeric(length(a))), ncol = J) }
kronrows <- function(Tm, B) {                
  Jb <- ncol(Tm); RBl <- ncol(B); out <- matrix(0, nrow(B), Jb * RBl)
  for (l in 1:Jb) out[, (l - 1) * RBl + 1:RBl] <- Tm[, l] * B
  out }

## ---------------------------------------------------------------------------
## 1. Blip specifications
## ---------------------------------------------------------------------------
BLIP <- list(unstructured = list(type = "unstructured"),
             dose         = list(type = "dose", score = c(0.5, 1)))  
set_J <- function(blip, J) {
  blip$J <- as.integer(J)
  if (blip$type == "dose") { stopifnot(length(blip$score) >= J); blip$score <- blip$score[1:J]
    blip$Jb <- 1L; blip$RBc <- RB
  } else { blip$Jb <- as.integer(J); blip$RBc <- as.integer(J * RB) }
  blip }
Tf <- function(d, k, blip) {                 
  if (blip$type == "dose") matrix(lvl_of(Aat(d, k), blip$score), ncol = 1) else Ind(d, k, blip$J) }
Zinc <- function(d, j, m, blip) kronrows(Tf(d, j, blip), Bfun(j, m, d$V0))   
psi_block <- function(psi, l, blip) {       
  if (blip$type == "dose") blip$score[l] * psi else psi[(l - 1) * RB + 1:RB] }

## ---------------------------------------------------------------------------
## 2. Weighted baseline-category (multinomial) logit, Newton-Raphson.
## ---------------------------------------------------------------------------
fit_mlogit <- function(basis, df, y, w, J, maxit = 100L, tol = 1e-10) {
  X <- mkX(basis, df); n <- nrow(X); p <- ncol(X)
  Y <- matrix(0, n, J); for (l in 1:J) Y[, l] <- as.numeric(y == l)
  probs <- function(beta) { eta <- pmin(X %*% beta, 30); E <- exp(eta); E / (1 + rowSums(E)) }
  llik  <- function(beta) { eta <- pmin(X %*% beta, 30); sum(w * (rowSums(Y * eta) - log1p(rowSums(exp(eta))))) }
  beta <- matrix(0, p, J); cur <- llik(beta)
  for (it in seq_len(maxit)) {
    P <- probs(beta)
    g <- as.vector(crossprod(X, w * (Y - P)))                        
    H <- matrix(0, p * J, p * J)
    for (l in 1:J) for (k in 1:J) {
      v <- w * P[, l] * ((l == k) - P[, k])
      H[(l - 1) * p + 1:p, (k - 1) * p + 1:p] <- -crossprod(X, v * X) }
    step <- tryCatch(solve(H, g), error = function(e) as.numeric(MASS_ginv(H) %*% g))
    t <- 1; newb <- beta - t * matrix(step, p, J); nl <- llik(newb)
    while (nl < cur - 1e-10 && t > 1e-4) { t <- t / 2; newb <- beta - t * matrix(step, p, J); nl <- llik(newb) }
    done <- abs(nl - cur) < tol * (abs(cur) + 1); beta <- newb; cur <- nl
    if (done) break
  }
  list(basis = basis, coef = beta, fam = "mlogit", J = J, iter = it) }
pred_mlogit <- function(f, df) { eta <- pmin(mkX(f$basis, df) %*% f$coef, 30); E <- exp(eta); E / (1 + rowSums(E)) }

## ---------------------------------------------------------------------------
## 3. Nuisances
## ---------------------------------------------------------------------------
dum_cols <- function(a, J, prefix) {         
  out <- as.data.frame(matrix(vapply(1:J, function(l) as.numeric(a == l), numeric(length(a))), ncol = J))
  names(out) <- paste0(prefix, 1:J); out }
df_e_cat <- function(d, k, J = d$J) cbind(data.frame(V0 = d$V0, L = Lat(d, k)),
                                           dum_cols(if (k > 0) Aat(d, k - 1) else rep(0, d$n), J, "Alag"))
ebasis_cat <- function(J, withL = TRUE) paste(c("V0", if (withL) "L", paste0("Alag", 1:J)), collapse = " + ")

fit_e_cat <- function(d, W, route = "multinomial", blip) {
  J <- d$J
  basis <- switch(route, multinomial = ebasis_cat(J, TRUE), collapsed = ebasis_cat(J, TRUE),
                  dose_lm = ebasis_cat(J, TRUE), omitL = ebasis_cat(J, FALSE), stop("unknown e route: ", route))
  if (route == "dose_lm" && blip$type != "dose") stop("dose_lm centering requires the dose blip")
  if (route == "collapsed") {
    num <- numeric(J); den <- 0
    for (k in 0:(M - 1)) { rs <- which(obsK(d, k)); a <- d$A[rs, k + 1]; tr <- a > 0
      for (l in 1:J) num[l] <- num[l] + sum(W[rs][tr] * (a[tr] == l)); den <- den + sum(W[rs][tr]) }
    pi_split <- num / den
  }
  fits <- vector("list", M); eh <- vector("list", M)
  for (k in 0:(M - 1)) {
    rs <- which(obsK(d, k)); df <- df_e_cat(d, k, J); a <- d$A[rs, k + 1]
    if (route == "dose_lm") {
      f <- fit_lm(basis, df[rs, , drop = FALSE], lvl_of(a, blip$score), W[rs])
      E <- matrix(NA_real_, d$n, 1); E[rs, 1] <- pred(f, df[rs, , drop = FALSE])
    } else if (route == "collapsed") {
      f <- fit_glm(basis, df[rs, , drop = FALSE], as.numeric(a > 0), W[rs])
      E <- matrix(NA_real_, d$n, J); E[rs, ] <- outer(pred(f, df[rs, , drop = FALSE]), pi_split)
    } else if (J == 1L) {                                            # reduction to the binary logistic
      f <- fit_glm(basis, df[rs, , drop = FALSE], a, W[rs])
      E <- matrix(NA_real_, d$n, 1); E[rs, 1] <- pred(f, df[rs, , drop = FALSE])
    } else {
      f <- fit_mlogit(basis, df[rs, , drop = FALSE], a, W[rs], J)
      E <- matrix(NA_real_, d$n, J); E[rs, ] <- pred_mlogit(f, df[rs, , drop = FALSE])
    }
    if (blip$type == "dose" && route != "dose_lm") E <- E %*% blip$score  
    fits[[k + 1]] <- f; eh[[k + 1]] <- E
  }
  list(fits = fits, ehat = eh, route = route) }

df_K_cat <- function(d, u, J = d$J) cbind(data.frame(uu = factor(u, levels = 1:M), L = Lat(d, u - 1), V0 = d$V0),
                                           dum_cols(Aat(d, u - 1), J, "A"))
fit_K_cat <- function(d, W, route = "correct") {
  J <- d$J
  basis <- if (route == "correct") paste(c("uu", "L", paste0("A", 1:J), "V0"), collapse = " + ") else "uu"
  rows <- do.call(rbind, lapply(1:M, function(u) { rs <- which((d$T > u) & (d$C >= u - 1))
    cbind(df_K_cat(d, u, J)[rs, , drop = FALSE], y = Du(d, u)[rs], w = W[rs]) }))
  f <- fit_glm(basis, rows, rows$y, rows$w)
  lam <- matrix(NA_real_, d$n, M)
  for (u in 1:M) { rs <- which(obsK(d, u - 1)); lam[rs, u] <- pred(f, df_K_cat(d, u, J)[rs, , drop = FALSE]) }
  cl <- t(apply(log(1 - NZ(lam)), 1, cumsum))
  list(fit = f, lam = lam, cumlog = cl) }

df_H_cat <- function(d, j, J = d$J) cbind(data.frame(V0 = d$V0, L = Lat(d, j), Llag = if (j > 0) Lat(d, j - 1) else 0),
                                           dum_cols(Aat(d, j), J, "Aj"),
                                           dum_cols(if (j > 0) Aat(d, j - 1) else rep(0, d$n), J, "Alag"))
BASIS_CAT <- function(J) list(
  correct  = list(s1 = paste(c("V0", "L", "Llag", paste0("Aj", 1:J), paste0("Alag", 1:J), "V0:L"), collapse = " + "),
                  s2 = paste(c("V0", "L", "Llag", paste0("Alag", 1:J), "V0:L"), collapse = " + ")),
  degraded = list(s1 = paste(paste0("Aj", 1:J), collapse = " + "), s2 = "1"))

## Two-stage centering recursion (ICE) with the RBc-dimensional dose recursion
fit_ICE_cat <- function(d, W, route = "correct", blip) {
  rb <- BASIS_CAT(d$J)[[route]]; p <- blip$RBc; out <- vector("list", M)
  for (m in 1:M) {
    G1 <- matrix(NA_real_, d$n, m); Gb <- matrix(NA_real_, d$n, m)
    F1 <- vector("list", m); Fb <- vector("list", m)
    fbar_next <- rep(0, d$n); Fbar_next <- matrix(0, d$n, p)
    fits <- vector("list", m)
    for (j in (m - 1):0) {
      ## STAGE 1 (as in obs_pipeline.R):
      Oj <- which(obsK(d, j))                            
      Cj <- which(obsK(d, j + 1))                       
      H <- df_H_cat(d, j)
      yfail <- as.numeric(d$T[Oj] == j + 1); stopifnot(!anyNA(yfail), length(Oj) > 0)
      sp <- fit_lm(rb$s1, H[Oj, , drop = FALSE], yfail, W[Oj])
      ph <- pred(sp, H[Oj, , drop = FALSE])
      if (length(Cj) > 0) {                              
        yc <- fbar_next[Cj]; stopifnot(!anyNA(yc), !anyNA(Fbar_next[Cj, ]))
        sc <- fit_lm(rb$s1, H[Cj, , drop = FALSE], yc, W[Cj])
        fc <- pred(sc, H[Oj, , drop = FALSE])
        Sc <- lapply(1:p, function(r) fit_lm(rb$s1, H[Cj, , drop = FALSE], Fbar_next[Cj, r], W[Cj]))
        Fc <- matrix(0, length(Oj), p); for (r in 1:p) Fc[, r] <- pred(Sc[[r]], H[Oj, , drop = FALSE])
      } else {
        sc <- NULL; Sc <- NULL; fc <- rep(0, length(Oj)); Fc <- matrix(0, length(Oj), p)
      }
      G1[Oj, j + 1] <- ph * (m - j - 1) + (1 - ph) * fc
      F1[[j + 1]] <- matrix(NA_real_, d$n, p)
      F1[[j + 1]][Oj, ] <- Zinc(d, j, m, blip)[Oj, , drop = FALSE] + (1 - ph) * Fc
      s2 <- fit_lm(rb$s2, H[Oj, , drop = FALSE], G1[Oj, j + 1], W[Oj]); Gb[Oj, j + 1] <- pred(s2, H[Oj, , drop = FALSE])
      S2 <- lapply(1:p, function(r) fit_lm(rb$s2, H[Oj, , drop = FALSE], F1[[j + 1]][Oj, r], W[Oj]))
      Fb[[j + 1]] <- matrix(NA_real_, d$n, p); for (r in 1:p) Fb[[j + 1]][Oj, r] <- pred(S2[[r]], H[Oj, , drop = FALSE])
      fbar_next <- NZ(Gb[, j + 1]); Fbar_next <- NZ(Fb[[j + 1]])
      fits[[j + 1]] <- list(sp = sp, sc = sc, Sc = Sc, s2 = s2, S2 = S2)
    }
    out[[m]] <- list(G1 = G1, Gb = Gb, F1 = F1, Fb = Fb, fits = fits)
  }
  out }

## survivor-conditioned q slots (qfix_ICE), dose dimension RBc
qfix_ICE_cat <- function(d, W, ice, route = "correct", blip) {
  rb <- BASIS_CAT(d$J)[[route]]; p <- blip$RBc
  for (m in 1:M) for (u in 1:m) {
    j <- u - 1; Oj <- which(obsK(d, j))
    accB <- Zinc(d, j, m, blip)                                             
    if (u == m) { ice[[m]]$G1[Oj, u] <- 0; ice[[m]]$F1[[u]][Oj, ] <- accB[Oj, , drop = FALSE]; next }
    R2 <- which(obsK(d, u)); H <- df_H_cat(d, j)
    yg <- ice[[m]]$Gb[R2, u + 1]; stopifnot(!anyNA(yg))
    sg <- fit_lm(rb$s1, H[R2, , drop = FALSE], yg, W[R2]); ice[[m]]$G1[Oj, u] <- pred(sg, H[Oj, , drop = FALSE])
    for (r in 1:p) { yF <- ice[[m]]$Fb[[u + 1]][R2, r]; stopifnot(!anyNA(yF))
      sF <- fit_lm(rb$s1, H[R2, , drop = FALSE], yF, W[R2])
      ice[[m]]$F1[[u]][Oj, r] <- accB[Oj, r] + pred(sF, H[Oj, , drop = FALSE]) }
  }
  ice }

## ---------------------------------------------------------------------------
## 4. Assembly of U^A = b - M psi in R^{RBc}, column-wise crossproducts.
## ---------------------------------------------------------------------------
assemble_cat <- function(d, W, e, K, ice, blip, aug = "assembled", centre = "ICE") {
  n <- d$n; p <- blip$RBc; Ub <- matrix(0, n, p); UM <- matrix(0, n, p * p)
  addUM <- function(UM, Dw, Zc) { for (c in 1:p) UM[, (c - 1) * p + 1:p] <- UM[, (c - 1) * p + 1:p] + Dw * Zc[, c]; UM }
  for (k in 0:(M - 1)) {
    ok <- obsK(d, k); res <- (Tf(d, k, blip) - NZ(e$ehat[[k + 1]])) * ok         
    for (m in (k + 1):M) {
      Dx <- kronrows(res, Bfun(k, m, d$V0))                                     
      a  <- if (centre == "ICE") NZ(ice[[m]]$Gb[, k + 1]) else 0
      cc <- if (centre == "ICE") NZ(ice[[m]]$Fb[[k + 1]]) else matrix(0, n, p)
      del <- delKm(d, m) & ok
      tt  <- ifelse(d$T <= m, d$T - 1, m)                                       
      Kt  <- Kpath(K, k, tt); cm <- m - Tm(d, m)                                
      Z <- Reduce(`+`, lapply(k:(m - 1), function(j) Zinc(d, j, m, blip)))
      wmain <- del / Kt
      Ub <- Ub + (wmain * (cm - a)) * Dx
      UM <- addUM(UM, wmain * Dx, Z - cc)
      if (aug != "off") {
        acc <- matrix(0, n, p)
        for (u in (k + 1):M) {
          at <- (d$T > u) & (d$C >= u - 1) & ok & (u <= m); if (!any(at)) next
          surp <- (Du(d, u) - NZ(K$lam[, u])) / Kpath(K, k, u) * at
          g_u <- NZ(ice[[m]]$G1[, u]); h_u <- (if (aug == "assembled") acc else 0) + NZ(ice[[m]]$F1[[u]])
          Ub <- Ub + (surp * (g_u - a)) * Dx
          UM <- addUM(UM, surp * Dx, h_u - cc)
          acc <- acc + Zinc(d, u - 1, m, blip)
        }
      }
    }
  }
  b <- colSums(W * Ub) / sum(W); Mm <- matrix(colSums(W * UM) / sum(W), p, p)
  list(b = b, M = Mm, Ub = Ub, UM = UM, p = p) }

solve_psi_cat <- function(as, n, Sigma_inv = diag(as$p) * RIDGE_EPS) {       
  A <- n * crossprod(as$M) + Sigma_inv; psi <- as.numeric(solve(A, n * t(as$M) %*% as$b))
  if (!all(is.finite(psi))) stop("non-finite psi"); psi }
sandwich_fixed_cat <- function(as, psi, n) {
  p <- as$p; U <- as$Ub - t(apply(as$UM, 1, function(r) matrix(r, p, p) %*% psi)); Mi <- solve(as$M)
  Mi %*% cov(U) %*% t(Mi) / n }

## ---------------------------------------------------------------------------
## 5. Route (c) per level with the SHARED never-treat anchor
## ---------------------------------------------------------------------------
route_c_cat <- function(mu0, psi, V0, W, blip) {
  J <- blip$J; out <- lapply(1:J, function(l) route_c(mu0, psi_block(psi, l, blip), V0, W))
  tau <- matrix(unlist(lapply(out, `[[`, "tauhat")), nrow = J, byrow = TRUE)     
  list(tau = tau, tauL0 = lapply(out, `[[`, "tauL0"), viol = vapply(out, `[[`, numeric(1), "viol_rate"),
       tau_diff = if (J >= 2) tau[J, ] - tau[1, ] else NULL) }                   

overlap_cat <- function(e) {                                                    
  Jb <- ncol(e$ehat[[1]])
  mn <- sapply(1:M, function(k) apply(e$ehat[[k]], 2, function(x) min(x, na.rm = TRUE)))
  q01 <- sapply(1:M, function(k) apply(e$ehat[[k]], 2, function(x) quantile(x, 0.01, na.rm = TRUE)))
  list(min = matrix(mn, Jb), q01 = matrix(q01, Jb)) }

collapse_levels <- function(d, from = 1L, into = 2L) {
  relab <- function(A) { A[!is.na(A) & A == from] <- into
    lv <- sort(unique(c(0L, as.integer(A[!is.na(A)])))); A2 <- A
    for (i in seq_along(lv)) A2[!is.na(A) & A == lv[i]] <- i - 1L; A2 }
  d$A <- relab(d$A); d$Lat$A <- relab(d$Lat$A); d$J <- d$J - 1L; d$collapsed <- c(from = from, into = into); d }

## ---------------------------------------------------------------------------
## 6. Cells and one analysis
## ---------------------------------------------------------------------------
mkc <- function(id, blip, e, mu, K, aug, label = paste0("K", id), collapse = FALSE, from = 1L, into = 2L)
  list(id = id, blip = blip, e = e, mu = mu, K = K, aug = aug, label = label, collapse = collapse, from = from, into = into)
CELLS_CAT <- list(
  mkc(1, "unstructured", "multinomial", "correct",  "correct",    "assembled"),
  mkc(2, "unstructured", "omitL",       "correct",  "correct",    "assembled"),
  mkc(3, "unstructured", "collapsed",   "correct",  "correct",    "assembled"),
  mkc(4, "unstructured", "omitL",       "degraded", "correct",    "assembled"),
  mkc(5, "unstructured", "multinomial", "correct",  "interceptU", "assembled"),
  mkc(6, "unstructured", "multinomial", "correct",  "interceptU", "off"),
  mkc(7, "dose",         "dose_lm",     "correct",  "correct",    "assembled"),
  mkc(8, "unstructured", "multinomial", "correct",  "correct",    "assembled", label = "K8"),                 # G4R only
  mkc(9, "unstructured", "multinomial", "correct",  "correct",    "assembled", label = "K8c", collapse = TRUE),
  mkc(10,"dose",         "dose_lm",     "correct",  "correct",    "assembled", label = "K8d"))
CELL_OK <- list(G4null = 1:7, G4P = 1:7, G4N = c(1L, 7L), G4R = 8:10)

analyze_cat <- function(d, W, cell, vgrid = c(-1, 0, 1)) {
  if (isTRUE(cell$collapse)) d <- collapse_levels(d, cell$from, cell$into)
  blip <- set_J(BLIP[[cell$blip]], d$J)
  e <- fit_e_cat(d, W, cell$e, blip); K <- fit_K_cat(d, W, cell$K)
  ice <- qfix_ICE_cat(d, W, fit_ICE_cat(d, W, cell$mu, blip), cell$mu, blip)
  as <- assemble_cat(d, W, e, K, ice, blip, aug = cell$aug, centre = "ICE"); psi <- solve_psi_cat(as, d$n)
  rc <- route_c_cat(mu0_of(ice, psi), psi, d$V0, W, blip)
  tv <- lapply(rc$tauL0, function(tl) vsmooth(tl, d$V0, W, vgrid))
  list(psi = psi, tau = rc$tau, tau_diff = rc$tau_diff, tauv = tv, viol = rc$viol,
       as = as, sv = svd(as$M)$d, overlap = overlap_cat(e), p = blip$RBc, J = d$J, blip = blip$type) }

run_rep_cat <- function(cell, rep, config, n = 6000, S = 400, seed0 = 70000, par = PAR_CAT) {
  d <- gen_obs_cat(n, config, seed = seed0 + rep, par = par)
  pt <- analyze_cat(d, rep(1, n), cell)
  Vf <- sandwich_fixed_cat(pt$as, pt$psi, n)
  dv <- function(a) c(a$psi, as.vector(a$tau[, M]), if (!is.null(a$tau_diff)) a$tau_diff[M])
  draws <- replicate(S, { w <- rgamma(n, 1); w <- w / mean(w); dv(analyze_cat(d, w, cell)) })
  list(psi = pt$psi, tau = pt$tau, tau_diff = pt$tau_diff, tauv = pt$tauv, viol = pt$viol,
       sv_ratio = min(pt$sv) / max(pt$sv), kappa = max(pt$sv) / min(pt$sv), sv = pt$sv,
       overlap_min = pt$overlap$min, se_fixed = sqrt(diag(Vf)), p = pt$p, J = pt$J, blip = pt$blip,
       pb_mean = rowMeans(draws), pb_sd = apply(draws, 1, sd),
       lo = apply(draws, 1, quantile, .025), hi = apply(draws, 1, quantile, .975)) }

## ---------------------------------------------------------------------------
## 7. Generator (latent, then coarsen) -- configurations G4null / G4P / G4N / G4R
## ---------------------------------------------------------------------------
LAYER_CAT <- list(G4null = list(betaA = c(0, 0),       phi = c(0, 0),     freq = c(0.40, 0.25, 0.35)),
                  G4P    = list(betaA = c(0.35, 0.70), phi = c(0.2, 0.4), freq = c(0.40, 0.25, 0.35)),
                  G4N    = list(betaA = c(0.65, 0.70), phi = c(0.2, 0.4), freq = c(0.40, 0.25, 0.35)),
                  G4R    = list(betaA = c(0.35, 0.70), phi = c(0.2, 0.4), freq = c(0.40, 0.03, 0.57)))
PAR_CAT <- list(J = 2L,
  bL = c(0.6, 0.9), bV = c(0.2, 0.3),
  bprev = rbind(c(1.0, 0.5), c(0.5, 1.2)),          
  gammaC = c(-0.5, -0.8),                           
  b0      = list(G4null = c(-0.5, -0.3), G4P = c(-0.5, -0.3), G4N = c(-0.5, -0.3), G4R = c(-3.0, -0.3)),
  alpha_Y = list(G4null = -2.10, G4P = -2.10, G4N = -2.10, G4R = -2.10),
  alpha_C = list(G4null = -2.12, G4P = -2.12, G4N = -2.12, G4R = -2.12),
  calibrated = FALSE)
if (file.exists("par_cat.rds")) { PAR_CAT <- readRDS("par_cat.rds"); cat("cat_pipeline: loaded calibrated par_cat.rds\n") }

mlogit_probs_true <- function(Lk, Alag, V0, b0, par = PAR_CAT) {           
  J <- par$J; eta <- sapply(1:J, function(l) b0[l] + par$bL[l] * Lk + par$bV[l] * V0 +
                              ifelse(Alag > 0, par$bprev[pmax(Alag, 1), l], 0))
  eta <- matrix(eta, ncol = J); E <- exp(pmin(eta, 30)); E / (1 + rowSums(E)) }
draw_level <- function(P) { J <- ncol(P); u <- runif(nrow(P)); cum <- t(apply(P, 1, cumsum))
  if (J == 1) cum <- matrix(cum, ncol = 1); k <- rowSums(u > cum); as.integer(ifelse(k == J, 0L, k + 1L)) }

gen_obs_cat <- function(n, config = "G4P", seed = 1, par = PAR_CAT) {
  set.seed(seed); cf <- LAYER_CAT[[config]]; J <- par$J; b0 <- par$b0[[config]]
  aY <- par$alpha_Y[[config]]; aC <- par$alpha_C[[config]]
  V0 <- rnorm(n); W <- rnorm(n)
  L <- matrix(NA_real_, n, M); A <- matrix(NA_integer_, n, M)
  Tlat <- rep(Inf, n); Clat <- rep(Inf, n); alive <- rep(TRUE, n); followed <- rep(TRUE, n)
  for (u in 1:M) {
    idx <- which(alive); ni <- length(idx); if (ni == 0L) next
    L[idx, u] <- if (u == 1) 0.6 * V0[idx] + 0.5 * W[idx] + rnorm(ni, 0, 0.5)
                 else 0.5 * L[idx, u - 1] + lvl_of(A[idx, u - 1], cf$phi) + 0.3 * W[idx] + rnorm(ni, 0, 0.5)
    Alag <- if (u > 1) A[idx, u - 1] else rep(0L, ni)
    A[idx, u] <- draw_level(mlogit_probs_true(L[idx, u], Alag, V0[idx], b0, par))
    lamT <- expit(aY + 0.6 * L[idx, u] - (1 + 0.3 * V0[idx]) * lvl_of(A[idx, u], cf$betaA))   # NO W
    lamC <- expit(aC + lvl_of(A[idx, u], par$gammaC) + 0.7 * L[idx, u])
    fail <- rbinom(ni, 1, lamT) == 1; drop <- rbinom(ni, 1, lamC) == 1
    Tlat[idx[fail]] <- u; alive[idx[fail]] <- FALSE
    newdrop <- idx[drop & !fail & followed[idx]]
    Clat[newdrop] <- u - 1; followed[newdrop] <- FALSE
  }
  Lobs <- L; Aobs <- A
  for (i in which(is.finite(Clat))) if (Clat[i] + 1 < M) { Lobs[i, (Clat[i] + 2):M] <- NA; Aobs[i, (Clat[i] + 2):M] <- NA }
  Tobs <- ifelse(is.finite(Clat) & Tlat > Clat + 1, Inf, Tlat)
  list(n = n, V0 = V0, W = W, L = Lobs, A = Aobs, T = Tobs, C = Clat,
       Lat = list(L = L, A = A, T = Tlat), J = J, config = config, par = par) }

## realized per-interval level frequencies among the at-risk (latent path), events, drop-out
realized_cat <- function(d) {
  J <- d$J; fr <- numeric(J + 1)
  for (l in 0:J) fr[l + 1] <- mean(sapply(0:(M - 1), function(k) { rs <- which(d$Lat$T > k); mean(d$Lat$A[rs, k + 1] == l) }))
  c(freq = fr, events = mean(is.finite(d$T)), drop = mean(is.finite(d$C))) }

## iterative calibration of (b0, alpha_Y, alpha_C) per configuration
calibrate_cat <- function(configs = names(LAYER_CAT), n = 50000L, iters = 12L, seed = 2026, par = PAR_CAT, verbose = TRUE) {
  lgt <- function(p) log(p / (1 - p)); per <- function(cum) 1 - (1 - cum)^(1 / M)
  for (cfg in configs) {
    tg <- LAYER_CAT[[cfg]]$freq
    for (it in seq_len(iters)) {
      d <- gen_obs_cat(n, cfg, seed = seed + it, par = par); r <- realized_cat(d)
      f <- r[1:(par$J + 1)]
      par$b0[[cfg]] <- par$b0[[cfg]] + (log(tg[-1] / f[-1]) - log(tg[1] / f[1]))
      par$alpha_Y[[cfg]] <- par$alpha_Y[[cfg]] + (lgt(per(0.35)) - lgt(per(r["events"])))
      par$alpha_C[[cfg]] <- par$alpha_C[[cfg]] + (lgt(per(0.30)) - lgt(per(r["drop"])))
      if (verbose) cat(sprintf("  %s it %2d: freq %s | events %.3f drop %.3f | b0 (%s) aY %.3f aC %.3f\n", cfg, it,
          paste(sprintf("%.3f", f), collapse = "/"), r["events"], r["drop"],
          paste(sprintf("%.3f", par$b0[[cfg]]), collapse = ", "), par$alpha_Y[[cfg]], par$alpha_C[[cfg]]))
    }
  }
  par$calibrated <- TRUE; par$stamp <- Sys.time(); par$CAT_VERSION <- CAT_VERSION
  saveRDS(par, "par_cat.rds"); PAR_CAT <<- par
  if (verbose) cat(">>> wrote par_cat.rds (calibrated)\n")
  invisible(par) }
