## ===========================================================================
## g4s_cat.R -- the G4-S variant (prespecified): the G4-P
## generator under the APPLICATION'S TRANSITION
##
## USAGE (server, in order; each stage refuses to run before its inputs):
##   Rscript g4s_cat.R calibrate         (writes par_cat_g4s.rds)
##   Rscript g4s_cat.R reduce            (handshake on G4-S-type data)
##   Rscript g4s_cat.R wiring            (160k vs psi_proj_g4s, z-scored)
##   Rscript g4s_cat.R truths            (PSI_N x PSI_SEEDS precise targets)
##   Rscript g4s_cat.R run <cell> <task> (cell in {1,2}; task 1..20; 25 reps)
##     -> or: sbatch submit_g4s.sh       (submits all 40 tasks)
##   Rscript g4s_cat.R tables            (scores both cells)
##
## TRANSITION LAW. Feasible ACTIVE levels by current state (A_{k-1}):
##   from 0 (stop)     : none  -- absorbing;
##   from 1 (taper)    : {1, 2}  (set TAPER_TO_CONTINUE <- FALSE below if the
##                                data rule out re-escalation);
##   from 2 (continue) : {1, 2}.
## The true law is the G4-P baseline-category logit with infeasible levels'
## exp(eta) set to 0 (renormalized over the feasible set; the reference is
## always feasible). Baseline state is continue, mirroring the cohort.
##
## PRESPECIFIED PREDICTIONS:
##   K1-S (feasible-set propensity, all else correct): psi unbiased within
##        the target-SE-inflated 2-MCSE bar, coverage in [0.93, 0.97].
##   K2-S (propensity omitting L within the feasible set): protected by the
##        M_mu arm up to the ICE-approximation term adjudicated for K2.
##   Naive-e diagnostic (inside K1-S): a multinomial ignoring the structural
##        zeros assigns the absorbed rows a nonzero active probability
##        (reported), where the truth and the feasible-set fit give zero.
## ===========================================================================
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")
arg  <- commandArgs(trailingOnly = TRUE)
stage <- if (length(arg) >= 1) arg[1] else "all"
TAPER_TO_CONTINUE <- TRUE
FEAS_G4S <- list(`0` = integer(0), `1` = if (TAPER_TO_CONTINUE) c(1L, 2L) else c(1L, 2L)[1:2 <= 2], `2` = c(1L, 2L))
if (!TAPER_TO_CONTINUE) FEAS_G4S[["1"]] <- 1L
LAYER_CAT$G4S <- LAYER_CAT$G4P                       
.fail <- function(msg) { cat("\n** G4S GATE FAILED:", msg, "\n"); quit(status = 1) }
.pass <- function(msg) cat("\n** G4S GATE PASSED:", msg, "\n")

## ---- parameters: own file, seeded from G4P ---------------------------------
PAR_G4S <- PAR_CAT
PAR_G4S$b0$G4S <- PAR_CAT$b0$G4P; PAR_G4S$alpha_Y$G4S <- PAR_CAT$alpha_Y$G4P
PAR_G4S$alpha_C$G4S <- PAR_CAT$alpha_C$G4P; PAR_G4S$calibrated_g4s <- FALSE
if (file.exists("par_cat_g4s.rds")) { PAR_G4S <- readRDS("par_cat_g4s.rds")
  cat("g4s_cat: loaded calibrated par_cat_g4s.rds\n") }

## ---- restricted true law and generator -------------------------------------
mlogit_probs_g4s <- function(Lk, Alag, V0, b0, par = PAR_G4S) {
  J <- par$J
  eta <- sapply(1:J, function(l) b0[l] + par$bL[l] * Lk + par$bV[l] * V0 +
                  ifelse(Alag > 0, par$bprev[pmax(Alag, 1), l], 0))
  eta <- matrix(eta, ncol = J); E <- exp(pmin(eta, 30))
  for (st in 0:2) { rows <- which(Alag == st); if (!length(rows)) next
    dead <- setdiff(1:J, FEAS_G4S[[as.character(st)]])
    if (length(dead)) E[rows, dead] <- 0 }
  E / (1 + rowSums(E)) }

gen_obs_g4s <- function(n, seed, par = PAR_G4S) {
  set.seed(seed); cf <- LAYER_CAT$G4S; J <- par$J; b0 <- par$b0$G4S
  aY <- par$alpha_Y$G4S; aC <- par$alpha_C$G4S
  V0 <- rnorm(n); W <- rnorm(n)
  L <- matrix(NA_real_, n, M); A <- matrix(NA_integer_, n, M)
  Tlat <- rep(Inf, n); Clat <- rep(Inf, n); alive <- rep(TRUE, n); followed <- rep(TRUE, n)
  for (u in 1:M) {
    idx <- which(alive); ni <- length(idx); if (ni == 0L) next
    L[idx, u] <- if (u == 1) 0.6 * V0[idx] + 0.5 * W[idx] + rnorm(ni, 0, 0.5)
                 else 0.5 * L[idx, u - 1] + lvl_of(A[idx, u - 1], cf$phi) + 0.3 * W[idx] + rnorm(ni, 0, 0.5)
    Alag <- if (u > 1) A[idx, u - 1] else rep(2L, ni)          # ON TREATMENT AT ENTRY
    A[idx, u] <- draw_level(mlogit_probs_g4s(L[idx, u], Alag, V0[idx], b0, par))
    lamT <- expit(aY + 0.6 * L[idx, u] - (1 + 0.3 * V0[idx]) * lvl_of(A[idx, u], cf$betaA))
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
       Lat = list(L = L, A = A, T = Tlat), J = J, config = "G4S", par = par) }

## ---- feasible-set propensity (M_e = correctness within the feasible set) ---
fit_e_g4s <- function(d, W, route = c("feas", "feas_omitL"), blip) {
  route <- match.arg(route); J <- d$J
  basis <- if (route == "feas") "V0 + L + Alag1" else "V0 + Alag1"
  rows <- list(); ys <- NULL; ws <- NULL; dfs <- NULL
  for (k in 0:(M - 1)) {
    Alag <- if (k > 0) Aat(d, k - 1) else rep(2L, d$n)
    act <- which(obsK(d, k) & NZ(Alag) > 0)
    rows[[k + 1]] <- act
    df <- df_e_cat(d, k, J); dfs <- rbind(dfs, df[act, , drop = FALSE])
    ys <- c(ys, Aat(d, k)[act]); ws <- c(ws, W[act])
  }
  fm <- fit_mlogit(basis, dfs, ys, ws, J)
  ehat <- vector("list", M)
  for (k in 0:(M - 1)) {
    E <- matrix(0, d$n, J); act <- rows[[k + 1]]
    if (length(act)) { df <- df_e_cat(d, k, J)
      E[act, ] <- pred_mlogit(fm, df[act, , drop = FALSE]) }   
    ehat[[k + 1]] <- E
  }
  list(ehat = ehat, fit = fm, route = route) }

analyze_g4s <- function(d, W, cellid, vgrid = c(-1, 0, 1)) {
  blip <- set_J(BLIP$unstructured, d$J)
  e <- fit_e_g4s(d, W, if (cellid == 1) "feas" else "feas_omitL", blip)
  K <- fit_K_cat(d, W, "correct")
  ice <- qfix_ICE_cat(d, W, fit_ICE_cat(d, W, "correct", blip), "correct", blip)
  as_ <- assemble_cat(d, W, e, K, ice, blip, aug = "assembled", centre = "ICE")
  psi <- solve_psi_cat(as_, d$n)
  rc <- route_c_cat(mu0_of(ice, psi), psi, d$V0, W, blip)
  list(psi = psi, tau = rc$tau, tau_diff = rc$tau_diff, viol = rc$viol,
       as = as_, sv = svd(as_$M)$d, p = blip$RBc, J = d$J) }

## projection root at the TRUE restricted e (uncensored latent, K*_0-weighted)
psi_proj_g4s <- function(N = as.numeric(Sys.getenv("PSI_N", "4e5")),
                         seeds = 44 + seq_len(as.integer(Sys.getenv("PSI_SEEDS", "2"))) - 1) {
  one <- function(seed) {
    d <- gen_obs_g4s(N, seed); d$L <- d$Lat$L; d$A <- d$Lat$A; d$T <- d$Lat$T; d$C <- rep(Inf, N)
    blip <- set_J(BLIP$unstructured, d$J); p <- blip$RBc; b0 <- PAR_G4S$b0$G4S
    basis <- ebasis_cat(d$J, TRUE)
    b <- numeric(p); Mm <- matrix(0, p, p)
    for (k in 0:(M - 1)) {
      ok <- obsK(d, k); okw <- which(ok); w_k <- Kstar0_cat(d, k, PAR_G4S) * ok
      Alag <- if (k > 0) NZ(d$A[, k]) else rep(2L, N)
      Pt <- mlogit_probs_g4s(Lat(d, k), Alag, d$V0, b0, PAR_G4S)
      res <- (Tf(d, k, blip) - Pt) * ok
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
    as.numeric(solve(Mm, b)) }
  roots <- sapply(seeds, one); psi <- rowMeans(roots)
  attr(psi, "seed_half") <- max(abs(roots - psi))
  attr(psi, "seed_se") <- if (length(seeds) >= 2) apply(roots, 1, sd) / sqrt(length(seeds)) else rep(NA_real_, length(psi))
  psi }


## ===========================================================================
if (stage %in% c("calibrate", "all")) {
  cat(">>> G4S calibrate (own file par_cat_g4s.rds; par_cat.rds untouched)\n")
  lgt <- function(p) log(p / (1 - p)); per <- function(cum) 1 - (1 - cum)^(1 / M)
  tg <- LAYER_CAT$G4S$freq
  for (it in 1:12) {
    d <- gen_obs_g4s(50000L, seed = 3026 + it); r <- realized_cat(d)
    f <- r[1:(PAR_G4S$J + 1)]
    PAR_G4S$b0$G4S <- PAR_G4S$b0$G4S + (log(tg[-1] / f[-1]) - log(tg[1] / f[1]))
    PAR_G4S$alpha_Y$G4S <- PAR_G4S$alpha_Y$G4S + (lgt(per(0.35)) - lgt(per(r["events"])))
    PAR_G4S$alpha_C$G4S <- PAR_G4S$alpha_C$G4S + (lgt(per(0.30)) - lgt(per(r["drop"])))
    cat(sprintf("  it %2d: freq %s | events %.3f drop %.3f\n", it,
        paste(sprintf("%.3f", f), collapse = "/"), r["events"], r["drop"]))
  }
  PAR_G4S$calibrated_g4s <- TRUE; PAR_G4S$stamp_g4s <- Sys.time()
  saveRDS(PAR_G4S, "par_cat_g4s.rds"); cat(">>> wrote par_cat_g4s.rds\n")
  cat("NOTE: with stop absorbing, the stop share accrues over k; the\n",
      "calibrator targets the AVERAGE per-interval frequencies -- report the\n",
      "realized per-k level counts with the tables (the per-level at-risk\n",
      "counts by (k,m)).\n")
}

if (stage %in% c("reduce", "all")) {
  stopifnot(isTRUE(PAR_G4S$calibrated_g4s))
  cat(">>> G4S reduction handshake on G4-S-type two-level data\n")
  parR <- PAR_G4S; parR$b0$G4S[1] <- -50
  d <- gen_obs_g4s(3000L, seed = 71001, par = parR)
  stopifnot(!any(d$Lat$A == 1L, na.rm = TRUE))
  d1 <- collapse_levels(d, from = 2L, into = 2L); W <- rep(1, d$n)
  blip1 <- set_J(BLIP$unstructured, 1L)
  ## (i) the new component: feasible-set fit at J=1 vs glm.fit on the same rows
  Alag0 <- function(k) if (k > 0) Aat(d1, k - 1) else rep(1L, d1$n) 
  dfs <- NULL; ys <- NULL
  for (k in 0:(M - 1)) { act <- which(obsK(d1, k) & NZ(Alag0(k)) > 0)
    df <- df_e_cat(d1, k, 1L); dfs <- rbind(dfs, df[act, , drop = FALSE]); ys <- c(ys, Aat(d1, k)[act]) }
  fm <- fit_mlogit("V0 + L", dfs, ys, rep(1, length(ys)), 1L)
  fg <- fit_glm("V0 + L", dfs, ys, rep(1, length(ys)))
  dE <- max(abs(as.numeric(fm$coef) - fg$coef))
  cat(sprintf("  fit_e_g4s(J=1, feasible rows) vs glm.fit: max|coef diff| = %.2e\n", dE))
  if (dE > 1e-6) .fail("feasible-set fitter disagrees with glm.fit at J=1")
  ## (ii) full chain with a SHARED injected propensity (structural zeros exact
  ## in both), binary vs categorical: K, ICE, assembly, solve must be bitwise.
  eh <- matrix(0, d1$n, M)
  for (k in 0:(M - 1)) { act <- which(obsK(d1, k) & NZ(Alag0(k)) > 0)
    if (length(act)) { df <- df_e_cat(d1, k, 1L)
      eh[act, k + 1] <- as.numeric(pred_mlogit(fm, df[act, , drop = FALSE])) } }
  e_b <- list(ehat = eh); e_c <- list(ehat = lapply(1:M, function(k) matrix(eh[, k], d1$n, 1)))
  K_b <- fit_K(d1, W, "correct"); K_c <- fit_K_cat(d1, W, "correct")
  i_b <- qfix_ICE(d1, W, fit_ICE(d1, W, "correct"), "correct")
  i_c <- qfix_ICE_cat(d1, W, fit_ICE_cat(d1, W, "correct", blip1), "correct", blip1)
  as_b <- assemble(d1, W, e_b, K_b, i_b, aug = "assembled", centre = "ICE")
  as_c <- assemble_cat(d1, W, e_c, K_c, i_c, blip1, aug = "assembled", centre = "ICE")
  dbb <- max(abs(as_b$b - as_c$b)); dMM <- max(abs(as_b$M - as_c$M))
  dps <- max(abs(solve_psi(as_b, d1$n) - solve_psi_cat(as_c, d1$n)))
  cat(sprintf("  shared-e chain diffs: b %.2e | M %.2e | psi %.2e\n", dbb, dMM, dps))
  if (max(dbb, dMM, dps) > 1e-8) .fail("chain handshake with shared propensity diverged")
  .pass("G4S reduction (feasible-set fitter + shared-e chain handshake)")
}

if (stage %in% c("wiring", "all")) {
  stopifnot(isTRUE(PAR_G4S$calibrated_g4s))
  R_WIRE <- as.integer(Sys.getenv("R_WIRE", "4"))
  cat(sprintf(">>> G4S wiring gate: K1-S at 40k/160k x %d draws vs psi_proj_g4s (z-scored)\n", R_WIRE))
  ps <- psi_proj_g4s(N = 4e5, seeds = 44:47)
  cat(sprintf("  psi_proj_g4s (4-seed avg): %s | half-range %.4f\n",
      paste(round(ps, 5), collapse = " "), attr(ps, "seed_half")))
  e40 <- NULL; e160 <- NULL; se160 <- NULL
  for (n in c(40000, 160000)) {
    P <- NULL; selast <- NULL
    for (r in 1:R_WIRE) {
      d <- gen_obs_g4s(n, seed = 600 + n + 1000 * r)
      a <- analyze_g4s(d, rep(1, n), 1L)
      cat(sprintf("  n=%d draw %d psi: %s\n", n, r, paste(round(a$psi, 5), collapse = " ")))
      P <- rbind(P, a$psi)
      if (n == 160000) selast <- sqrt(diag(sandwich_fixed_cat(a$as, a$psi, n)))
    }
    est <- colMeans(P)
    if (n == 40000) e40 <- est - as.numeric(ps)
    else { e160 <- est - as.numeric(ps); se160 <- selast / sqrt(R_WIRE) }
  }
  z <- abs(e160) / se160; nr <- sqrt(sum(e160^2)) / sqrt(sum(e40^2))
  cat(sprintf("  err160(avg): %s\n  max|z| = %.2f (bar 4) | norm ratio = %.2f (bar 0.85) | max|err| = %.4f (cap 0.08)\n",
              paste(sprintf("%+.4f", e160), collapse = " "), max(z), nr, max(abs(e160))))
  if (max(z) > 4 || nr > 0.85 || max(abs(e160)) > 0.08) .fail("wiring on G4S")
  .pass("G4S wiring gate (averaged draws)")
}

if (stage %in% c("truths", "all")) {
  stopifnot(isTRUE(PAR_G4S$calibrated_g4s))
  PSI_N <- as.numeric(Sys.getenv("PSI_N", "2e6")); PSI_SEEDS <- as.integer(Sys.getenv("PSI_SEEDS", "6"))
  cat(sprintf(">>> G4S truths | psi_proj at N=%.0e x %d seeds\n", PSI_N, PSI_SEEDS))
  tg <- truth_gform_cat("G4S", par = PAR_G4S)
  cat(">>> tau_gform (always-taper / always-continue vs stop-now-stay-off):\n"); print(round(tg$tau, 5))
  pp <- psi_proj_g4s(N = PSI_N, seeds = 44 + seq_len(PSI_SEEDS) - 1)
  cat(sprintf(">>> psi_proj_g4s [half-range %.5f]:\n", attr(pp, "seed_half"))); print(round(as.numeric(pp), 5))
  Neval <- 2e5; d_eval <- gen_obs_g4s(Neval, seed = 66)
  d_eval$L <- d_eval$Lat$L; d_eval$A <- d_eval$Lat$A; d_eval$T <- d_eval$Lat$T; d_eval$C <- rep(Inf, Neval)
  tau_star <- tau_proj_cat(as.numeric(pp), d_eval, rep(1, Neval), "G4S", "unstructured", par = PAR_G4S)
  rep_err <- abs(tau_star - tg$tau)
  cat(">>> tau_proj:\n"); print(round(tau_star, 5))
  cat(">>> representation error:\n"); print(round(rep_err, 5))
  saveRDS(list(config = "G4S", J = PAR_G4S$J, tau_gform = tg$tau, tau_gform_sd = tg$seed_diff,
               psi_star = as.numeric(pp), psi_se = as.numeric(attr(pp, "seed_se")),
               tau_star = tau_star, rep_err = rep_err, par = PAR_G4S, pipe = PIPE_VERSION, stamp = Sys.time()),
          "array_truths_g4s.rds")
  cat(">>> saved array_truths_g4s.rds\n")
}

if (stage == "run") {
  stopifnot(isTRUE(PAR_G4S$calibrated_g4s), file.exists("array_truths_g4s.rds"))
  if (!identical(readRDS("array_truths_g4s.rds")$pipe, PIPE_VERSION))
    stop("array_truths_g4s.rds was not computed with pipeline ", PIPE_VERSION, " -- rerun: Rscript g4s_cat.R truths")
  cellid <- as.integer(arg[2]); task <- as.integer(arg[3]); stopifnot(cellid %in% 1:2, task %in% 1:40)
  dir.create("shards_g4s", showWarnings = FALSE)
  n <- 6000L; S <- 400L; reps <- (task - 1) * 25 + 1:25
  shardfile <- sprintf("shards_g4s/cell%d_task%03d.rds", cellid, task)
  rows <- NULL; raw <- list()
  if (file.exists(shardfile)) {
    prev <- readRDS(shardfile)
    if (!identical(prev$meta$version, PIPE_VERSION))
      stop(shardfile, " was written by another pipeline version -- move the old shards_g4s folder away before rerunning")
    rows <- prev$rows; raw <- prev$raw
    cat(sprintf(">>> resuming %s: %d of %d reps already done\n", shardfile, nrow(rows), length(reps)))
    reps <- setdiff(reps, rows$rep)
  }
  for (rep in reps) {
    d <- gen_obs_g4s(n, seed = 80000 + rep); W1 <- rep(1, n)
    pt <- analyze_g4s(d, W1, cellid)
    naive <- NA_real_
    if (cellid == 1) { blip <- set_J(BLIP$unstructured, d$J)
      en <- fit_e_cat(d, W1, "multinomial", blip)
      v <- unlist(lapply(1:M, function(k) { Alag <- if (k > 1) Aat(d, k - 2) else rep(2L, n)
        ab <- which(obsK(d, k - 1) & NZ(Alag) == 0)
        if (length(ab)) rowSums(en$ehat[[k]][ab, , drop = FALSE]) }))
      naive <- if (length(v)) mean(v) else NA_real_ }
    dv <- function(a) c(a$psi, as.vector(a$tau[, M]), a$tau_diff[M])
    draws <- replicate(S, { w <- rgamma(n, 1); w <- w / mean(w); dv(analyze_g4s(d, w, cellid)) })
    lo <- apply(draws, 1, quantile, .025); hi <- apply(draws, 1, quantile, .975)
    rows <- rbind(rows, data.frame(cell = cellid, rep = rep, t(setNames(pt$psi, paste0("psi", 1:6))),
                  tau_l1 = pt$tau[1, M], tau_l2 = pt$tau[2, M], tau_diff = pt$tau_diff[M],
                  t(setNames(lo, paste0("lo", 1:9))), t(setNames(hi, paste0("hi", 1:9))),
                  kappa = max(pt$sv) / min(pt$sv), naive_e_abs = naive))
    raw[[as.character(rep)]] <- list(pb_sd = apply(draws, 1, sd))
    saveRDS(list(meta = list(cell = cellid, label = paste0("K", cellid, "-S"), version = PIPE_VERSION), rows = rows, raw = raw, fails = list()),
            shardfile)                                   
    cat(sprintf("  rep %d done (%d/%d in shard) %s\n", rep, nrow(rows), 25, format(Sys.time(), "%H:%M")))
  }
  cat(sprintf(">>> %s complete (%d reps)\n", shardfile, nrow(rows)))
}

if (stage == "tables") {
  TR <- readRDS("array_truths_g4s.rds")
  fs <- list.files("shards_g4s", full.names = TRUE); sh <- lapply(fs, readRDS)
  if (!identical(TR$pipe, PIPE_VERSION) ||
      !all(vapply(sh, function(s) identical(s$meta$version, PIPE_VERSION), logical(1))))
    stop("targets or shards from another pipeline version -- rerun the truths stage and move old shards away")
  sink("g4s_tables.txt", split = TRUE)
  cat(sprintf("G4-S | restricted transition law (stop absorbing; entry = continue) | %s\n", format(Sys.time())))
  cat(sprintf("targets: psi_star %s\n         tau_gform(M) = (%.4f, %.4f)\n",
      paste(round(TR$psi_star, 4), collapse = " "), TR$tau_gform[1, M], TR$tau_gform[2, M]))
  for (cid in 1:2) {
    rows <- do.call(rbind, lapply(sh[sapply(sh, function(s) s$meta$cell == cid)], `[[`, "rows"))
    if (is.null(rows)) { cat(sprintf("---- K%d-S: no shards\n", cid)); next }
    if (nrow(rows) < 500) cat(sprintf("  (INCOMPLETE: %d/500 reps -- resubmit the short tasks before quoting these numbers)\n", nrow(rows)))
    cat(sprintf("---- CELL K%d-S (%d reps) ----\n", cid, nrow(rows)))
    for (j in 1:6) { est <- rows[[paste0("psi", j)]]; e <- est - TR$psi_star[j]
      cp <- mean(rows[[paste0("lo", j)]] <= TR$psi_star[j] & TR$psi_star[j] <= rows[[paste0("hi", j)]])
      bar <- 2 * sqrt((sd(est)/sqrt(nrow(rows)))^2 + TR$psi_se[j]^2)
      cat(sprintf("  psi_%d: bias %+0.4f (bar %.4f) ESE %.4f cover %.3f\n", j, mean(e), bar, sd(est), cp)) }
    for (l in 1:2) { est <- rows[[paste0("tau_l", l)]]; e <- est - TR$tau_star[l, M]
      cp <- mean(rows[[paste0("lo", 6 + l)]] <= TR$tau_star[l, M] & TR$tau_star[l, M] <= rows[[paste0("hi", 6 + l)]])
      cat(sprintf("  tau_%d(M): bias %+0.4f ESE %.4f cover %.3f\n", l, mean(e), sd(est), cp)) }
    cat(sprintf("  median kappa %.1f\n", median(rows$kappa)))
    if (cid == 1) cat(sprintf("  naive-e diagnostic: mean active prob assigned to ABSORBED rows by the\n  unrestricted multinomial = %.4f (truth and feasible-set fit: 0)\n",
                              mean(rows$naive_e_abs, na.rm = TRUE)))
  }
  r1 <- do.call(rbind, lapply(sh[sapply(sh, function(s) s$meta$cell == 1)], `[[`, "rows"))
  r2 <- do.call(rbind, lapply(sh[sapply(sh, function(s) s$meta$cell == 2)], `[[`, "rows"))
  if (!is.null(r1) && !is.null(r2)) {
    mm <- match(intersect(r1$rep, r2$rep), r1$rep); m2 <- match(r1$rep[mm], r2$rep)
    cat(sprintf("\npaired K2-S minus K1-S (shared seeds; %d reps):\n", length(mm)))
    for (j in 1:6) { dlt <- r2[[paste0("psi", j)]][m2] - r1[[paste0("psi", j)]][mm]
      cat(sprintf("  psi_%d: mean %+0.4f  SD %.4f  MCSE %.4f\n", j, mean(dlt), sd(dlt), sd(dlt)/sqrt(length(mm)))) }
  }
  cat("\nPRESPECIFIED: K1-S unbiased, coverage in [0.93,0.97]; K2-S protected by\n",
      "M_mu up to the ICE-approximation term (cf. the K2-G4null adjudication);\n",
      "naive-e diagnostic visibly nonzero. Reported in Web Appendix C.4.\n")
  sink()
  cat("written: g4s_tables.txt\n")
}
