## ============================================================================
## jia_cat_adapter.R -- binds cat_pipeline.R to the application data and fits
## the propensity on the feasible choice set: a pooled baseline-category
## logit on state-continue rows (stop / taper / continue), a binary
## taper-versus-stop logit on state-taper rows (e_continue = 0), and
## e-hat = 0 for prior stoppers. Source after jia_adapter.R and jia_bind().
## ============================================================================
JIA_CAT_ADAPTER_VERSION <- "2026-11-03-jiacat-PROPOSED"   # version tag written into the result file
TRT_COLS <- c("A", "Aj", "Alag", "Aj1", "Aj2", "Alag1", "Alag2", "A1", "A2", "evtap", "kk")

.xterm <- function(tm, from, tos) {
  if (!grepl(paste0("\\b", from, "\\b"), tm)) return(tm)
  paste(vapply(tos, function(r) gsub(paste0("\\b", from, "\\b"), r, tm), character(1)),
        collapse = " + ") }
.xf <- function(s, withAj) {
  terms <- trimws(strsplit(s, "+", fixed = TRUE)[[1]]); terms <- terms[terms != ""]
  terms <- unlist(lapply(terms, .xterm, from = "Alag", tos = c("Alag1", "Alag2")))
  if (withAj) terms <- unlist(lapply(terms, .xterm, from = "Aj", tos = c("Aj1", "Aj2")))
  else        terms <- terms[!grepl("\\bAj[0-9]?\\b", terms)]
  add <- c(if (withAj && !any(grepl("\\bAj1\\b", terms))) c("Aj1", "Aj2"),
           if (!any(grepl("\\bAlag1\\b", terms))) c("Alag1", "Alag2"), "evtap")
  paste(unique(c(terms, add)), collapse = " + ") }

jia_cat_bind <- function(d, cfg, cfg3) {
  for (nm in c("df_e", "df_K", "df_H", "ICE_BASIS", "fit_mlogit", "pred_mlogit",
               "dum_cols", "fit_glm", "pred", "NZ", "Aat", "obsK", "Du"))
    if (!exists(nm)) stop("'", nm, "' not found after jia_bind(); check the output of\n",
      '  writeLines(grep("<<-", readLines("jia_adapter.R"), value = TRUE))\n',
      "against the builders this adapter expects")
  stopifnot(!is.null(d$EV), d$J == 2L)
  M <<- as.integer(cfg$M); stopifnot(ncol(d$A) == M)

  ## binary view: the production builders see exactly the data they were written for; 
  ## the 3-level information enters only through the dummies
  binview <<- function(d) { b <- d
    b$A <- matrix(ifelse(is.na(d$A), NA_integer_, as.integer(d$A > 0L)),
                  nrow(d$A), ncol(d$A))
    b }
  strip_trt <<- function(H) H[, setdiff(names(H), TRT_COLS), drop = FALSE]

  ## ---- propensity builder: production e-frame + state dummies + evtap --------
  df_e_cat <<- function(d, k, J = d$J) cbind(
    data.frame(kk = factor(k, levels = 0:(M - 1)), evtap = d$EV[, k + 1]),
    dum_cols(if (k > 0) Aat(d, k - 1) else rep(2L, d$n), J, "Alag"),
    strip_trt(df_e(binview(d), k)))
  EBASE_TERMS <<- setdiff(names(df_e_cat(d, 0, d$J)), "Alag2")

  ## ---- censoring builder + fit (verbatim cat_pipeline body, JIA basis) --------
  df_K_cat <<- function(d, u, J = d$J) cbind(
    data.frame(evtap = d$EV[, u]),
    dum_cols(Aat(d, u - 1), J, "A"),
    strip_trt(df_K(binview(d), u)))
  KBASIS_JIA <<- paste(names(df_K_cat(d, 1, d$J)), collapse = " + ")
  fit_K_cat <<- function(d, W, route = "correct") {
    J <- d$J
    basis <- if (route == "correct") KBASIS_JIA else "uu"
    rows <- do.call(rbind, lapply(1:M, function(u) { rs <- which((d$T > u) & (d$C >= u - 1))
      cbind(df_K_cat(d, u, J)[rs, , drop = FALSE], y = Du(d, u)[rs], w = W[rs]) }))
    f <- fit_glm(basis, rows, rows$y, rows$w)
    lam <- matrix(NA_real_, d$n, M)
    for (u in 1:M) { rs <- which(obsK(d, u - 1)); lam[rs, u] <- pred(f, df_K_cat(d, u, J)[rs, , drop = FALSE]) }
    cl <- t(apply(log(1 - NZ(lam)), 1, cumsum))
    list(fit = f, lam = lam, cumlog = cl) }

  ## ---- ICE builders---------------
  S1_JIA <<- .xf(ICE_BASIS$correct$s1, withAj = TRUE)
  S2_JIA <<- .xf(ICE_BASIS$correct$s2, withAj = FALSE)
  BASIS_CAT <<- function(J) list(correct = list(s1 = S1_JIA, s2 = S2_JIA))
  df_H_cat <<- function(d, j, J = d$J) cbind(
    data.frame(evtap = d$EV[, j + 1]),
    dum_cols(Aat(d, j), J, "Aj"),
    dum_cols(if (j > 0) Aat(d, j - 1) else rep(0L, d$n), J, "Alag"),
    strip_trt(df_H(binview(d), j)))

  cat("jia_cat_bind", JIA_CAT_ADAPTER_VERSION, "| bases in force\n")
  cat("  e  (feasible rows): ", paste(EBASE_TERMS, collapse = " + "), "\n")
  cat("  K  (survivor rows): ", KBASIS_JIA, "\n")
  cat("  ICE s1:             ", S1_JIA, "\n")
  cat("  ICE s2:             ", S2_JIA, "\n")
  invisible(TRUE)
}

## ---- feasible-set propensity (the real-data fit_e_g4s) -----------------------
fit_e_jia <- function(d, W, cfg3) {
  J <- d$J
  state_k <- function(k) if (k > 0) NZ(Aat(d, k - 1)) else rep(2L, d$n)
  rows <- vector("list", M); dfs <- NULL; ys <- NULL; ws <- NULL; sts <- NULL
  for (k in 0:(M - 1)) {
    st <- state_k(k); act <- which(obsK(d, k) & st > 0)
    rows[[k + 1]] <- act
    df <- df_e_cat(d, k, J)
    dfs <- rbind(dfs, df[act, , drop = FALSE])
    ys <- c(ys, Aat(d, k)[act]); ws <- c(ws, W[act]); sts <- c(sts, st[act])
  }
  eterms <- EBASE_TERMS
  if (sd(dfs$evtap - dfs$Alag1) < 1e-12) {    # no taper->continue observed:
    eterms <- setdiff(eterms, "evtap")        # evtap == state dummy on active rows
    note <- "evtap dropped from the e-basis (coincides with the state dummy on the fitted active rows; it still varies, and stays, in the ICE and censoring bases)"
  } else note <- NULL
  basis <- paste(eterms, collapse = " + ")
  if (isTRUE(cfg3$taper_to_continue)) {
    fm <- fit_mlogit(basis, dfs, ys, ws, J)
    prd <- function(df, st) pred_mlogit(fm, df)
    fits <- list(pooled = fm)
  } else {
    ## structural zero taper -> continue: state-continue rows keep the full
    ## multinomial; state-taper rows choose in {stop, taper} (e_continue = 0)
    i2 <- which(sts == 2); i1 <- which(sts == 1)
    b2 <- paste(setdiff(eterms, c("Alag1", "evtap")), collapse = " + ")   
    fm2 <- fit_mlogit(b2, dfs[i2, , drop = FALSE], ys[i2], ws[i2], J)
    if (any(ys[i1] == 2L))
      stop("state-taper rows with a continue decision reached fit_e_jia under the structural-zero",
           " ruling -- rerun jia_cat_prepare.R (its recode must run before the analysis)")
    fm1 <- fit_glm(b2, dfs[i1, , drop = FALSE], as.numeric(ys[i1] == 1L), ws[i1])
    basis <- b2
    prd <- function(df, st) {
      E <- matrix(0, nrow(df), J)
      r2 <- which(st == 2); r1 <- which(st == 1)
      if (length(r2)) E[r2, ] <- pred_mlogit(fm2, df[r2, , drop = FALSE])
      if (length(r1)) E[r1, 1] <- pred(fm1, df[r1, , drop = FALSE])      
      E }
    fits <- list(state2 = fm2, state1 = fm1)
  }
  ehat <- vector("list", M)
  for (k in 0:(M - 1)) {
    E <- matrix(0, d$n, J); act <- rows[[k + 1]]
    if (length(act)) { df <- df_e_cat(d, k, J)
      E[act, ] <- prd(df[act, , drop = FALSE], state_k(k)[act]) }
    ehat[[k + 1]] <- E
  }
  list(ehat = ehat, fits = fits, route = if (isTRUE(cfg3$taper_to_continue)) "feas" else "feas_structzero",
       basis = basis, note = note, act_rows = rows)
}
