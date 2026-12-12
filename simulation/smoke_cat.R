## ============================================================================
## smoke_cat.R -- FIRST execution of the categorical overlay. Diagnostic only.
##   Rscript smoke_cat.R        
##   Order: (0) source + version handshake  (1) generator sanity at provisional
##   parameters  (2) one K1 analysis on G4P n=1500 with shape assertions
##   (3) one K7 (dose) analysis  (4) K8c collapse path  (5) 5 bootstrap draws.
##   Run before calibrate/gates/array.
## ============================================================================
t0 <- Sys.time()
source("obs_pipeline.R"); source("cat_pipeline.R"); source("truths_cat.R")
cat(sprintf("== smoke_cat | %s on %s | M=%d RB=%d | calibrated=%s ==\n", CAT_VERSION, PIPE_VERSION, M, RB, PAR_CAT$calibrated))

cat("\n-- (1) generator: G4P n=4000 (provisional intercepts unless par_cat.rds present)\n")
d <- gen_obs_cat(4000, "G4P", seed = 1); r <- realized_cat(d)
cat(sprintf("   level freq (0/1/2) %s | events %.3f | drop-out %.3f | J=%d\n", paste(sprintf("%.3f", r[1:3]), collapse = "/"), r["events"], r["drop"], d$J))
stopifnot(all(d$A %in% c(0L, 1L, 2L, NA)), all(dim(d$L) == c(4000, M)))
I1 <- Ind(d, 0); stopifnot(all(dim(I1) == c(4000, 2)), all(rowSums(I1) <= 1))

cat("\n-- (2) K1 on G4P n=1500 (unstructured blip, p = 6)\n")
d <- gen_obs_cat(1500, "G4P", seed = 2); W <- rep(1, d$n)
## k = 0 has all-zero Alag columns (as in the binary df_e): assert the propensity is finite on the risk set
e0 <- fit_e_cat(d, W, "multinomial", set_J(BLIP$unstructured, d$J))
stopifnot(!anyNA(e0$ehat[[1]][obsK(d, 0), ]), all(rowSums(e0$ehat[[1]][obsK(d, 0), ]) < 1))
cat("   propensity at k=0 finite on the risk set; mean by level:", round(colMeans(e0$ehat[[1]][obsK(d, 0), ]), 3), "\n")
a <- analyze_cat(d, W, CELLS_CAT[[1]])
stopifnot(length(a$psi) == 2 * RB, all(dim(a$tau) == c(2, M)), length(a$tau_diff) == M, a$p == 6)
cat("   psi:", round(a$psi, 4), "\n   tau level1:", round(a$tau[1, ], 4), "\n   tau level2:", round(a$tau[2, ], 4),
    "\n   tau diff  :", round(a$tau_diff, 4), "\n   sv:", signif(a$sv, 3), " kappa:", round(max(a$sv) / min(a$sv), 1),
    "\n   min propensity by level (over k):", round(apply(a$overlap$min, 1, min), 4), " viol:", round(a$viol, 4), "\n")
Vf <- sandwich_fixed_cat(a$as, a$psi, d$n); cat("   nuisance-fixed SE:", round(sqrt(diag(Vf)), 4), "\n")

cat("\n-- (3) K7 on the same data (dose blip, p = 3)\n")
a7 <- analyze_cat(d, W, CELLS_CAT[[7]])
stopifnot(length(a7$psi) == RB, all(dim(a7$tau) == c(2, M)), a7$p == RB)
cat("   psi:", round(a7$psi, 4), "\n   tau level1:", round(a7$tau[1, ], 4), "\n   tau level2:", round(a7$tau[2, ], 4), "\n")
cat("   check: dose tau_1 should be ~ s(1)/s(2) = 0.5 x tau_2 by construction:", round(a7$tau[1, M] / a7$tau[2, M], 3), "\n")

cat("\n-- (4) K8c collapse path (taper -> continue; J = 1, p = 3)\n")
a9 <- analyze_cat(d, W, CELLS_CAT[[9]])
stopifnot(length(a9$psi) == RB, all(dim(a9$tau) == c(1, M)), is.null(a9$tau_diff))
cat("   psi:", round(a9$psi, 4), "\n   tau merged:", round(a9$tau[1, ], 4), "\n")

cat("\n-- (5) 5 posterior-bootstrap draws on K1 (shape of the draw vector = p + J + 1)\n")
dv <- replicate(5, { w <- rgamma(d$n, 1); w <- w / mean(w); b <- analyze_cat(d, w, CELLS_CAT[[1]])
                     c(b$psi, as.vector(b$tau[, M]), b$tau_diff[M]) })
stopifnot(nrow(dv) == 6 + 2 + 1); cat("   draw SDs:", round(apply(dv, 1, sd), 4), "\n")

cat(sprintf("\n== smoke_cat done in %.1f min. Next: Rscript calibrate_cat.R ; Rscript gates_cat.R reduce ; ... ==\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
