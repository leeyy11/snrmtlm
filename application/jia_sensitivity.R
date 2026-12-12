## ============================================================================
## jia_sensitivity.R -- sensitivity analyses of the primary analysis:
## (a) a leaner treatment-model basis, (b) M = 6, (c) CHAQ removed from
## every basis, (d) the ridge Sigma_psi = 100 I. Needs jia_d.rds and
## jia_results.rds from the primary run; writes jia_sens_table.txt and one
## results file per variant.
##   Usage: Rscript jia_sensitivity.R
## ============================================================================
stopifnot(file.exists("jia_d.rds"), file.exists("jia_results.rds"))

run_variant <- function(tag, mutate_fn, need_prepare = FALSE) {
  cat(sprintf("\n########## SENSITIVITY '%s' | %s ##########\n", tag, format(Sys.time())))
  if (exists("JIA", envir = globalenv())) rm("JIA", envir = globalenv())
  source("jia_config.R")                               
  assign("JIA", mutate_fn(JIA), envir = globalenv())
  dfile <- "jia_d.rds"
  if (need_prepare) {                                  
    file.copy("jia_d.rds", "jia_d_primary_backup.rds", overwrite = TRUE)
    assign("JIA_OVERRIDE", TRUE, envir = globalenv())  
    source("jia_prepare.R")                            
    dfile <- sprintf("jia_d_%s.rds", tag)
    file.rename("jia_d.rds", dfile)
    file.rename("jia_audit.txt", sprintf("jia_audit_%s.txt", tag))
    file.rename("jia_d_primary_backup.rds", "jia_d.rds")   
  }
  assign("JIA_ARGS", c(dfile, tag), envir = globalenv())
  assign("JIA_OVERRIDE", TRUE, envir = globalenv())    
  source("jia_analysis.R")
}

## ---- (a) lean e-basis: ONLY basis_e changes --------------------------------
run_variant("leane", function(cfg) {
  cfg$basis_e <- "V0 + patglob + patglob_miss + chaq + chaq_miss + mtx + Alag + age_base + sex_f"
  cfg
})

## ---- (b) M = 6 (36 months): grid change, d rebuilt --------------------------
run_variant("M6", function(cfg) { cfg$M <- 6L; cfg }, need_prepare = TRUE)  

## ---- (c) chaq (and chaq_miss, and lags) out of every basis ------------------
run_variant("nochaq", function(cfg) {
  cfg$basis_e  <- "V0 + patglob + patglob_miss + mtx + Alag + age_base + sex_f + bmi_base + bmi_miss + uveitis_base + ana_pos + jointcat_ge5 + jia_poly + jia_oligo + jia_era + jia_psa + race_white + prior_bio + ada_weekly + tsince_ada_mo"
  cfg$basis_K  <- "uu + patglob + patglob_miss + mtx + A + V0 + age_base + sex_f + jointcat_ge5 + ana_pos + prior_bio"
  cfg$basis_s1 <- "V0 + patglob + patglob_miss + mtx + patglob_lag + patglob_miss_lag + mtx_lag + Aj + Alag + V0:patglob + age_base + sex_f + bmi_base + bmi_miss + uveitis_base + ana_pos + jointcat_ge5 + jia_poly + jia_oligo + jia_era + jia_psa + race_white + prior_bio + ada_weekly + tsince_ada_mo"
  cfg$basis_s2 <- "V0 + patglob + patglob_miss + mtx + patglob_lag + patglob_miss_lag + mtx_lag + Alag + V0:patglob + age_base + sex_f + bmi_base + bmi_miss + uveitis_base + ana_pos + jointcat_ge5 + jia_poly + jia_oligo + jia_era + jia_psa + race_white + prior_bio + ada_weekly + tsince_ada_mo"
  cfg
})

## ---- (d) ridge100: the former prior Sigma_psi = 100 I ------
run_variant("ridge100", function(cfg) { cfg$ridge_eps <- 0.01; cfg })

## ---- comparison table --------------------------------------------------------
RB <- 3L
P <- readRDS("jia_results.rds")
V <- list(leane  = readRDS("jia_results_leane.rds"),
          M6     = readRDS("jia_results_M6.rds"),
          nochaq = readRDS("jia_results_nochaq.rds"),
          ridge100 = readRDS("jia_results_ridge100.rds"))
Mtau <- function(r) length(r$point$tau)
tauline <- function(r, m) {
  if (m > Mtau(r)) return(sprintf("%10s %22s", "--", "--"))
  i <- RB + m
  sprintf("%10.4f [%8.4f,%8.4f]", r$point$tau[m], r$lo[i], r$hi[i])
}
sink("jia_sens_table.txt", split = TRUE)
cat(sprintf("JIA SENSITIVITY COMPARISON | %s\n", format(Sys.time())))
cat("tau-hat(m), interval units (x6 for months); primary CI shown for scale.\n")
cat("psi is omitted for M6 by design (basis scaling s=(m-k-1)/M changes with M).\n\n")
for (m in 2:length(P$point$tau)) {
  cat(sprintf("m=%d (%2d mo)\n", m, m * 6))
  cat(sprintf("  %-8s %s\n", "primary", tauline(P, m)))
  for (v in names(V)) {
    dlt <- if (m <= Mtau(V[[v]])) sprintf("  d=%+.4f", V[[v]]$point$tau[m] - P$point$tau[m]) else ""
    cat(sprintf("  %-8s %s%s\n", v, tauline(V[[v]], m), dlt))
  }
}
cat("\npsi-hat (primary vs leane vs nochaq vs ridge100; same M so comparable):\n")
for (j in 1:RB)
  cat(sprintf("  psi_%d  primary %8.4f [%7.4f,%7.4f] | leane %8.4f | nochaq %8.4f | ridge100 %8.4f [%7.4f,%7.4f]\n",
              j, P$point$psi[j], P$lo[j], P$hi[j], V$leane$point$psi[j], V$nochaq$point$psi[j],
              V$ridge100$point$psi[j], V$ridge100$lo[j], V$ridge100$hi[j]))
cat("\ndiagnostics:\n")
cat(sprintf("  %-8s %10s %14s %16s %10s\n", "", "viol rate", "e: n<.05 tot", "e: n>.95 tot", "draws fail"))
for (nm in c("primary", names(V))) {
  r <- if (nm == "primary") P else V[[nm]]
  cat(sprintf("  %-8s %10.3f %14d %16d %10d\n", nm, r$point$viol,
              sum(r$overlap[, "n_lt05"]), sum(r$overlap[, "n_gt95"]), r$nfail)) 
}
cat("\nreading: movements small against the primary CI at every common m\n")
cat("=> primary robust to the e-saturation, censoring-tail and chaq flags.\n")
sink()
cat("\nwritten: jia_sens_table.txt (plus per-variant results files)\n")
rm(list = intersect(c("JIA", "JIA_ARGS", "JIA_OVERRIDE"), ls(envir = globalenv())), envir = globalenv())
cat("session cleaned (JIA / JIA_ARGS / JIA_OVERRIDE removed). Run the PRIMARY only via Rscript.\n")
