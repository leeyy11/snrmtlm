## ============================================================================
## jia_config.R -- configuration of the primary (binary-treatment) analysis
## of the CARRA Registry application: column names of the analytic file, the
## six-month decision grid (M = 5), the treatment recode, V_0 (baseline
## disease duration), the working bases of the nuisance models, the ridge,
## the number of posterior bootstrap draws S and the seed.
## ============================================================================
JIA <- list(

  input_file   = "jia_analytic.csv",

  id_col       = "id",
  time_col     = "t_months",        
  flare_col    = "flare_months",    
  lastfu_col   = "lastfu_months",   

  ## ----- decision grid --------
  int_months   = 6,
  M            = 5L,  

  ## ----- treatment: 4-category dose decision -> binary A_k -------------------
  treat_col        = "dose_decision",
  treat_levels_one = c("continue", "taper"),          
  treat_levels_zero= c("stop_taper", "stop_no_taper"),

  ## ----- covariates -----------------------------------------------------------
  v0_col       = "jia_dur_mo",
  vgrid_raw    = NULL,

  ## time-varying: patient global and CHAQ with their MISSING-CATEGORY
  tv_cols      = c("patglob", "patglob_miss", "chaq", "chaq_miss", "mtx"),
  base_cols    = c("age_base", "sex_f", "bmi_base", "bmi_miss", "uveitis_base",
                   "ana_pos", "jointcat_ge5", "jointcat_miss",
                   "jia_poly", "jia_oligo", "jia_era", "jia_psa",
                   "race_white", "prior_bio", "ada_weekly", "tsince_ada_mo",
                   "tsada_miss"),

  ## ----- model bases ----------------------------------------------------------
  basis_e  = "V0 + patglob + patglob_miss + chaq + chaq_miss + mtx + Alag + age_base + sex_f + bmi_base + bmi_miss + uveitis_base + ana_pos + jointcat_ge5 + jia_poly + jia_oligo + jia_era + jia_psa + race_white + prior_bio + ada_weekly + tsince_ada_mo",
  basis_K  = "uu + patglob + patglob_miss + chaq + chaq_miss + mtx + A + V0 + age_base + sex_f + jointcat_ge5 + ana_pos + prior_bio",
  basis_s1 = "V0 + patglob + patglob_miss + chaq + chaq_miss + mtx + patglob_lag + patglob_miss_lag + chaq_lag + chaq_miss_lag + mtx_lag + Aj + Alag + V0:patglob + age_base + sex_f + bmi_base + bmi_miss + uveitis_base + ana_pos + jointcat_ge5 + jia_poly + jia_oligo + jia_era + jia_psa + race_white + prior_bio + ada_weekly + tsince_ada_mo",
  basis_s2 = "V0 + patglob + patglob_miss + chaq + chaq_miss + mtx + patglob_lag + patglob_miss_lag + chaq_lag + chaq_miss_lag + mtx_lag + Alag + V0:patglob + age_base + sex_f + bmi_base + bmi_miss + uveitis_base + ana_pos + jointcat_ge5 + jia_poly + jia_oligo + jia_era + jia_psa + race_white + prior_bio + ada_weekly + tsince_ada_mo",

  ## ----- frozen inference settings --------------------------------------------
  ridge_eps  = 1e-4,
  S          = 400L,
  seed       = 20261005L,

  ## ----- data handling ---------------------------------------------------------
  locf_max_windows = 6L,
  min_risk_per_k   = 20L,

  ## ----- timeline coding rules (see jia_prepare.R) --------------------------
  ## Which dose records may define the decision of the interval in which the flare occurs:
  ##   "last_in_window"         every record of that six-month window
  ##   "before_flare"           records dated after the flare are not used
  ##   "strictly_before_flare"  records dated on or after the flare date are not used
  flare_window_rule = "before_flare",
  ## Who counts as followed to the end without a flare:
  ##   "last_decision"  last seen at or after the last decision time, (M-1) x int_months
  ##   "horizon"        last seen at or after the horizon, M x int_months; otherwise C = M-1
  complete_rule     = "horizon"
)
