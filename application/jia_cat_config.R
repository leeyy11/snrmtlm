## ============================================================================
## jia_cat_config.R -- configuration of the three-level secondary analysis
## (0 = stop, 1 = taper, 2 = continue): level mapping, the prespecified 5%
## rarity threshold for the taper level, the feasible choice set, S, and
## file names. Builds on jia_config.R.
## ============================================================================
if (!exists("JIA")) source("jia_config.R")

JIA_CAT <- list(
  ## --- 3-level recode --------------------------------------------------------
  lev_continue = "continue",                       # -> 2
  lev_taper    = "taper",                          # -> 1
  lev_stop     = JIA$treat_levels_zero,            # -> 0 (both routes)

  ## --- the 5% rule ----------------------
  rule5_min   = 0.05,
  rule5_denom = "all",            # "all" person-decisions | "active" (state > 0)
  force_run   = FALSE,            # TRUE overrides a failed gate (exploration ONLY)

  ## --- feasible choice set ----------------------------------------------------
  taper_to_continue = FALSE,

  ## --- inference ---------------------------------------------------------------
  S = JIA$S,                      # same frozen draw count as the primary analysis

  ## --- files -------------------------------------------------------------------
  d_file   = "jia_cat_d.rds",
  out_stub = "jia_cat_results"
)
