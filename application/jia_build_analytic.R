## ============================================================================
## jia_build_analytic.R -- builds the analytic file jia_analytic.csv from the
## three source extracts of the CARRA Registry (the raw registry files are
## required and are not distributed). Missing covariate values are coded
## with a missing-category indicator; nothing is imputed.
##   Usage: Rscript jia_build_analytic.R
## ============================================================================
DPM <- 30.44
raw <- read.csv("Dose-Covariate_Matched_Data_Updated.csv",    stringsAsFactors = FALSE)
bx  <- read.csv("JIA_Baseline_xstics_v3.csv",                 stringsAsFactors = FALSE)
vis <- read.csv("fullData_Apr_13_2026_with_Methotrexate.csv", stringsAsFactors = FALSE)

as_Date2 <- function(x) {
  y <- as.Date(x, format = "%Y-%m-%d")
  bad <- is.na(y) & !is.na(x) & nzchar(x)
  y[bad] <- as.Date(x[bad], format = "%m/%d/%Y")
  y
}
num <- function(x) suppressWarnings(as.numeric(x))

raw$dose_change_date <- as_Date2(raw$dose_change_date)
raw$last_visit_DT    <- as_Date2(raw$last_visit_DT)
raw$flare_12345_DT   <- as_Date2(raw$flare_12345_DT)
vis$visitdt          <- as_Date2(vis$visitdt)
vis <- vis[!is.na(vis$visitdt) & vis$methotrexateUse %in% c(0, 1), ]
vis <- vis[order(vis$subjectId, vis$visitdt), ]
rownames(bx) <- as.character(bx$subjectId)

mtx_at <- function(sid, date) {
  vv <- vis[vis$subjectId == sid, ]
  if (nrow(vv) == 0) return(NA_integer_)
  before <- vv$methotrexateUse[vv$visitdt <= date]
  if (length(before)) before[length(before)] else vv$methotrexateUse[1]
}

OLIGO <- c("Persistent Oligoarthritis", "Extended Oligoarthritis", "Oligoarthritis")
POLY  <- c("Polyarthritis (RF -)", "Polyarthritis (RF +)")

ids <- sort(unique(raw$subjectId))
out <- list()
excl <- c(bad_dates = 0, flare_at_or_before_t0 = 0, no_positive_followup = 0, not_in_baseline_file = 0)
mc   <- c(patglob = 0, chaq = 0, bmi_base = 0, jointcat = 0, tsince_ada = 0, mtx_novisits = 0)

for (sid in ids) {
  rs <- raw[raw$subjectId == sid, ]; rs <- rs[order(rs$dose_change_date), ]
  t0 <- rs$dose_change_date[1]
  lv <- suppressWarnings(max(rs$last_visit_DT, na.rm = TRUE))
  fd <- suppressWarnings(min(rs$flare_12345_DT, na.rm = TRUE))
  if (!is.finite(fd)) {
    ff <- rs$dose_change_date[!is.na(rs$flareFinal) & rs$flareFinal == 1]
    fd <- if (length(ff)) min(ff) else as.Date(NA)
  }
  if (is.na(t0) || !is.finite(lv)) { excl["bad_dates"] <- excl["bad_dates"] + 1; next }
  if (is.finite(fd) && fd <= t0)   { excl["flare_at_or_before_t0"] <- excl["flare_at_or_before_t0"] + 1; next }
  if (lv <= t0)                    { excl["no_positive_followup"] <- excl["no_positive_followup"] + 1; next }
  e <- if (as.character(sid) %in% rownames(bx)) bx[as.character(sid), ] else NULL
  if (is.null(e)) { excl["not_in_baseline_file"] <- excl["not_in_baseline_file"] + 1; next }

  b <- rs[1, ]
  jia_dur_mo <- num(b$JIA_fdiag_time) / DPM
  if (is.na(jia_dur_mo)) { excl["bad_dates"] <- excl["bad_dates"] + 1; next }
  bmi <- num(b$BMI); bmi_miss <- as.integer(is.na(bmi))
  if (is.na(bmi)) { bmi <- 0; mc["bmi_base"] <- mc["bmi_base"] + 1 }
  jc <- trimws(as.character(b$jointcat)); jc_miss <- as.integer(!(jc %in% c(">= 5 joints", "< 5 joints")))
  if (jc_miss == 1L) mc["jointcat"] <- mc["jointcat"] + 1
  jf  <- trimws(as.character(b$jiaFinal))
  tsa <- num(e$ADA_start_time); tsa_miss <- as.integer(is.na(tsa))
  if (is.na(tsa)) { tsa <- 0; mc["tsince_ada"] <- mc["tsince_ada"] + 1 }
  base <- data.frame(
    jia_dur_mo = jia_dur_mo, age_base = num(b$age_at_change),
    sex_f = as.integer(trimws(b$SEX) == "Female"),
    bmi_base = unname(bmi), bmi_miss = bmi_miss,
    uveitis_base = as.integer(!is.na(b$uveitis) & trimws(b$uveitis) == "Yes"),
    ana_pos = as.integer(num(e$ANA_positive) == 1),
    jointcat_ge5 = as.integer(jc_miss == 0L && jc == ">= 5 joints"), jointcat_miss = jc_miss,
    jia_poly = as.integer(jf %in% POLY), jia_oligo = as.integer(jf %in% OLIGO),
    jia_era = as.integer(jf == "Enthesitis related art"),
    jia_psa = as.integer(jf == "Psoriatic arthritis"),
    race_white = as.integer(trimws(b$Race_rev) == "1_White"),
    prior_bio = as.integer(num(e$prior_biol) == 1),
    ada_weekly = as.integer(trimws(e$MEDFREQ_rev) == "Weekly"),
    tsince_ada_mo = round(tsa / DPM, 3), tsada_miss = tsa_miss,
    age_diag = num(e$diag_age),
    country_us = as.integer(trimws(e$region) == "United States"),
    entry_yr_c = num(e$cohort_yr) - 2019,
    bmi_raw = num(b$BMI), sex_chr = trimws(b$SEX))
  flare_months  <- if (is.finite(fd)) round(as.numeric(fd - t0) / DPM, 3) else NA_real_
  lastfu_months <- round(as.numeric(lv - t0) / DPM, 3)

  for (r in seq_len(nrow(rs))) {
    tm <- as.numeric(rs$dose_change_date[r] - t0) / DPM
    if (tm < 0) next
    rec <- data.frame(id = sid, t_months = round(tm, 3), dose_decision = trimws(rs$status[r]))
    for (c in c("patglob", "chaq")) {
      v <- num(rs[[c]][r]); m <- as.integer(is.na(v))
      if (is.na(v)) { v <- 0; mc[c] <- mc[c] + 1 }
      rec[[c]] <- v; rec[[paste0(c, "_miss")]] <- m
    }
    mv <- mtx_at(sid, rs$dose_change_date[r])
    if (is.na(mv)) { mv <- 0L; mc["mtx_novisits"] <- mc["mtx_novisits"] + 1 }
    rec$mtx <- mv
    out[[length(out) + 1]] <- cbind(rec, base,
      data.frame(flare_months = flare_months, lastfu_months = lastfu_months))
  }
}
an <- do.call(rbind, out)

if (requireNamespace("childsds", quietly = TRUE)) {
  age_lu <- pmin(pmax(an$age_base, 2), 20)
  sex_cs <- ifelse(tolower(an$sex_chr) == "male", "male", "female")
  ok <- is.finite(an$bmi_raw) & is.finite(age_lu)
  bz <- rep(NA_real_, nrow(an))
  bz[ok] <- childsds::sds(value = an$bmi_raw[ok], age = age_lu[ok], sex = sex_cs[ok],
                          male = "male", female = "female",
                          ref = childsds::cdc.ref, item = "bmi", type = "SDS")
  an$bmi_pct_base <- pnorm(bz) * 100
  cat(sprintf("bmi_pct_base computed for %d of %d rows (NA where BMI missing)\n",
              sum(!is.na(an$bmi_pct_base)), nrow(an)))
} else cat("NOTE: childsds not installed -- bmi_pct_base skipped (bmi_base + bmi_miss in use)\n")

an$bmi_raw <- NULL; an$sex_chr <- NULL
front <- c("id", "t_months", "dose_decision", "patglob", "patglob_miss", "chaq", "chaq_miss",
           "mtx", "jia_dur_mo", "age_base", "sex_f", "bmi_base", "bmi_miss", "uveitis_base",
           "ana_pos", "jointcat_ge5", "jointcat_miss", "jia_poly", "jia_oligo", "jia_era",
           "jia_psa", "race_white", "prior_bio", "ada_weekly", "tsince_ada_mo", "tsada_miss",
           "age_diag", "country_us", "entry_yr_c", "flare_months", "lastfu_months")
an <- an[, c(front, setdiff(names(an), front))]
write.csv(an, "jia_analytic.csv", row.names = FALSE, na = "")

cat("EXCLUSIONS:\n"); print(excl)
cat("MISSING-CATEGORY COUNTS (indicator = 1, value set to 0; NO imputation):\n"); print(mc)
cat(sprintf("analytic: %d subjects, %d rows\n", length(unique(an$id)), nrow(an)))
print(table(an$dose_decision))
b1 <- an[!duplicated(an$id), ]
cat(sprintf("row-level: patglob_miss %d, chaq_miss %d (of %d rows)\n",
            sum(an$patglob_miss), sum(an$chaq_miss), nrow(an)))
cat(sprintf("baseline: bmi_miss %d, jointcat_miss %d, tsada_miss %d\n",
            sum(b1$bmi_miss), sum(b1$jointcat_miss), sum(b1$tsada_miss)))
for (c in c("mtx", "ana_pos", "prior_bio", "ada_weekly", "country_us", "uveitis_base",
            "jointcat_ge5", "jia_poly", "jia_oligo", "jia_era", "jia_psa", "race_white", "sex_f"))
  cat(sprintf("  %-13s %d/%d\n", c, sum(b1[[c]]), nrow(b1)))
cat("Check these counts; this run's jia_analytic.csv\n")
cat("is the input to jia_prepare.R.\n")
