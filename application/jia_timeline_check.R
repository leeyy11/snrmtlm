## ============================================================================
## jia_timeline_check.R -- counts that describe how the registry records are
## placed on the six-month grid. It prints totals only: no rows and no
## subject identifiers. Its output describes registry data and is not part of
## the repository.
##   Usage (from application/): Rscript jia_timeline_check.R
## Input: the analytic file named in jia_config.R (and jia_d.rds if present).
## ============================================================================
source("jia_config.R"); cfg <- JIA
len <- cfg$int_months; M_J <- cfg$M
an <- read.csv(cfg$input_file, stringsAsFactors = FALSE)
an <- an[order(an[[cfg$id_col]], an[[cfg$time_col]]), ]
id  <- an[[cfg$id_col]]; tm <- an[[cfg$time_col]]
fl  <- an[[cfg$flare_col]]; lfu <- an[[cfg$lastfu_col]]
st  <- trimws(as.character(an[[cfg$treat_col]]))
act <- st %in% cfg$treat_levels_one
first <- !duplicated(id)
fl1 <- fl[first]; lfu1 <- lfu[first]
Tg <- ifelse(is.na(fl1), Inf, ceiling(fl1 / len)); Tg[Tg > M_J] <- Inf
nofl <- !is.finite(Tg)

cat(sprintf("subjects: %d | first flare within %d months: %d | none: %d\n",
            sum(first), M_J * len, sum(!nofl), sum(nofl)))

cat("\n1. Subjects with no flare within the grid, by the time they were last seen\n")
cat(sprintf("   last seen at or after month %d                      : %d\n", M_J * len, sum(nofl & lfu1 >= M_J * len)))
cat(sprintf("   last seen in [%d, %d) months                          : %d\n", (M_J - 1) * len, M_J * len,
            sum(nofl & lfu1 >= (M_J - 1) * len & lfu1 < M_J * len)))
cat(sprintf("   last seen before month %d                            : %d\n", (M_J - 1) * len, sum(nofl & lfu1 < (M_J - 1) * len)))
cat("   (complete_rule = \"last_decision\" codes the second group as followed to the horizon\n")
cat("    without a flare; complete_rule = \"horizon\" codes it as C = M-1.)\n")

cat("\n2. Decision coded for the interval in which the first flare occurs\n")
kf  <- (Tg - 1)[match(id, id[first])]                 # per record: window of the subject's flare
inw <- is.finite(kf) & floor(tm / len) <= kf
dec <- function(keep, three = FALSE) {
  ok <- inw & keep
  last <- !duplicated(id[ok], fromLast = TRUE)       # last usable record at or before the flare window
  if (three) table(st[ok][last]) else
    table(factor(ifelse(act[ok][last], "active", "stop"), levels = c("active", "stop")))
}
all_rec <- rep(TRUE, nrow(an))
print(rbind(last_in_window        = dec(all_rec),
            before_flare          = dec(tm <= fl),
            strictly_before_flare = dec(tm < fl | tm == 0)))
cat("   by recorded status (last_in_window, then before_flare):\n")
print(dec(all_rec, three = TRUE)); print(dec(tm <= fl, three = TRUE))
after <- inw & floor(tm / len) == kf & tm > fl
same  <- inw & tm == fl
cat(sprintf("   subjects with a dose record dated after the flare in the flare window: %d\n", length(unique(id[after]))))
cat(sprintf("   subjects with a dose record dated on the flare date                  : %d\n", length(unique(id[same]))))

if (file.exists("jia_d.rds")) {
  d <- readRDS("jia_d.rds")
  cat("\n3. jia_d.rds as built: counts by interval of first flare (T) and by dropout code (C)\n")
  print(table(T = d$T, useNA = "ifany")); print(table(C = d$C, useNA = "ifany"))
}
